#!/usr/bin/env python3
"""Download open malaria data and metadata for the Ghana Markov project.

Restricted DHS/GSS microdata are not downloaded here. This script downloads
public API extracts, official reports/profiles, WHO annexes, and an open
Mendeley routine-data candidate when available.
"""

from __future__ import annotations

import csv
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass, asdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PAPERS = ROOT / "papers" / "reports"
DOCS = ROOT / "docs"


@dataclass
class DownloadResult:
    name: str
    url: str
    path: str
    status: str
    detail: str = ""


def fetch_bytes(url: str, timeout: int = 90) -> bytes:
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "markov-malaria-research/0.1 (+https://dhsprogram.com/)",
            "Accept": "*/*",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def download_file(name: str, url: str, dest: Path, overwrite: bool = False) -> DownloadResult:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not overwrite:
        return DownloadResult(name, url, str(dest.relative_to(ROOT)), "exists", f"{dest.stat().st_size} bytes")

    try:
        data = fetch_bytes(url)
        dest.write_bytes(data)
        return DownloadResult(name, url, str(dest.relative_to(ROOT)), "downloaded", f"{len(data)} bytes")
    except Exception as exc:  # noqa: BLE001 - we want a manifest rather than a crash
        return DownloadResult(name, url, str(dest.relative_to(ROOT)), "failed", repr(exc))


def download_json(name: str, url: str, dest: Path) -> DownloadResult:
    result = download_file(name, url, dest)
    if result.status in {"downloaded", "exists"}:
        try:
            payload = json.loads(dest.read_text())
            count = len(payload.get("Data", [])) if isinstance(payload, dict) else "unknown"
            result.detail = f"{result.detail}; records={count}"
        except Exception as exc:  # noqa: BLE001
            result.status = "failed"
            result.detail = f"downloaded but JSON parse failed: {exc!r}"
    return result


def download_dhs_api() -> list[DownloadResult]:
    out = RAW / "dhs_api"
    indicators = [
        "ML_PMAL_C_RDT",
        "ML_PMAL_C_MSY",
        "ML_PMAL_C_RDL",
        "ML_PMAL_C_RDU",
        "ML_PMAL_C_MSL",
        "ML_PMAL_C_MSU",
        "ML_PMAL_C_NMR",
        "ML_PMAL_C_NMM",
        "ML_CMLT_C_RDT",
        "ML_CMLT_C_MSY",
        "ML_NETC_C_ITN",
        "ML_NETP_H_IT2",
        "ML_HEMO_C_HL8",
    ]
    query = urllib.parse.urlencode(
        {
            "indicatorIds": ",".join(indicators),
            "countryIds": "GH",
            "breakdown": "all",
            "f": "json",
            "perpage": "5000",
        }
    )
    url = f"https://api.dhsprogram.com/rest/dhs/data?{query}"
    results = [download_json("dhs_ghana_malaria_indicators", url, out / "ghana_malaria_indicators_all.json")]

    dataset_url = "https://api.dhsprogram.com/rest/dhs/datasets?countryIds=GH&f=json&perpage=5000"
    results.append(download_json("dhs_ghana_dataset_catalog", dataset_url, out / "ghana_datasets.json"))

    survey_url = "https://api.dhsprogram.com/rest/dhs/surveys?countryIds=GH&f=json&perpage=5000"
    results.append(download_json("dhs_ghana_survey_catalog", survey_url, out / "ghana_surveys.json"))

    return results


def extract_dhs_indicator_csv() -> DownloadResult:
    src = RAW / "dhs_api" / "ghana_malaria_indicators_all.json"
    dest = RAW / "dhs_api" / "ghana_malaria_indicators_all.csv"
    if not src.exists():
        return DownloadResult("dhs_indicator_csv", str(src), str(dest.relative_to(ROOT)), "failed", "source JSON missing")

    payload = json.loads(src.read_text())
    rows = payload.get("Data", [])
    if not rows:
        return DownloadResult("dhs_indicator_csv", str(src), str(dest.relative_to(ROOT)), "failed", "no rows in JSON")

    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)

    with dest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    return DownloadResult("dhs_indicator_csv", str(src), str(dest.relative_to(ROOT)), "created", f"{len(rows)} rows")


def download_official_reports() -> list[DownloadResult]:
    targets = [
        (
            "ghana_mis_2016_final_report",
            "https://www.dhsprogram.com/pubs/pdf/MIS26/MIS26.pdf",
            PAPERS / "ghana_mis_2016_final_report.pdf",
        ),
        (
            "ghana_mis_2019_final_report",
            "https://www.dhsprogram.com/pubs/pdf/MIS35/MIS35.pdf",
            PAPERS / "ghana_mis_2019_final_report.pdf",
        ),
        (
            "ghana_dhs_2022_final_report_dhs",
            "https://www.dhsprogram.com/pubs/pdf/FR387/FR387.pdf",
            PAPERS / "ghana_dhs_2022_final_report_dhs.pdf",
        ),
        (
            "ghana_dhs_2022_summary_report",
            "https://www.dhsprogram.com/pubs/pdf/SR283/SR283.pdf",
            PAPERS / "ghana_dhs_2022_summary_report.pdf",
        ),
        (
            "ghana_2024_who_malaria_country_profile",
            "https://cdn.who.int/media/docs/default-source/country-profiles/malaria/malaria-2024-gha.pdf?download=true&sfvrsn=61ea8c0b_4",
            PAPERS / "ghana_2024_who_malaria_country_profile.pdf",
        ),
        (
            "ghana_nmep_strategic_plan_2024_2028",
            "https://extranet.who.int/cpcd/sites/default/files/public_file_repository/GHA_Ghana_National-Malaria-Elimination-Plan_2024-2028.pdf",
            PAPERS / "ghana_nmep_strategic_plan_2024_2028.pdf",
        ),
    ]
    return [download_file(name, url, dest) for name, url, dest in targets]


def download_who_annexes() -> list[DownloadResult]:
    page = "https://www.who.int/publications/m/item/annexes-world-malaria-report-2025"
    html_dest = RAW / "who" / "world_malaria_report_2025_annexes_page.html"
    results = [download_file("who_wmr_2025_annexes_page", page, html_dest)]
    if results[-1].status not in {"downloaded", "exists"}:
        return results

    html = html_dest.read_text(errors="ignore")
    urls = sorted(set(re.findall(r'https://cdn\.who\.int/[^"\']+\.(?:xlsx|xls)[^"\']*', html)))
    urls.extend(
        sorted(
            set(
                urllib.parse.urljoin(page, match)
                for match in re.findall(r'href="([^"]+\.(?:xlsx|xls)[^"]*)"', html)
            )
        )
    )
    urls = sorted(set(urls))

    if not urls:
        results.append(
            DownloadResult(
                "who_wmr_2025_annex_excel_links",
                page,
                str((RAW / "who").relative_to(ROOT)),
                "failed",
                "no Excel links found in annex page",
            )
        )
        return results

    for idx, url in enumerate(urls, start=1):
        clean_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", urllib.parse.urlparse(url).path.split("/")[-1])
        if not clean_name:
            clean_name = f"wmr_2025_annex_{idx}.xlsx"
        results.append(download_file(f"who_wmr_2025_annex_{idx:02d}", url, RAW / "who" / clean_name))
        time.sleep(0.2)
    return results


def download_mendeley_candidate() -> list[DownloadResult]:
    # Open routine-data candidate: monthly malaria, HIV, TB cases in Ashanti,
    # Eastern, and Volta Regions, Jan 2016-Dec 2023.
    out = RAW / "mendeley"
    landing = "https://data.mendeley.com/datasets/r3c3cr7x6g/1"
    results = [download_file("mendeley_indicators_data_landing_page", landing, out / "r3c3cr7x6g_landing_page.html")]

    url = "https://api.data.mendeley.com/datasets/r3c3cr7x6g/zip/file_downloaded"
    zip_path = out / "r3c3cr7x6g_indicators_data.zip"
    result = download_file("mendeley_indicators_data_zip", url, zip_path)
    if result.status == "failed" and "401" in result.detail:
        result.status = "requires_auth_or_manual"
        result.detail = "Mendeley API returned 401; use the landing page Download All button or authenticated API."
    results.append(result)

    manual_csv = out / "indicators_dataset.csv"
    if manual_csv.exists() and manual_csv.stat().st_size > 0:
        results.append(
            DownloadResult(
                "mendeley_indicators_data_manual_csv",
                landing,
                str(manual_csv.relative_to(ROOT)),
                "manual_file_present",
                f"{manual_csv.stat().st_size} bytes",
            )
        )

    if result.status in {"downloaded", "exists"} and zip_path.exists():
        try:
            with zipfile.ZipFile(zip_path) as archive:
                archive.extractall(out / "r3c3cr7x6g_indicators_data")
            results.append(
                DownloadResult(
                    "mendeley_indicators_data_extract",
                    str(zip_path),
                    str((out / "r3c3cr7x6g_indicators_data").relative_to(ROOT)),
                    "extracted",
                    f"{len(archive.namelist())} files",
                )
            )
        except Exception as exc:  # noqa: BLE001
            results.append(
                DownloadResult(
                    "mendeley_indicators_data_extract",
                    str(zip_path),
                    str((out / "r3c3cr7x6g_indicators_data").relative_to(ROOT)),
                    "failed",
                    repr(exc),
                )
            )

    return results


def write_manifest(results: list[DownloadResult]) -> None:
    DOCS.mkdir(parents=True, exist_ok=True)
    manifest = {
        "created_by": "scripts/download_data.py",
        "results": [asdict(result) for result in results],
    }
    (DOCS / "download_manifest_data.json").write_text(json.dumps(manifest, indent=2))

    lines = ["# Data Download Manifest", ""]
    for result in results:
        lines.append(f"- **{result.name}**: `{result.status}` -> `{result.path}`")
        lines.append(f"  - Source: {result.url}")
        if result.detail:
            lines.append(f"  - Detail: {result.detail}")
    lines.append("")
    (DOCS / "download_manifest_data.md").write_text("\n".join(lines))


def main() -> int:
    for path in [RAW, PAPERS, DOCS]:
        path.mkdir(parents=True, exist_ok=True)

    results: list[DownloadResult] = []
    results.extend(download_dhs_api())
    results.append(extract_dhs_indicator_csv())
    results.extend(download_official_reports())
    results.extend(download_who_annexes())
    results.extend(download_mendeley_candidate())
    write_manifest(results)

    failures = [result for result in results if result.status == "failed"]
    print(f"Completed {len(results)} data/report tasks; failures={len(failures)}")
    for failure in failures:
        print(f"FAILED {failure.name}: {failure.detail}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
