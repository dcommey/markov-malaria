#!/usr/bin/env python3
"""Download open-access literature PDFs for the Ghana malaria project."""

from __future__ import annotations

import json
import subprocess
import sys
import urllib.request
from dataclasses import dataclass, asdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ARTICLES = ROOT / "papers" / "articles"
DOCS = ROOT / "docs"


@dataclass
class LiteratureItem:
    key: str
    title: str
    url: str
    path: str
    status: str = "pending"
    detail: str = ""


ITEMS = [
    LiteratureItem(
        "malariaatlas_r_package_2018",
        "malariaAtlas: an R interface to global malariometric data hosted by the Malaria Atlas Project",
        "https://malariajournal.biomedcentral.com/counter/pdf/10.1186/s12936-018-2500-5.pdf",
        "papers/articles/malariaatlas_r_package_2018.pdf",
    ),
    LiteratureItem(
        "spatiotemporal_heterogeneity_ghana_2017",
        "Spatio-temporal heterogeneity of malaria morbidity in Ghana: analysis of routine health facility data",
        "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0191707&type=printable",
        "papers/articles/spatiotemporal_heterogeneity_ghana_2017.pdf",
    ),
    LiteratureItem(
        "greater_accra_bayesian_spatiotemporal_2021",
        "A Bayesian Spatio-Temporal Analysis of Malaria in the Greater Accra Region of Ghana from 2015 to 2019",
        "https://ugspace.ug.edu.gh/bitstreams/91e47f24-264e-4395-88ed-91228b8a064b/download",
        "papers/articles/greater_accra_bayesian_spatiotemporal_2021.pdf",
    ),
    LiteratureItem(
        "climate_driven_malaria_variability_ghana_2017",
        "Assessing Climate Driven Malaria Variability in Ghana Using a Regional Scale Dynamical Model",
        "https://www.mdpi.com/2225-1154/5/1/20/pdf",
        "papers/articles/climate_driven_malaria_variability_ghana_2017.pdf",
    ),
    LiteratureItem(
        "prevalence_bednet_ghana_dhs_mis_2023",
        "Prevalence of malaria infection and the impact of mosquito bed net distribution among children aged 6-59 months in Ghana",
        "https://media.malariaworld.org/Prevalence_of_malaria_infection_and_the_impact_of_mosquito_bed_net_distribution_among_children_aged_6_59_months_in_Ghana_Evidence_from_the_Ghana_demographic_health_and_malarial_indicator_surveys_98b7ff8835.pdf",
        "papers/articles/prevalence_bednet_ghana_dhs_mis_2023.pdf",
    ),
    LiteratureItem(
        "underfive_spatiotemporal_risk_ghana_2016_2021",
        "Modelling spatiotemporal variation in under-five malaria risk in Ghana in 2016-2021",
        "https://malariajournal.biomedcentral.com/counter/pdf/10.1186/s12936-024-04918-x.pdf",
        "papers/articles/underfive_spatiotemporal_risk_ghana_2016_2021.pdf",
    ),
    LiteratureItem(
        "wash_malaria_ghana_dhs_2022_2026",
        "Household characteristics, WASH and malaria prevalence among children aged 6-59 months in Ghana",
        "https://malariajournal.biomedcentral.com/counter/pdf/10.1186/s12936-026-05815-1.pdf",
        "papers/articles/wash_malaria_ghana_dhs_2022_2026.pdf",
    ),
    LiteratureItem(
        "bayesian_hotspot_mapping_ghana_2026_preprint",
        "Bayesian Spatio-Temporal Modeling and Hotspot Mapping of Malaria Risk in Ghana",
        "https://www.medrxiv.org/content/10.64898/2026.05.19.26353586v1.full.pdf",
        "papers/articles/bayesian_hotspot_mapping_ghana_2026_preprint.pdf",
    ),
]


def fetch(url: str) -> bytes:
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "markov-malaria-research/0.1",
            "Accept": "application/pdf,*/*",
        },
    )
    with urllib.request.urlopen(request, timeout=90) as response:
        return response.read()


def is_pdf(path: Path) -> bool:
    return path.exists() and path.read_bytes()[:4] == b"%PDF"


def download_pdf(url: str, dest: Path) -> tuple[str, str]:
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    blocked = dest.with_suffix(dest.suffix + ".blocked.html")
    if tmp.exists():
        tmp.unlink()
    if dest.exists() and not is_pdf(dest):
        dest.unlink()

    try:
        payload = fetch(url)
        tmp.write_bytes(payload)
        if is_pdf(tmp):
            tmp.replace(dest)
            if blocked.exists():
                blocked.unlink()
            return "downloaded", f"{dest.stat().st_size} bytes"
        blocked.write_bytes(payload)
    except Exception:
        pass

    try:
        subprocess.run(["curl", "-L", "-s", "--fail", "-o", str(tmp), url], check=True)
        if is_pdf(tmp):
            tmp.replace(dest)
            if blocked.exists():
                blocked.unlink()
            return "downloaded", f"{dest.stat().st_size} bytes"
        if tmp.exists():
            blocked.write_bytes(tmp.read_bytes())
    except Exception as exc:  # noqa: BLE001
        if tmp.exists():
            tmp.unlink()
        if blocked.exists():
            return "blocked_non_pdf", (
                f"publisher blocked automated PDF download; saved fallback at {blocked.relative_to(ROOT)}; "
                f"curl detail: {exc!r}"
            )
        return "failed", repr(exc)

    if tmp.exists():
        tmp.unlink()
    if dest.exists() and not is_pdf(dest):
        dest.unlink()
    return "blocked_non_pdf", f"download produced HTML/challenge page; saved fallback at {blocked.relative_to(ROOT)}"


def main() -> int:
    ARTICLES.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)

    for item in ITEMS:
        dest = ROOT / item.path
        dest.parent.mkdir(parents=True, exist_ok=True)
        if is_pdf(dest):
            blocked = dest.with_suffix(dest.suffix + ".blocked.html")
            if blocked.exists():
                blocked.unlink()
            item.status = "exists"
            item.detail = f"{dest.stat().st_size} bytes"
            continue
        item.status, item.detail = download_pdf(item.url, dest)

    manifest = {"created_by": "scripts/download_literature.py", "items": [asdict(item) for item in ITEMS]}
    (DOCS / "download_manifest_literature.json").write_text(json.dumps(manifest, indent=2))

    lines = ["# Literature Download Manifest", ""]
    for item in ITEMS:
        lines.append(f"- **{item.title}** (`{item.key}`): `{item.status}` -> `{item.path}`")
        lines.append(f"  - Source: {item.url}")
        if item.detail:
            lines.append(f"  - Detail: {item.detail}")
    lines.append("")
    (DOCS / "download_manifest_literature.md").write_text("\n".join(lines))

    failures = [item for item in ITEMS if item.status == "failed"]
    print(f"Completed {len(ITEMS)} literature tasks; failures={len(failures)}")
    for failure in failures:
        print(f"FAILED {failure.key}: {failure.detail}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
