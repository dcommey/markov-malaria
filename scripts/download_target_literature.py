#!/usr/bin/env python3
"""Download target-journal and venue-aligned open full-text papers."""

from __future__ import annotations

import json
import subprocess
import sys
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "papers" / "target_journal"
DOCS = ROOT / "docs"


@dataclass
class TargetLiteratureItem:
    key: str
    title: str
    citation_note: str
    doi: str
    url: str
    path: str
    status: str = "pending"
    detail: str = ""


ITEMS = [
    TargetLiteratureItem(
        key="lan_delmelle_2023_space_time_cluster_review",
        title="Space-time cluster detection techniques for infectious diseases: A systematic review",
        citation_note="Spatial and Spatio-temporal Epidemiology, 44, 100563",
        doi="10.1016/j.sste.2022.100563",
        url="https://www.sciencedirect.com/science/article/pii/S1877584522000867/pdfft?isDTMRedir=true&download=true",
        path="papers/target_journal/lan_delmelle_2023_space_time_cluster_review.pdf",
    ),
    TargetLiteratureItem(
        key="li_2020_surveillance_bias_spatial_hierarchical",
        title="A spatial hierarchical model for integrating and bias-correcting data from passive and active disease surveillance systems",
        citation_note="Spatial and Spatio-temporal Epidemiology, 35, 100341",
        doi="10.1016/j.sste.2020.100341",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC7704115/pdf/nihms-1646799.pdf",
        path="papers/target_journal/li_2020_surveillance_bias_spatial_hierarchical.pdf",
    ),
    TargetLiteratureItem(
        key="legendre_2023_malaria_temporal_dynamic_clustering",
        title="Malaria temporal dynamic clustering for surveillance and intervention planning",
        citation_note="Epidemics, 43, 100682",
        doi="10.1016/j.epidem.2023.100682",
        url="https://media.malariaworld.org/Malaria_temporal_dynamic_clustering_for_surveillance_and_intervention_planning_c3110ec8a3.pdf",
        path="papers/target_journal/legendre_2023_malaria_temporal_dynamic_clustering.pdf",
    ),
    TargetLiteratureItem(
        key="adeoye_2026_bayesian_outbreak_detection",
        title="Bayesian spatio-temporal modelling for infectious disease outbreak detection",
        citation_note="Epidemics, 54, 100879",
        doi="10.1016/j.epidem.2025.100879",
        url="https://wrap.warwick.ac.uk/id/eprint/195701/1/1-s2.0-S1755436525000672-main.pdf",
        path="papers/target_journal/adeoye_2026_bayesian_outbreak_detection.pdf",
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


def download_pdf(item: TargetLiteratureItem) -> None:
    dest = ROOT / item.path
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    blocked = dest.with_suffix(dest.suffix + ".blocked.html")
    dest.parent.mkdir(parents=True, exist_ok=True)

    if is_pdf(dest):
        item.status = "exists"
        item.detail = f"{dest.stat().st_size} bytes"
        if blocked.exists():
            blocked.unlink()
        return

    if dest.exists() and not is_pdf(dest):
        dest.unlink()
    if tmp.exists():
        tmp.unlink()

    try:
        payload = fetch(item.url)
        tmp.write_bytes(payload)
        if is_pdf(tmp):
            tmp.replace(dest)
            item.status = "downloaded"
            item.detail = f"{dest.stat().st_size} bytes"
            if blocked.exists():
                blocked.unlink()
            return
        blocked.write_bytes(payload)
    except Exception:
        pass

    try:
        subprocess.run(["curl", "-L", "-s", "--fail", "-o", str(tmp), item.url], check=True)
        if is_pdf(tmp):
            tmp.replace(dest)
            item.status = "downloaded"
            item.detail = f"{dest.stat().st_size} bytes"
            if blocked.exists():
                blocked.unlink()
            return
        if tmp.exists():
            blocked.write_bytes(tmp.read_bytes())
    except Exception as exc:  # noqa: BLE001
        item.status = "blocked_or_failed"
        item.detail = repr(exc)
        if blocked.exists():
            item.detail += f"; saved fallback at {blocked.relative_to(ROOT)}"
        return
    finally:
        if tmp.exists():
            tmp.unlink()

    item.status = "blocked_non_pdf"
    item.detail = f"download did not produce PDF; saved fallback at {blocked.relative_to(ROOT)}"


def write_manifest() -> None:
    DOCS.mkdir(parents=True, exist_ok=True)
    manifest = {"created_by": "scripts/download_target_literature.py", "items": [asdict(item) for item in ITEMS]}
    (DOCS / "download_manifest_target_literature.json").write_text(json.dumps(manifest, indent=2))

    lines = ["# Target-Journal Literature Download Manifest", ""]
    for item in ITEMS:
        lines.append(f"- **{item.title}** (`{item.key}`): `{item.status}` -> `{item.path}`")
        lines.append(f"  - Citation note: {item.citation_note}")
        lines.append(f"  - DOI: {item.doi}")
        lines.append(f"  - Source: {item.url}")
        if item.detail:
            lines.append(f"  - Detail: {item.detail}")
    lines.append("")
    (DOCS / "download_manifest_target_literature.md").write_text("\n".join(lines))


def main() -> int:
    TARGET.mkdir(parents=True, exist_ok=True)
    for item in ITEMS:
        download_pdf(item)
    write_manifest()
    failures = [item for item in ITEMS if item.status in {"blocked_or_failed", "blocked_non_pdf"}]
    print(f"Completed {len(ITEMS)} target-literature tasks; blocked_or_failed={len(failures)}")
    for item in failures:
        print(f"BLOCKED {item.key}: {item.detail}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
