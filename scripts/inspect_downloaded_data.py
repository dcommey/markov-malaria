#!/usr/bin/env python3
"""Inspect downloaded Ghana malaria data and create first processed outputs."""

from __future__ import annotations

import csv
import json
import math
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
DOCS = ROOT / "docs"
PAPERS = ROOT / "papers"
ROUTINE_DATA = RAW / "mendeley" / "indicators_dataset.csv"

OLD_REGION_IDS = {
    408001: "Western",
    408002: "Central",
    408003: "Greater Accra",
    408004: "Volta",
    408005: "Eastern",
    408006: "Ashanti",
    408007: "Brong-Ahafo",
    408009: "Northern",
    408010: "Upper West",
    408011: "Upper East",
}

REGIONAL_PIVOT_INDICATORS = {
    "ML_PMAL_C_RDT": "rdt_prevalence",
    "ML_PMAL_C_RDL": "rdt_ci_low",
    "ML_PMAL_C_RDU": "rdt_ci_high",
    "ML_PMAL_C_MSY": "microscopy_prevalence",
    "ML_PMAL_C_MSL": "microscopy_ci_low",
    "ML_PMAL_C_MSU": "microscopy_ci_high",
    "ML_PMAL_C_NMR": "rdt_n_tested",
    "ML_PMAL_C_NMM": "microscopy_n_tested",
}


def load_json_data(path: Path) -> list[dict]:
    payload = json.loads(path.read_text())
    return payload.get("Data", []) if isinstance(payload, dict) else payload


def number(value: object) -> float | None:
    if value in {"", None}:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(result):
        return None
    return result


def integer(value: object) -> int | None:
    numeric = number(value)
    return int(numeric) if numeric is not None else None


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def percentile(values: list[float], q: float) -> float:
    ordered = sorted(values)
    if not ordered:
        raise ValueError("cannot compute percentile of an empty list")
    if len(ordered) == 1:
        return ordered[0]
    position = (len(ordered) - 1) * q
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[int(position)]
    fraction = position - lower
    return ordered[lower] + (ordered[upper] - ordered[lower]) * fraction


def burden_state(value: float, low_cutoff: float, high_cutoff: float) -> str:
    if value <= low_cutoff:
        return "low"
    if value <= high_cutoff:
        return "moderate"
    return "high"


def xlsx_sheet_names(path: Path) -> list[str]:
    try:
        with zipfile.ZipFile(path) as archive:
            xml = archive.read("xl/workbook.xml")
    except Exception:
        return []

    root = ET.fromstring(xml)
    namespace = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    return [sheet.attrib.get("name", "") for sheet in root.findall("main:sheets/main:sheet", namespace)]


def parse_period(period: str) -> datetime:
    return datetime.strptime(period, "%b-%y")


def load_routine_indicator_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []

    rows = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        for raw_row in reader:
            cleaned = {key.strip(): value.strip() for key, value in raw_row.items() if key is not None}
            period_date = parse_period(cleaned["Period"])
            rows.append(
                {
                    "Region": cleaned["Region"],
                    "Period": cleaned["Period"],
                    "Year": period_date.year,
                    "Month": period_date.month,
                    "MonthStart": period_date.strftime("%Y-%m-01"),
                    "MalariaCases": int(cleaned["Malaria"]),
                    "HIVCases": int(cleaned["HIV"]),
                    "TBCases": int(cleaned["TB"]),
                    "CovidPeriod": int(cleaned["Covid"]),
                    "PostCovidTime": int(cleaned["Post_Covid_time"]),
                }
            )
    return sorted(rows, key=lambda item: (item["Region"], item["MonthStart"]))


def build_routine_summary(rows: list[dict]) -> list[dict]:
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_region[row["Region"]].append(row)

    summary = []
    for region, region_rows in sorted(by_region.items()):
        malaria_values = [row["MalariaCases"] for row in region_rows]
        summary.append(
            {
                "Region": region,
                "FirstMonth": min(row["MonthStart"] for row in region_rows),
                "LastMonth": max(row["MonthStart"] for row in region_rows),
                "Months": len(region_rows),
                "MalariaTotal": sum(malaria_values),
                "MalariaMin": min(malaria_values),
                "MalariaMean": round(sum(malaria_values) / len(malaria_values), 2),
                "MalariaMax": max(malaria_values),
                "HIVTotal": sum(row["HIVCases"] for row in region_rows),
                "TBTotal": sum(row["TBCases"] for row in region_rows),
                "CovidPeriodMonths": sum(row["CovidPeriod"] for row in region_rows),
                "MaxPostCovidTime": max(row["PostCovidTime"] for row in region_rows),
            }
        )
    return summary


def build_routine_state_outputs(rows: list[dict]) -> tuple[list[dict], list[dict], dict[str, tuple[float, float]]]:
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_region[row["Region"]].append(row)

    state_rows = []
    cutoffs = {}
    for region, region_rows in sorted(by_region.items()):
        ordered = sorted(region_rows, key=lambda item: item["MonthStart"])
        values = [row["MalariaCases"] for row in ordered]
        low_cutoff = percentile(values, 1 / 3)
        high_cutoff = percentile(values, 2 / 3)
        cutoffs[region] = (low_cutoff, high_cutoff)
        for row in ordered:
            state_rows.append(
                {
                    "Region": region,
                    "MonthStart": row["MonthStart"],
                    "Period": row["Period"],
                    "MalariaCases": row["MalariaCases"],
                    "State": burden_state(row["MalariaCases"], low_cutoff, high_cutoff),
                    "StateMethod": "within_region_malaria_case_tertiles",
                    "RegionLowCutoff": round(low_cutoff, 3),
                    "RegionHighCutoff": round(high_cutoff, 3),
                }
            )

    states_by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in state_rows:
        states_by_region[row["Region"]].append(row)

    transition_counts: defaultdict[tuple, int] = defaultdict(int)
    row_totals: defaultdict[tuple, int] = defaultdict(int)
    for region, rows_for_region in states_by_region.items():
        ordered = sorted(rows_for_region, key=lambda item: item["MonthStart"])
        for current, nxt in zip(ordered, ordered[1:]):
            key = (region, current["State"], nxt["State"])
            transition_counts[key] += 1
            row_totals[(region, current["State"])] += 1
            overall_key = ("overall", current["State"], nxt["State"])
            transition_counts[overall_key] += 1
            row_totals[("overall", current["State"])] += 1

    transition_rows = []
    for (region, from_state, to_state), count in sorted(transition_counts.items()):
        total = row_totals[(region, from_state)]
        transition_rows.append(
            {
                "Region": region,
                "FromState": from_state,
                "ToState": to_state,
                "Count": count,
                "Probability": round(count / total, 4) if total else "",
            }
        )
    return state_rows, transition_rows, cutoffs


def build_indicator_summary(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple, dict] = {}
    for row in rows:
        key = (
            row.get("IndicatorId", ""),
            row.get("Indicator", ""),
            row.get("SurveyId", ""),
            row.get("SurveyYear", ""),
            row.get("SurveyType", ""),
            row.get("CharacteristicCategory", ""),
        )
        bucket = grouped.setdefault(
            key,
            {
                "IndicatorId": key[0],
                "Indicator": key[1],
                "SurveyId": key[2],
                "SurveyYear": key[3],
                "SurveyType": key[4],
                "CharacteristicCategory": key[5],
                "records": 0,
                "nonmissing_values": 0,
                "value_min": "",
                "value_max": "",
            },
        )
        bucket["records"] += 1
        value = number(row.get("Value"))
        if value is None:
            continue
        bucket["nonmissing_values"] += 1
        bucket["value_min"] = value if bucket["value_min"] == "" else min(bucket["value_min"], value)
        bucket["value_max"] = value if bucket["value_max"] == "" else max(bucket["value_max"], value)

    return sorted(
        grouped.values(),
        key=lambda item: (
            int(item["SurveyYear"]) if str(item["SurveyYear"]).isdigit() else 0,
            item["SurveyId"],
            item["IndicatorId"],
            item["CharacteristicCategory"],
        ),
    )


def build_regional_panel(rows: list[dict]) -> list[dict]:
    panel: dict[tuple, dict] = {}
    for row in rows:
        if row.get("CharacteristicCategory") != "Region":
            continue
        indicator_id = row.get("IndicatorId")
        if indicator_id not in REGIONAL_PIVOT_INDICATORS:
            continue
        region_id = integer(row.get("CharacteristicId"))
        if region_id not in OLD_REGION_IDS:
            continue
        survey_year = integer(row.get("SurveyYear"))
        if survey_year not in {2014, 2016, 2019, 2022}:
            continue

        key = (survey_year, row.get("SurveyId", ""), region_id)
        record = panel.setdefault(
            key,
            {
                "SurveyYear": survey_year,
                "SurveyId": row.get("SurveyId", ""),
                "SurveyType": row.get("SurveyType", ""),
                "RegionId": region_id,
                "Region": OLD_REGION_IDS[region_id],
                "SourceRegionLabel": row.get("CharacteristicLabel", ""),
            },
        )
        record[REGIONAL_PIVOT_INDICATORS[indicator_id]] = row.get("Value", "")

    field_defaults = dict.fromkeys(REGIONAL_PIVOT_INDICATORS.values(), "")
    records = []
    for record in panel.values():
        complete = {**record, **{key: record.get(key, value) for key, value in field_defaults.items()}}
        records.append(complete)
    return sorted(records, key=lambda item: (item["Region"], item["SurveyYear"]))


def build_state_outputs(panel: list[dict]) -> tuple[list[dict], list[dict], tuple[float, float]]:
    values = [number(row.get("rdt_prevalence")) for row in panel]
    observed = [value for value in values if value is not None]
    low_cutoff = percentile(observed, 1 / 3)
    high_cutoff = percentile(observed, 2 / 3)

    state_rows = []
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in panel:
        value = number(row.get("rdt_prevalence"))
        if value is None:
            continue
        state_row = {
            "Region": row["Region"],
            "SurveyYear": row["SurveyYear"],
            "SurveyId": row["SurveyId"],
            "rdt_prevalence": value,
            "state": burden_state(value, low_cutoff, high_cutoff),
            "state_method": "tertiles_across_old10_region_years",
            "low_cutoff": round(low_cutoff, 3),
            "high_cutoff": round(high_cutoff, 3),
        }
        state_rows.append(state_row)
        by_region[row["Region"]].append(state_row)

    transition_counts: defaultdict[tuple, int] = defaultdict(int)
    row_totals: defaultdict[tuple, int] = defaultdict(int)
    for region, rows in by_region.items():
        ordered = sorted(rows, key=lambda item: item["SurveyYear"])
        for current, nxt in zip(ordered, ordered[1:]):
            key = (current["SurveyYear"], nxt["SurveyYear"], current["state"], nxt["state"])
            transition_counts[key] += 1
            row_totals[(current["SurveyYear"], nxt["SurveyYear"], current["state"])] += 1
            overall_key = ("overall", "overall", current["state"], nxt["state"])
            transition_counts[overall_key] += 1
            row_totals[("overall", "overall", current["state"])] += 1

    transition_rows = []
    for key, count in sorted(transition_counts.items(), key=lambda item: tuple(str(part) for part in item[0])):
        from_year, to_year, from_state, to_state = key
        total = row_totals[(from_year, to_year, from_state)]
        transition_rows.append(
            {
                "from_year": from_year,
                "to_year": to_year,
                "from_state": from_state,
                "to_state": to_state,
                "count": count,
                "probability": round(count / total, 4) if total else "",
            }
        )

    return (
        sorted(state_rows, key=lambda item: (item["Region"], item["SurveyYear"])),
        transition_rows,
        (low_cutoff, high_cutoff),
    )


def write_inventory(
    rows: list[dict],
    indicator_summary: list[dict],
    panel: list[dict],
    state_cutoffs: tuple[float, float],
    routine_panel: list[dict],
    routine_state_cutoffs: dict[str, tuple[float, float]],
) -> None:
    survey_rows = load_json_data(RAW / "dhs_api" / "ghana_surveys.json")
    dataset_rows = load_json_data(RAW / "dhs_api" / "ghana_datasets.json")
    years = sorted({integer(row.get("SurveyYear")) for row in rows if integer(row.get("SurveyYear")) is not None})
    survey_ids = sorted({row.get("SurveyId", "") for row in rows if row.get("SurveyId")})
    categories = Counter(row.get("CharacteristicCategory", "") for row in rows)
    indicators = sorted({(row.get("IndicatorId", ""), row.get("Indicator", "")) for row in rows})
    who_annexes = sorted((RAW / "who").glob("*.xlsx"))
    report_pdfs = sorted((PAPERS / "reports").glob("*.pdf"))
    article_pdfs = sorted((PAPERS / "articles").glob("*.pdf"))
    blocked_articles = sorted((PAPERS / "articles").glob("*.blocked.html"))
    routine_regions = sorted({row["Region"] for row in routine_panel})
    routine_months = sorted({row["MonthStart"] for row in routine_panel})

    lines = [
        "# Data Inventory",
        "",
        "Generated by `scripts/inspect_downloaded_data.py` from files currently present in the workspace.",
        "",
        "## Downloaded Sources",
        "",
        f"- DHS aggregate malaria indicator records: {len(rows)} rows.",
        f"- DHS survey catalog records: {len(survey_rows)} rows.",
        f"- DHS dataset catalog records: {len(dataset_rows)} rows.",
        f"- WHO World Malaria Report annex workbooks: {len(who_annexes)} files.",
        f"- Official reports/profiles: {len(report_pdfs)} PDFs.",
        f"- Open-access articles/preprints: {len(article_pdfs)} PDFs.",
        f"- Blocked article fallbacks: {len(blocked_articles)} HTML file.",
        f"- Manual routine indicator records: {len(routine_panel)} rows.",
        "",
        "## DHS Aggregate Coverage",
        "",
        f"- Survey years in the malaria indicator extract: {', '.join(str(year) for year in years)}.",
        f"- Survey IDs in the extract: {', '.join(survey_ids)}.",
        f"- Distinct malaria indicators: {len(indicators)}.",
        "",
        "| Characteristic category | Rows |",
        "| --- | ---: |",
    ]
    for category, count in categories.most_common():
        lines.append(f"| {category or 'missing'} | {count} |")

    lines.extend(
        [
            "",
            "## Indicator List",
            "",
            "| Indicator ID | Indicator |",
            "| --- | --- |",
        ]
    )
    for indicator_id, indicator in indicators:
        lines.append(f"| `{indicator_id}` | {indicator} |")

    lines.extend(
        [
            "",
            "## Processed Outputs",
            "",
            "- `data/processed/dhs_indicator_summary.csv`: grouped availability summary by indicator, survey, and characteristic category.",
            "- `data/processed/dhs_regional_malaria_prevalence_old10.csv`: old 10-region panel for RDT/microscopy prevalence, confidence bounds, and tested-child counts.",
            "- `data/processed/dhs_rdt_burden_states_old10_preview.csv`: preliminary RDT burden states using tertiles across old 10-region year observations.",
            "- `data/processed/dhs_rdt_state_transitions_old10_preview.csv`: preliminary transition counts and row-normalized probabilities.",
            "- `data/processed/routine_indicators_region_month.csv`: cleaned monthly routine indicator panel, if the manual Mendeley CSV is present.",
            "- `data/processed/routine_indicators_region_summary.csv`: region-level monthly routine indicator summary.",
            "- `data/processed/routine_malaria_burden_states_preview.csv`: preliminary within-region monthly malaria count states.",
            "- `data/processed/routine_malaria_state_transitions_preview.csv`: preliminary monthly transition counts and probabilities.",
            "",
            "## Regional Panel Notes",
            "",
            f"- Old-region panel rows: {len(panel)}.",
            "- Malaria prevalence by RDT and microscopy is available by region for 2014, 2016, 2019, and 2022.",
            "- The 2022 DHS API includes both pre-2022 and post-2022 region labels. The processed panel uses old region IDs to keep 2014-2022 comparable.",
            f"- Preview burden-state cutoffs from RDT prevalence tertiles: low <= {state_cutoffs[0]:.2f}, moderate <= {state_cutoffs[1]:.2f}, high > {state_cutoffs[1]:.2f}.",
            "",
            "## WHO Annex Workbooks",
            "",
            "| File | Sheets |",
            "| --- | --- |",
        ]
    )
    for path in who_annexes:
        sheets = ", ".join(xlsx_sheet_names(path)[:5]) or "unread"
        lines.append(f"| `{path.relative_to(ROOT)}` | {sheets} |")

    if routine_panel:
        lines.extend(
            [
                "",
                "## Manual Routine Indicator Dataset",
                "",
                f"- Source file copied into the project: `{ROUTINE_DATA.relative_to(ROOT)}`.",
                f"- Rows: {len(routine_panel)}.",
                f"- Regions: {', '.join(routine_regions)}.",
                f"- Period: {routine_months[0]} to {routine_months[-1]}.",
                "- Variables: monthly malaria, HIV, TB, COVID-period flag, and post-COVID time.",
                "- This supports monthly count-regime analysis for three regions, but not a national all-region HMM.",
                "- Population denominators are not included, so incidence-rate comparisons need a separate denominator source.",
                "",
                "| Region | Low-state cutoff | High-state cutoff |",
                "| --- | ---: | ---: |",
            ]
        )
        for region in routine_regions:
            low_cutoff, high_cutoff = routine_state_cutoffs[region]
            lines.append(f"| {region} | {low_cutoff:.2f} | {high_cutoff:.2f} |")

    lines.extend(
        [
            "",
            "## What The Data Allows Now",
            "",
            "- A defensible first paper can model regional malaria burden-state transitions across Ghana survey waves using DHS/MIS aggregate indicators.",
            "- The present public-data panel supports regional Markov transition matrices, persistence of high-burden states, and descriptive comparison with ITN/anemia indicators.",
            "- The manual routine dataset supports a stronger monthly Markov/HMM-style analysis for Ashanti, Eastern, and Volta from January 2016 through December 2023.",
            "- It does not support individual child or household longitudinal transition claims, because DHS/MIS are repeated cross-sections.",
            "- A national or district-level HMM still needs broader monthly DHIMS/DHIS2 confirmed-case data with population denominators.",
            "- DHS microdata would strengthen covariate modelling and cluster/household-level analysis, but it requires approved DHS/GSS access and should be stored in `data/raw/dhs_restricted/`.",
            "",
        ]
    )

    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "data_inventory.md").write_text("\n".join(lines))


def main() -> int:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    rows = load_json_data(RAW / "dhs_api" / "ghana_malaria_indicators_all.json")

    indicator_summary = build_indicator_summary(rows)
    write_csv(
        PROCESSED / "dhs_indicator_summary.csv",
        [
            "IndicatorId",
            "Indicator",
            "SurveyId",
            "SurveyYear",
            "SurveyType",
            "CharacteristicCategory",
            "records",
            "nonmissing_values",
            "value_min",
            "value_max",
        ],
        indicator_summary,
    )

    panel = build_regional_panel(rows)
    write_csv(
        PROCESSED / "dhs_regional_malaria_prevalence_old10.csv",
        [
            "SurveyYear",
            "SurveyId",
            "SurveyType",
            "RegionId",
            "Region",
            "SourceRegionLabel",
            "rdt_prevalence",
            "rdt_ci_low",
            "rdt_ci_high",
            "microscopy_prevalence",
            "microscopy_ci_low",
            "microscopy_ci_high",
            "rdt_n_tested",
            "microscopy_n_tested",
        ],
        panel,
    )

    state_rows, transition_rows, state_cutoffs = build_state_outputs(panel)
    write_csv(
        PROCESSED / "dhs_rdt_burden_states_old10_preview.csv",
        [
            "Region",
            "SurveyYear",
            "SurveyId",
            "rdt_prevalence",
            "state",
            "state_method",
            "low_cutoff",
            "high_cutoff",
        ],
        state_rows,
    )
    write_csv(
        PROCESSED / "dhs_rdt_state_transitions_old10_preview.csv",
        ["from_year", "to_year", "from_state", "to_state", "count", "probability"],
        transition_rows,
    )

    routine_panel = load_routine_indicator_rows(ROUTINE_DATA)
    routine_state_cutoffs: dict[str, tuple[float, float]] = {}
    if routine_panel:
        write_csv(
            PROCESSED / "routine_indicators_region_month.csv",
            [
                "Region",
                "Period",
                "Year",
                "Month",
                "MonthStart",
                "MalariaCases",
                "HIVCases",
                "TBCases",
                "CovidPeriod",
                "PostCovidTime",
            ],
            routine_panel,
        )
        write_csv(
            PROCESSED / "routine_indicators_region_summary.csv",
            [
                "Region",
                "FirstMonth",
                "LastMonth",
                "Months",
                "MalariaTotal",
                "MalariaMin",
                "MalariaMean",
                "MalariaMax",
                "HIVTotal",
                "TBTotal",
                "CovidPeriodMonths",
                "MaxPostCovidTime",
            ],
            build_routine_summary(routine_panel),
        )
        routine_state_rows, routine_transition_rows, routine_state_cutoffs = build_routine_state_outputs(routine_panel)
        write_csv(
            PROCESSED / "routine_malaria_burden_states_preview.csv",
            [
                "Region",
                "MonthStart",
                "Period",
                "MalariaCases",
                "State",
                "StateMethod",
                "RegionLowCutoff",
                "RegionHighCutoff",
            ],
            routine_state_rows,
        )
        write_csv(
            PROCESSED / "routine_malaria_state_transitions_preview.csv",
            ["Region", "FromState", "ToState", "Count", "Probability"],
            routine_transition_rows,
        )

    write_inventory(rows, indicator_summary, panel, state_cutoffs, routine_panel, routine_state_cutoffs)
    print("Created processed DHS summaries and docs/data_inventory.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
