#!/usr/bin/env python3
"""Fit monthly malaria HMMs for the routine indicator dataset."""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "codebase" / "src"
sys.path.insert(0, str(SRC))

from malaria_markov.hmm import fit_gaussian_hmm, model_parameter_count, posterior_probabilities, viterbi  # noqa: E402


PROCESSED = ROOT / "data" / "processed"
RESULT_TABLES = ROOT / "results" / "tables"
RESULT_FIGURES = ROOT / "results" / "figures"
DOCS = ROOT / "docs"
ROUTINE_PANEL = PROCESSED / "routine_indicators_region_month.csv"


STATE_LABELS = {
    2: ["lower", "higher"],
    3: ["low", "moderate", "high"],
}


def read_panel(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))

    parsed = []
    for row in rows:
        parsed.append(
            {
                "Region": row["Region"],
                "Period": row["Period"],
                "Year": int(row["Year"]),
                "Month": int(row["Month"]),
                "MonthStart": row["MonthStart"],
                "MalariaCases": int(row["MalariaCases"]),
                "HIVCases": int(row["HIVCases"]),
                "TBCases": int(row["TBCases"]),
                "CovidPeriod": int(row["CovidPeriod"]),
                "PostCovidTime": int(row["PostCovidTime"]),
            }
        )
    return sorted(parsed, key=lambda item: (item["Region"], item["MonthStart"]))


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def information_criteria(log_likelihood: float, n_parameters: int, n_observations: int) -> tuple[float, float]:
    aic = -2 * log_likelihood + 2 * n_parameters
    bic = -2 * log_likelihood + n_parameters * math.log(n_observations)
    return aic, bic


def state_label(n_states: int, state_index: int) -> str:
    labels = STATE_LABELS.get(n_states)
    if labels:
        return labels[state_index]
    return f"state_{state_index + 1}"


def fit_region_models(rows: list[dict]) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    rows_by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in rows:
        rows_by_region[row["Region"]].append(row)

    model_selection_rows = []
    state_parameter_rows = []
    transition_rows = []
    decoded_rows = []

    for region, region_rows in sorted(rows_by_region.items()):
        ordered = sorted(region_rows, key=lambda item: item["MonthStart"])
        observations = [math.log(row["MalariaCases"]) for row in ordered]
        fitted = {}
        for n_states in [2, 3]:
            model = fit_gaussian_hmm(observations, n_states)
            n_parameters = model_parameter_count(n_states)
            aic, bic = information_criteria(model.log_likelihood, n_parameters, len(observations))
            fitted[n_states] = (model, aic, bic, n_parameters)
            model_selection_rows.append(
                {
                    "Region": region,
                    "States": n_states,
                    "Observations": len(observations),
                    "LogLikelihood": round(model.log_likelihood, 6),
                    "Parameters": n_parameters,
                    "AIC": round(aic, 6),
                    "BIC": round(bic, 6),
                    "Iterations": model.iterations,
                }
            )

        selected_states = min(fitted, key=lambda n_states: fitted[n_states][2])
        selected_model, _aic, selected_bic, _n_parameters = fitted[selected_states]
        decoded_states = viterbi(observations, selected_model)
        posteriors = posterior_probabilities(observations, selected_model)

        for state in range(selected_model.n_states):
            self_transition = selected_model.transition_matrix[state][state]
            expected_duration = 1 / (1 - self_transition) if self_transition < 1 else float("inf")
            state_parameter_rows.append(
                {
                    "Region": region,
                    "SelectedStates": selected_states,
                    "StateIndex": state + 1,
                    "StateLabel": state_label(selected_states, state),
                    "MeanLogMalariaCases": round(selected_model.means[state], 6),
                    "MedianMalariaCases": round(math.exp(selected_model.means[state]), 3),
                    "MeanMalariaCasesLognormal": round(
                        math.exp(selected_model.means[state] + selected_model.variances[state] / 2),
                        3,
                    ),
                    "SDLogMalariaCases": round(math.sqrt(selected_model.variances[state]), 6),
                    "StartProbability": round(selected_model.start_probabilities[state], 6),
                    "SelfTransitionProbability": round(self_transition, 6),
                    "ExpectedDurationMonths": round(expected_duration, 3),
                    "SelectedModelBIC": round(selected_bic, 6),
                }
            )

        for from_state in range(selected_model.n_states):
            for to_state in range(selected_model.n_states):
                transition_rows.append(
                    {
                        "Region": region,
                        "SelectedStates": selected_states,
                        "FromStateIndex": from_state + 1,
                        "FromStateLabel": state_label(selected_states, from_state),
                        "ToStateIndex": to_state + 1,
                        "ToStateLabel": state_label(selected_states, to_state),
                        "Probability": round(selected_model.transition_matrix[from_state][to_state], 6),
                    }
                )

        for row, observation, decoded_state, posterior in zip(ordered, observations, decoded_states, posteriors):
            decoded_rows.append(
                {
                    "Region": region,
                    "MonthStart": row["MonthStart"],
                    "Period": row["Period"],
                    "MalariaCases": row["MalariaCases"],
                    "LogMalariaCases": round(observation, 6),
                    "SelectedStates": selected_states,
                    "DecodedStateIndex": decoded_state + 1,
                    "DecodedStateLabel": state_label(selected_states, decoded_state),
                    "DecodedStatePosteriorProbability": round(posterior[decoded_state], 6),
                    "HIVCases": row["HIVCases"],
                    "TBCases": row["TBCases"],
                    "CovidPeriod": row["CovidPeriod"],
                    "PostCovidTime": row["PostCovidTime"],
                }
            )

    return model_selection_rows, state_parameter_rows, transition_rows, decoded_rows


def summarize_decoded_states(decoded_rows: list[dict]) -> list[dict]:
    counts: defaultdict[tuple[str, str], int] = defaultdict(int)
    totals: defaultdict[str, int] = defaultdict(int)
    for row in decoded_rows:
        key = (row["Region"], row["DecodedStateLabel"])
        counts[key] += 1
        totals[row["Region"]] += 1

    summary = []
    for (region, label), count in sorted(counts.items()):
        summary.append(
            {
                "Region": region,
                "DecodedStateLabel": label,
                "Months": count,
                "Share": round(count / totals[region], 6),
            }
        )
    return summary


def create_svg(decoded_rows: list[dict], path: Path) -> None:
    colors = {
        "lower": "#377eb8",
        "higher": "#d95f02",
        "low": "#377eb8",
        "moderate": "#f0a202",
        "high": "#d95f02",
    }
    regions = sorted({row["Region"] for row in decoded_rows})
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in decoded_rows:
        by_region[row["Region"]].append(row)

    width = 1000
    panel_height = 210
    margin_left = 90
    margin_right = 30
    margin_top = 45
    chart_height = 135
    timeline_height = 18
    height = margin_top + panel_height * len(regions) + 30
    plot_width = width - margin_left - margin_right

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="30" y="28" font-family="Arial" font-size="20" font-weight="700">Monthly malaria cases and decoded HMM regimes</text>',
    ]

    for panel_index, region in enumerate(regions):
        rows = sorted(by_region[region], key=lambda item: item["MonthStart"])
        cases = [int(row["MalariaCases"]) for row in rows]
        min_cases = min(cases)
        max_cases = max(cases)
        y0 = margin_top + panel_index * panel_height
        chart_top = y0 + 25
        chart_bottom = chart_top + chart_height
        timeline_top = chart_bottom + 12

        elements.extend(
            [
                f'<text x="30" y="{y0 + 20}" font-family="Arial" font-size="16" font-weight="700">{region}</text>',
                f'<line x1="{margin_left}" y1="{chart_bottom}" x2="{width - margin_right}" y2="{chart_bottom}" stroke="#333" stroke-width="1"/>',
                f'<line x1="{margin_left}" y1="{chart_top}" x2="{margin_left}" y2="{chart_bottom}" stroke="#333" stroke-width="1"/>',
                f'<text x="25" y="{chart_top + 5}" font-family="Arial" font-size="11">{max_cases:,}</text>',
                f'<text x="25" y="{chart_bottom}" font-family="Arial" font-size="11">{min_cases:,}</text>',
            ]
        )

        points = []
        for index, row in enumerate(rows):
            x = margin_left + (plot_width * index / (len(rows) - 1))
            if max_cases == min_cases:
                y = chart_bottom - chart_height / 2
            else:
                y = chart_bottom - ((int(row["MalariaCases"]) - min_cases) / (max_cases - min_cases)) * chart_height
            points.append(f"{x:.2f},{y:.2f}")

            rect_x = margin_left + (plot_width * index / len(rows))
            rect_width = plot_width / len(rows) + 0.5
            color = colors.get(row["DecodedStateLabel"], "#777777")
            elements.append(
                f'<rect x="{rect_x:.2f}" y="{timeline_top}" width="{rect_width:.2f}" height="{timeline_height}" fill="{color}" opacity="0.85"/>'
            )

        elements.append(
            f'<polyline fill="none" stroke="#111111" stroke-width="2" points="{" ".join(points)}"/>'
        )
        elements.append(
            f'<text x="{margin_left}" y="{timeline_top + timeline_height + 15}" font-family="Arial" font-size="11">2016</text>'
        )
        elements.append(
            f'<text x="{width - margin_right - 28}" y="{timeline_top + timeline_height + 15}" font-family="Arial" font-size="11">2023</text>'
        )

    legend_y = height - 15
    legend_x = 560
    for label in ["low", "moderate", "high", "lower", "higher"]:
        if any(row["DecodedStateLabel"] == label for row in decoded_rows):
            color = colors[label]
            elements.append(f'<rect x="{legend_x}" y="{legend_y - 12}" width="14" height="14" fill="{color}"/>')
            elements.append(f'<text x="{legend_x + 20}" y="{legend_y}" font-family="Arial" font-size="12">{label}</text>')
            legend_x += 100

    elements.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(elements))


def write_analysis_summary(
    model_selection_rows: list[dict],
    state_parameter_rows: list[dict],
    decoded_summary_rows: list[dict],
) -> None:
    selected = {}
    for row in state_parameter_rows:
        selected[row["Region"]] = row["SelectedStates"]

    lines = [
        "# Routine HMM Analysis Summary",
        "",
        "This exploratory HMM summary is superseded for interpretation by `docs/corrected_analysis_report.md`, which adds seasonal/trend/COVID baselines, uncertainty intervals, and diagnostics.",
        "",
        "Data source: Issah Seidu, `Indicators Data`, Mendeley Data, Version 1, DOI `10.17632/r3c3cr7x6g.1`, published 11 May 2026.",
        "",
        "## Model Scope",
        "",
        "- Input: monthly malaria case counts for Ashanti, Eastern, and Volta from January 2016 through December 2023.",
        "- Model: separate univariate Gaussian HMMs fit to log monthly malaria counts for each region.",
        "- Model selection: 2-state and 3-state models compared by BIC within each region.",
        "- Interpretation: regimes are monthly count regimes, not incidence regimes, because population denominators are not in the dataset.",
        "",
        "## Selected Models",
        "",
        "| Region | Selected states |",
        "| --- | ---: |",
    ]
    for region, states in sorted(selected.items()):
        lines.append(f"| {region} | {states} |")

    lines.extend(
        [
            "",
            "## Model Selection",
            "",
            "| Region | States | Log likelihood | AIC | BIC |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for row in model_selection_rows:
        lines.append(
            f"| {row['Region']} | {row['States']} | {row['LogLikelihood']} | {row['AIC']} | {row['BIC']} |"
        )

    lines.extend(
        [
            "",
            "## Decoded State Occupancy",
            "",
            "| Region | State | Months | Share |",
            "| --- | --- | ---: | ---: |",
        ]
    )
    for row in decoded_summary_rows:
        lines.append(f"| {row['Region']} | {row['DecodedStateLabel']} | {row['Months']} | {row['Share']} |")

    lines.extend(
        [
            "",
            "## Outputs",
            "",
            "- `results/tables/hmm_model_selection.csv`",
            "- `results/tables/hmm_state_parameters.csv`",
            "- `results/tables/hmm_transition_matrices.csv`",
            "- `results/tables/hmm_decoded_state_occupancy.csv`",
            "- `data/processed/routine_hmm_decoded_states.csv`",
            "- `results/figures/routine_hmm_decoded_states.svg`",
            "",
        ]
    )
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "routine_hmm_analysis.md").write_text("\n".join(lines))


def main() -> int:
    if not ROUTINE_PANEL.exists():
        raise SystemExit(f"Missing processed routine panel: {ROUTINE_PANEL}")

    rows = read_panel(ROUTINE_PANEL)
    model_selection_rows, state_parameter_rows, transition_rows, decoded_rows = fit_region_models(rows)
    decoded_summary_rows = summarize_decoded_states(decoded_rows)

    write_csv(
        RESULT_TABLES / "hmm_model_selection.csv",
        ["Region", "States", "Observations", "LogLikelihood", "Parameters", "AIC", "BIC", "Iterations"],
        model_selection_rows,
    )
    write_csv(
        RESULT_TABLES / "hmm_state_parameters.csv",
        [
            "Region",
            "SelectedStates",
            "StateIndex",
            "StateLabel",
            "MeanLogMalariaCases",
            "MedianMalariaCases",
            "MeanMalariaCasesLognormal",
            "SDLogMalariaCases",
            "StartProbability",
            "SelfTransitionProbability",
            "ExpectedDurationMonths",
            "SelectedModelBIC",
        ],
        state_parameter_rows,
    )
    write_csv(
        RESULT_TABLES / "hmm_transition_matrices.csv",
        [
            "Region",
            "SelectedStates",
            "FromStateIndex",
            "FromStateLabel",
            "ToStateIndex",
            "ToStateLabel",
            "Probability",
        ],
        transition_rows,
    )
    write_csv(
        RESULT_TABLES / "hmm_decoded_state_occupancy.csv",
        ["Region", "DecodedStateLabel", "Months", "Share"],
        decoded_summary_rows,
    )
    write_csv(
        PROCESSED / "routine_hmm_decoded_states.csv",
        [
            "Region",
            "MonthStart",
            "Period",
            "MalariaCases",
            "LogMalariaCases",
            "SelectedStates",
            "DecodedStateIndex",
            "DecodedStateLabel",
            "DecodedStatePosteriorProbability",
            "HIVCases",
            "TBCases",
            "CovidPeriod",
            "PostCovidTime",
        ],
        decoded_rows,
    )
    create_svg(decoded_rows, RESULT_FIGURES / "routine_hmm_decoded_states.svg")
    write_analysis_summary(model_selection_rows, state_parameter_rows, decoded_summary_rows)
    print("Fitted routine malaria HMMs and wrote tables, decoded states, figure, and summary.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
