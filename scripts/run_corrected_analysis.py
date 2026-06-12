#!/usr/bin/env python3
"""Run corrected diagnostics for the Ghana routine-malaria HMM analysis."""

from __future__ import annotations

import csv
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "codebase" / "src"
sys.path.insert(0, str(SRC))

from malaria_markov.hmm import fit_gaussian_hmm, model_parameter_count, normal_logpdf, posterior_probabilities, viterbi  # noqa: E402


PROCESSED = ROOT / "data" / "processed"
RESULT_TABLES = ROOT / "results" / "tables"
RESULT_FIGURES = ROOT / "results" / "figures"
DOCS = ROOT / "docs"
ROUTINE_PANEL = PROCESSED / "routine_indicators_region_month.csv"
BOOTSTRAP_REPLICATES = 50
BOOTSTRAP_BLOCK_MONTHS = 12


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
    return (
        -2 * log_likelihood + 2 * n_parameters,
        -2 * log_likelihood + n_parameters * math.log(n_observations),
    )


def normal_cdf(value: float, mean: float, variance: float) -> float:
    return 0.5 * (1 + math.erf((value - mean) / math.sqrt(2 * max(variance, 1e-12))))


def solve_linear_system(matrix: list[list[float]], vector: list[float]) -> list[float]:
    n = len(vector)
    augmented = [row[:] + [vector[index]] for index, row in enumerate(matrix)]
    for column in range(n):
        pivot = max(range(column, n), key=lambda row: abs(augmented[row][column]))
        if abs(augmented[pivot][column]) < 1e-12:
            raise ValueError("singular design matrix")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        pivot_value = augmented[column][column]
        augmented[column] = [value / pivot_value for value in augmented[column]]
        for row in range(n):
            if row == column:
                continue
            factor = augmented[row][column]
            augmented[row] = [
                augmented[row][entry] - factor * augmented[column][entry] for entry in range(n + 1)
            ]
    return [augmented[row][-1] for row in range(n)]


def fit_gaussian_regression(observations: list[float], design: list[list[float]]) -> tuple[list[float], float, float]:
    p = len(design[0])
    xtx = [[0.0 for _ in range(p)] for _ in range(p)]
    xty = [0.0 for _ in range(p)]
    for row, y in zip(design, observations):
        for i in range(p):
            xty[i] += row[i] * y
            for j in range(p):
                xtx[i][j] += row[i] * row[j]
    beta = solve_linear_system(xtx, xty)
    residuals = [y - sum(beta[j] * row[j] for j in range(p)) for y, row in zip(observations, design)]
    variance = max(sum(residual * residual for residual in residuals) / len(observations), 1e-12)
    log_likelihood = sum(normal_logpdf(residual, 0.0, variance) for residual in residuals)
    return beta, variance, log_likelihood


def seasonal_design(rows: list[dict]) -> list[list[float]]:
    n = len(rows)
    design = []
    for index, row in enumerate(rows):
        angle = 2 * math.pi * row["Month"] / 12
        second_angle = 4 * math.pi * row["Month"] / 12
        centered_time = (index - (n - 1) / 2) / n
        design.append(
            [
                1.0,
                centered_time,
                math.sin(angle),
                math.cos(angle),
                math.sin(second_angle),
                math.cos(second_angle),
                float(row["CovidPeriod"]),
            ]
        )
    return design


def model_comparison(region_rows: list[dict]) -> list[dict]:
    observations = [math.log(row["MalariaCases"]) for row in region_rows]
    rows = []

    mean = sum(observations) / len(observations)
    variance = max(sum((value - mean) ** 2 for value in observations) / len(observations), 1e-12)
    log_likelihood = sum(normal_logpdf(value, mean, variance) for value in observations)
    aic, bic = information_criteria(log_likelihood, 2, len(observations))
    rows.append(
        {
            "Model": "one_state_gaussian",
            "States": 1,
            "LogLikelihood": log_likelihood,
            "Parameters": 2,
            "AIC": aic,
            "BIC": bic,
            "Notes": "single Gaussian on log counts",
        }
    )

    design = seasonal_design(region_rows)
    beta, residual_variance, seasonal_log_likelihood = fit_gaussian_regression(observations, design)
    seasonal_parameters = len(beta) + 1
    aic, bic = information_criteria(seasonal_log_likelihood, seasonal_parameters, len(observations))
    rows.append(
        {
            "Model": "seasonal_trend_covid_gaussian",
            "States": "",
            "LogLikelihood": seasonal_log_likelihood,
            "Parameters": seasonal_parameters,
            "AIC": aic,
            "BIC": bic,
            "Notes": "intercept, trend, two annual harmonics, COVID-period flag",
        }
    )

    for states in [2, 3]:
        model = fit_gaussian_hmm(observations, states)
        parameters = model_parameter_count(states)
        aic, bic = information_criteria(model.log_likelihood, parameters, len(observations))
        rows.append(
            {
                "Model": f"hmm_{states}_state",
                "States": states,
                "LogLikelihood": model.log_likelihood,
                "Parameters": parameters,
                "AIC": aic,
                "BIC": bic,
                "Notes": "Gaussian HMM on log counts",
            }
        )
    return rows


def overlap_coefficient(mean_a: float, var_a: float, mean_b: float, var_b: float) -> float:
    sd_a = math.sqrt(var_a)
    sd_b = math.sqrt(var_b)
    lower = min(mean_a - 5 * sd_a, mean_b - 5 * sd_b)
    upper = max(mean_a + 5 * sd_a, mean_b + 5 * sd_b)
    steps = 2000
    dx = (upper - lower) / steps
    area = 0.0
    for index in range(steps):
        x = lower + (index + 0.5) * dx
        area += min(math.exp(normal_logpdf(x, mean_a, var_a)), math.exp(normal_logpdf(x, mean_b, var_b))) * dx
    return area


def predictive_pit(observations: list[float], model) -> list[float]:
    state_probabilities = model.start_probabilities[:]
    pits = []
    for observation in observations:
        cdf = sum(
            state_probabilities[state] * normal_cdf(observation, model.means[state], model.variances[state])
            for state in range(model.n_states)
        )
        pits.append(min(max(cdf, 1e-8), 1 - 1e-8))
        likelihoods = [
            math.exp(normal_logpdf(observation, model.means[state], model.variances[state]))
            for state in range(model.n_states)
        ]
        normalizer = sum(state_probabilities[state] * likelihoods[state] for state in range(model.n_states))
        if normalizer <= 0:
            posterior = [1 / model.n_states for _ in range(model.n_states)]
        else:
            posterior = [
                state_probabilities[state] * likelihoods[state] / normalizer for state in range(model.n_states)
            ]
        state_probabilities = [
            sum(posterior[state] * model.transition_matrix[state][next_state] for state in range(model.n_states))
            for next_state in range(model.n_states)
        ]
    return pits


def lag1_autocorrelation(values: list[float]) -> float:
    if len(values) < 3:
        return float("nan")
    mean = sum(values) / len(values)
    numerator = sum((values[i] - mean) * (values[i - 1] - mean) for i in range(1, len(values)))
    denominator = sum((value - mean) ** 2 for value in values)
    return numerator / denominator if denominator else float("nan")


def ks_uniform_d(values: list[float]) -> float:
    ordered = sorted(values)
    n = len(ordered)
    return max(max(abs((i + 1) / n - value), abs(value - i / n)) for i, value in enumerate(ordered))


def percentile(values: list[float], q: float) -> float:
    ordered = sorted(values)
    if not ordered:
        return float("nan")
    if len(ordered) == 1:
        return ordered[0]
    position = (len(ordered) - 1) * q
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[int(position)]
    fraction = position - lower
    return ordered[lower] + (ordered[upper] - ordered[lower]) * fraction


def block_bootstrap_indices(n: int, block_size: int, rng: random.Random) -> list[int]:
    indices = []
    while len(indices) < n:
        start = rng.randrange(0, n)
        indices.extend((start + offset) % n for offset in range(block_size))
    return indices[:n]


def summarize_bootstrap(region: str, observations: list[float], rng: random.Random) -> list[dict]:
    estimates: defaultdict[str, list[float]] = defaultdict(list)
    for _replicate in range(BOOTSTRAP_REPLICATES):
        indices = block_bootstrap_indices(len(observations), BOOTSTRAP_BLOCK_MONTHS, rng)
        sample = [observations[index] for index in indices]
        try:
            model = fit_gaussian_hmm(sample, 2, max_iterations=150)
        except Exception:
            continue
        for state, label in enumerate(["lower", "higher"]):
            self_transition = model.transition_matrix[state][state]
            estimates[f"{label}_median_count"].append(math.exp(model.means[state]))
            estimates[f"{label}_mean_count"].append(math.exp(model.means[state] + model.variances[state] / 2))
            estimates[f"{label}_self_transition"].append(self_transition)
            estimates[f"{label}_duration_months"].append(
                1 / (1 - self_transition) if self_transition < 1 else float("inf")
            )

    rows = []
    for metric, values in sorted(estimates.items()):
        finite = [value for value in values if math.isfinite(value)]
        rows.append(
            {
                "Region": region,
                "Metric": metric,
                "BootstrapReplicates": len(finite),
                "EstimateMedian": round(percentile(finite, 0.5), 6),
                "CI2.5": round(percentile(finite, 0.025), 6),
                "CI97.5": round(percentile(finite, 0.975), 6),
            }
        )
    return rows


def run_diagnostics(rows: list[dict]) -> dict[str, list[dict]]:
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_region[row["Region"]].append(row)

    model_rows = []
    separation_rows = []
    month_rows = []
    covid_rows = []
    residual_rows = []
    decoded_rows = []
    bootstrap_rows = []
    rng = random.Random(20260608)

    for region, region_rows in sorted(by_region.items()):
        ordered = sorted(region_rows, key=lambda item: item["MonthStart"])
        observations = [math.log(row["MalariaCases"]) for row in ordered]
        region_model_rows = model_comparison(ordered)
        best_aic = min(region_model_rows, key=lambda row: row["AIC"])
        best_bic = min(region_model_rows, key=lambda row: row["BIC"])
        for row in region_model_rows:
            model_rows.append(
                {
                    "Region": region,
                    "Model": row["Model"],
                    "States": row["States"],
                    "LogLikelihood": round(row["LogLikelihood"], 6),
                    "Parameters": row["Parameters"],
                    "AIC": round(row["AIC"], 6),
                    "BIC": round(row["BIC"], 6),
                    "BestByAIC": row is best_aic,
                    "BestByBIC": row is best_bic,
                    "Notes": row["Notes"],
                }
            )

        model = fit_gaussian_hmm(observations, 2)
        states = viterbi(observations, model)
        posteriors = posterior_probabilities(observations, model)
        pits = predictive_pit(observations, model)
        residual_rows.append(
            {
                "Region": region,
                "PITMean": round(sum(pits) / len(pits), 6),
                "PITLag1Autocorrelation": round(lag1_autocorrelation([pit - 0.5 for pit in pits]), 6),
                "PITKSDistance": round(ks_uniform_d(pits), 6),
                "MeanDecodedPosterior": round(
                    sum(posterior[state] for posterior, state in zip(posteriors, states)) / len(states), 6
                ),
                "LowConfidenceDecodedShareLT0.80": round(
                    sum(1 for posterior, state in zip(posteriors, states) if posterior[state] < 0.8) / len(states), 6
                ),
            }
        )

        labels = ["lower", "higher"]
        for index, (row, state, posterior) in enumerate(zip(ordered, states, posteriors)):
            decoded_rows.append(
                {
                    "Region": region,
                    "MonthStart": row["MonthStart"],
                    "Year": row["Year"],
                    "Month": row["Month"],
                    "MalariaCases": row["MalariaCases"],
                    "DecodedState": labels[state],
                    "DecodedStatePosterior": round(posterior[state], 6),
                    "CovidPeriod": row["CovidPeriod"],
                    "PostCovidTime": row["PostCovidTime"],
                    "TimeIndex": index,
                }
            )

        pooled_sd = math.sqrt((model.variances[0] + model.variances[1]) / 2)
        separation_rows.append(
            {
                "Region": region,
                "LowerMedianCount": round(math.exp(model.means[0]), 3),
                "HigherMedianCount": round(math.exp(model.means[1]), 3),
                "LowerMeanCountLognormal": round(math.exp(model.means[0] + model.variances[0] / 2), 3),
                "HigherMeanCountLognormal": round(math.exp(model.means[1] + model.variances[1] / 2), 3),
                "MeanLogDifference": round(model.means[1] - model.means[0], 6),
                "PooledSDEffectSize": round((model.means[1] - model.means[0]) / pooled_sd, 6),
                "NormalOverlapCoefficient": round(
                    overlap_coefficient(model.means[0], model.variances[0], model.means[1], model.variances[1]), 6
                ),
            }
        )

        by_month: defaultdict[int, list[int]] = defaultdict(list)
        by_covid: defaultdict[int, list[int]] = defaultdict(list)
        for decoded, source in zip(states, ordered):
            by_month[source["Month"]].append(1 if decoded == 1 else 0)
            by_covid[source["CovidPeriod"]].append(1 if decoded == 1 else 0)
        for month in range(1, 13):
            values = by_month[month]
            month_rows.append(
                {
                    "Region": region,
                    "Month": month,
                    "Observations": len(values),
                    "HigherStateMonths": sum(values),
                    "HigherStateShare": round(sum(values) / len(values), 6) if values else "",
                }
            )
        for covid_period, values in sorted(by_covid.items()):
            covid_rows.append(
                {
                    "Region": region,
                    "CovidPeriod": covid_period,
                    "Observations": len(values),
                    "HigherStateMonths": sum(values),
                    "HigherStateShare": round(sum(values) / len(values), 6) if values else "",
                }
            )

        bootstrap_rows.extend(summarize_bootstrap(region, observations, rng))

    return {
        "model_comparison": model_rows,
        "state_separation": separation_rows,
        "seasonality": month_rows,
        "covid": covid_rows,
        "pseudo_residuals": residual_rows,
        "decoded": decoded_rows,
        "bootstrap": bootstrap_rows,
    }


def create_high_state_month_svg(month_rows: list[dict], path: Path) -> None:
    regions = sorted({row["Region"] for row in month_rows})
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in month_rows:
        by_region[row["Region"]].append(row)

    width = 960
    height = 360
    margin_left = 70
    margin_bottom = 55
    plot_width = width - margin_left - 30
    panel_height = 90
    colors = {"Ashanti": "#377eb8", "Eastern": "#4daf4a", "Volta": "#d95f02"}
    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="25" y="28" font-family="Arial" font-size="19" font-weight="700">Higher HMM state share by month of year</text>',
    ]
    for panel, region in enumerate(regions):
        y_top = 45 + panel * panel_height
        y_bottom = y_top + 60
        rows = sorted(by_region[region], key=lambda row: row["Month"])
        elements.append(f'<text x="25" y="{y_top + 12}" font-family="Arial" font-size="13" font-weight="700">{region}</text>')
        elements.append(f'<line x1="{margin_left}" y1="{y_bottom}" x2="{width - 30}" y2="{y_bottom}" stroke="#333"/>')
        elements.append(f'<line x1="{margin_left}" y1="{y_top}" x2="{margin_left}" y2="{y_bottom}" stroke="#333"/>')
        for row in rows:
            month = int(row["Month"])
            share = float(row["HigherStateShare"])
            x = margin_left + (month - 0.5) * plot_width / 12
            bar_height = share * 55
            elements.append(
                f'<rect x="{x - 22:.2f}" y="{y_bottom - bar_height:.2f}" width="38" height="{bar_height:.2f}" fill="{colors.get(region, "#777")}" opacity="0.85"/>'
            )
            elements.append(f'<text x="{x - 7:.2f}" y="{y_bottom + 15}" font-family="Arial" font-size="10">{month}</text>')
    elements.append(f'<text x="{margin_left}" y="{height - 18}" font-family="Arial" font-size="12">Month of year</text>')
    elements.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(elements))


def write_correction_report(outputs: dict[str, list[dict]]) -> None:
    lines = [
        "# Corrected Analysis Report",
        "",
        "This report addresses the main technical corrections raised in the referee-style critique.",
        "",
        "## Corrections Implemented",
        "",
        "- Added one-state Gaussian and seasonal/trend/COVID Gaussian baselines.",
        "- Explicitly reports AIC and BIC disagreement instead of hiding it.",
        "- Added seasonality diagnostics by decoded state and month of year.",
        "- Added COVID-period state-occupancy diagnostics.",
        "- Added block-bootstrap uncertainty intervals for two-state HMM quantities.",
        "- Added state-separation metrics and posterior decoding confidence.",
        "- Added in-sample one-step filtered PIT diagnostics as a goodness-of-fit screen.",
        "- Corrected count-scale interpretation: `exp(mu)` is a lognormal median, and `exp(mu + sigma^2/2)` is the lognormal mean.",
        "",
        "## Main Findings After Correction",
        "",
    ]

    for region in sorted({row["Region"] for row in outputs["model_comparison"]}):
        rows = [row for row in outputs["model_comparison"] if row["Region"] == region]
        best_aic = next(row for row in rows if row["BestByAIC"] == "True" or row["BestByAIC"] is True)
        best_bic = next(row for row in rows if row["BestByBIC"] == "True" or row["BestByBIC"] is True)
        lines.append(
            f"- {region}: AIC selects `{best_aic['Model']}`; BIC selects `{best_bic['Model']}`."
        )

    lines.extend(
        [
            "",
            "## Generated Outputs",
            "",
            "- `results/tables/corrected_model_comparison.csv`",
            "- `results/tables/hmm_bootstrap_uncertainty.csv`",
            "- `results/tables/hmm_state_separation.csv`",
            "- `results/tables/hmm_seasonality_by_month.csv`",
            "- `results/tables/hmm_covid_period_diagnostics.csv`",
            "- `results/tables/hmm_pseudo_residual_diagnostics.csv`",
            "- `data/processed/routine_hmm_corrected_decoded_states.csv`",
            "- `results/figures/hmm_high_state_by_month.svg`",
            "",
        ]
    )
    DOCS.mkdir(parents=True, exist_ok=True)
    (DOCS / "corrected_analysis_report.md").write_text("\n".join(lines))


def main() -> int:
    rows = read_panel(ROUTINE_PANEL)
    outputs = run_diagnostics(rows)
    write_csv(
        RESULT_TABLES / "corrected_model_comparison.csv",
        ["Region", "Model", "States", "LogLikelihood", "Parameters", "AIC", "BIC", "BestByAIC", "BestByBIC", "Notes"],
        outputs["model_comparison"],
    )
    write_csv(
        RESULT_TABLES / "hmm_state_separation.csv",
        [
            "Region",
            "LowerMedianCount",
            "HigherMedianCount",
            "LowerMeanCountLognormal",
            "HigherMeanCountLognormal",
            "MeanLogDifference",
            "PooledSDEffectSize",
            "NormalOverlapCoefficient",
        ],
        outputs["state_separation"],
    )
    write_csv(
        RESULT_TABLES / "hmm_seasonality_by_month.csv",
        ["Region", "Month", "Observations", "HigherStateMonths", "HigherStateShare"],
        outputs["seasonality"],
    )
    write_csv(
        RESULT_TABLES / "hmm_covid_period_diagnostics.csv",
        ["Region", "CovidPeriod", "Observations", "HigherStateMonths", "HigherStateShare"],
        outputs["covid"],
    )
    write_csv(
        RESULT_TABLES / "hmm_pseudo_residual_diagnostics.csv",
        ["Region", "PITMean", "PITLag1Autocorrelation", "PITKSDistance", "MeanDecodedPosterior", "LowConfidenceDecodedShareLT0.80"],
        outputs["pseudo_residuals"],
    )
    write_csv(
        RESULT_TABLES / "hmm_bootstrap_uncertainty.csv",
        ["Region", "Metric", "BootstrapReplicates", "EstimateMedian", "CI2.5", "CI97.5"],
        outputs["bootstrap"],
    )
    write_csv(
        PROCESSED / "routine_hmm_corrected_decoded_states.csv",
        ["Region", "MonthStart", "Year", "Month", "MalariaCases", "DecodedState", "DecodedStatePosterior", "CovidPeriod", "PostCovidTime", "TimeIndex"],
        outputs["decoded"],
    )
    create_high_state_month_svg(outputs["seasonality"], RESULT_FIGURES / "hmm_high_state_by_month.svg")
    write_correction_report(outputs)
    print("Wrote corrected analysis diagnostics and report.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
