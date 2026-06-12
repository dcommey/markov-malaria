#!/usr/bin/env python3
"""Fair-comparison experiment: do latent regimes survive after seasonality?

This script complements run_corrected_analysis.py. It addresses the central
referee concern that comparing a *seasonal* regression against a *seasonless*
HMM is an unfair test. Here we:

  1. Fit the seasonal/trend/COVID OLS baseline and report interpretable,
     uncertainty-quantified coefficients (seasonal amplitude, peak month,
     annual trend, multiplicative COVID-period effect, R^2).
  2. Remove the fitted seasonal/trend/COVID mean and fit one-state Gaussian
     and two-state Gaussian HMM models to the *residuals*. If the two-state
     HMM does not beat the one-state model on deseasonalised residuals, then
     no latent regime structure survives once seasonality is accounted for.
  3. Quantify how seasonal the decoded high-state labels are, before vs after
     deseasonalisation, using the spread of monthly high-state shares.

All quantities are computed from the real Mendeley routine-surveillance panel.
"""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "codebase" / "src"))

from malaria_markov.hmm import fit_gaussian_hmm, normal_logpdf, viterbi  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
RESULT_TABLES = ROOT / "results" / "tables"
PANEL = PROCESSED / "routine_indicators_region_month.csv"


def read_panel(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    parsed = []
    for row in rows:
        parsed.append(
            {
                "Region": row["Region"],
                "MonthStart": row["MonthStart"],
                "Year": int(row["Year"]),
                "Month": int(row["Month"]),
                "MalariaCases": int(row["MalariaCases"]),
                "CovidPeriod": int(row["CovidPeriod"]),
            }
        )
    return sorted(parsed, key=lambda item: (item["Region"], item["MonthStart"]))


def design_row(index: int, n: int, month: int, covid: int) -> list[float]:
    angle = 2 * math.pi * month / 12
    angle2 = 4 * math.pi * month / 12
    centered = (index - (n - 1) / 2) / n
    return [1.0, centered, math.sin(angle), math.cos(angle), math.sin(angle2), math.cos(angle2), float(covid)]


def matmul_t(design: list[list[float]]) -> list[list[float]]:
    p = len(design[0])
    xtx = [[0.0] * p for _ in range(p)]
    for row in design:
        for i in range(p):
            for j in range(p):
                xtx[i][j] += row[i] * row[j]
    return xtx


def invert(matrix: list[list[float]]) -> list[list[float]]:
    n = len(matrix)
    aug = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(aug[r][col]))
        aug[col], aug[pivot] = aug[pivot], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(n):
            if r != col:
                f = aug[r][col]
                aug[r] = [aug[r][k] - f * aug[col][k] for k in range(2 * n)]
    return [row[n:] for row in aug]


def ols(observations: list[float], design: list[list[float]]):
    p = len(design[0])
    n = len(observations)
    xtx = matmul_t(design)
    xty = [sum(design[t][i] * observations[t] for t in range(n)) for i in range(p)]
    xtx_inv = invert(xtx)
    beta = [sum(xtx_inv[i][j] * xty[j] for j in range(p)) for i in range(p)]
    fitted = [sum(beta[j] * design[t][j] for j in range(p)) for t in range(n)]
    residuals = [observations[t] - fitted[t] for t in range(n)]
    rss = sum(r * r for r in residuals)
    sigma2_unbiased = rss / (n - p)
    tss = sum((y - sum(observations) / n) ** 2 for y in observations)
    r2 = 1 - rss / tss
    cov_beta = [[sigma2_unbiased * xtx_inv[i][j] for j in range(p)] for i in range(p)]
    se = [math.sqrt(cov_beta[i][i]) for i in range(p)]
    return beta, se, residuals, sigma2_unbiased, r2


def info_criteria(loglik: float, k: int, n: int) -> tuple[float, float]:
    return -2 * loglik + 2 * k, -2 * loglik + k * math.log(n)


def gaussian_loglik_mle(values: list[float]) -> tuple[float, float, float]:
    n = len(values)
    mean = sum(values) / n
    var = max(sum((v - mean) ** 2 for v in values) / n, 1e-12)
    ll = sum(normal_logpdf(v, mean, var) for v in values)
    return ll, mean, var


def overlap_coefficient(m0, v0, m1, v1) -> float:
    s0, s1 = math.sqrt(v0), math.sqrt(v1)
    lo = min(m0 - 5 * s0, m1 - 5 * s1)
    hi = max(m0 + 5 * s0, m1 + 5 * s1)
    steps = 4000
    dx = (hi - lo) / steps
    area = 0.0
    for i in range(steps):
        x = lo + (i + 0.5) * dx
        area += min(math.exp(normal_logpdf(x, m0, v0)), math.exp(normal_logpdf(x, m1, v1))) * dx
    return area


def monthly_high_shares(states: list[int], months: list[int]) -> dict[int, float]:
    by_month: defaultdict[int, list[int]] = defaultdict(list)
    for s, m in zip(states, months):
        by_month[m].append(1 if s == 1 else 0)
    return {m: (sum(v) / len(v) if v else 0.0) for m, v in by_month.items()}


def spread(shares: dict[int, float]) -> tuple[float, float]:
    vals = list(shares.values())
    mean = sum(vals) / len(vals)
    sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / len(vals))
    return max(vals) - min(vals), sd


def main() -> int:
    rows = read_panel(PANEL)
    by_region: defaultdict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_region[row["Region"]].append(row)

    seasonal_rows = []
    regime_rows = []
    seasonality_compare_rows = []

    coef_names = ["intercept", "trend", "sin1", "cos1", "sin2", "cos2", "covid"]

    for region in sorted(by_region):
        rr = sorted(by_region[region], key=lambda x: x["MonthStart"])
        n = len(rr)
        y = [math.log(r["MalariaCases"]) for r in rr]
        months = [r["Month"] for r in rr]
        design = [design_row(i, n, rr[i]["Month"], rr[i]["CovidPeriod"]) for i in range(n)]
        beta, se, residuals, sigma2u, r2 = ols(y, design)

        # interpretable seasonal summaries
        amp1 = math.sqrt(beta[2] ** 2 + beta[3] ** 2)  # first-harmonic amplitude (log scale)
        peak_angle = math.atan2(beta[2], beta[3])  # month maximising first harmonic
        peak_month = (peak_angle * 12 / (2 * math.pi)) % 12
        peak_month = 12 if round(peak_month) == 0 else round(peak_month)
        # trend coefficient is on centred-time/n scale; convert to per-year change
        # centred = (i-(n-1)/2)/n ; one year = 12 index units -> delta centred = 12/n
        trend_per_year_log = beta[1] * 12 / n
        covid_mult = math.exp(beta[6])
        covid_mult_lo = math.exp(beta[6] - 1.96 * se[6])
        covid_mult_hi = math.exp(beta[6] + 1.96 * se[6])

        for name, b, s in zip(coef_names, beta, se):
            seasonal_rows.append(
                {
                    "Region": region,
                    "Coefficient": name,
                    "Estimate": round(b, 6),
                    "StdError": round(s, 6),
                    "tValue": round(b / s, 4) if s > 0 else "",
                }
            )
        seasonal_rows.append({"Region": region, "Coefficient": "R2", "Estimate": round(r2, 6), "StdError": "", "tValue": ""})
        seasonal_rows.append(
            {"Region": region, "Coefficient": "first_harmonic_peak_month", "Estimate": peak_month, "StdError": "", "tValue": ""}
        )
        seasonal_rows.append(
            {"Region": region, "Coefficient": "first_harmonic_amplitude_log", "Estimate": round(amp1, 6), "StdError": "", "tValue": ""}
        )
        seasonal_rows.append(
            {"Region": region, "Coefficient": "trend_per_year_log", "Estimate": round(trend_per_year_log, 6), "StdError": "", "tValue": ""}
        )
        seasonal_rows.append(
            {"Region": region, "Coefficient": "covid_mult_effect", "Estimate": round(covid_mult, 6),
             "StdError": f"[{covid_mult_lo:.3f},{covid_mult_hi:.3f}]", "tValue": ""}
        )

        # --- regime test on residuals ---
        ll1, m1mle, v1mle = gaussian_loglik_mle(residuals)
        aic1, bic1 = info_criteria(ll1, 2, n)

        hmm_res = fit_gaussian_hmm(residuals, 2)
        aic2, bic2 = info_criteria(hmm_res.log_likelihood, 7, n)
        overlap_res = overlap_coefficient(hmm_res.means[0], hmm_res.variances[0], hmm_res.means[1], hmm_res.variances[1])
        decoded_res = viterbi(residuals, hmm_res)
        pooled_sd_res = math.sqrt((hmm_res.variances[0] + hmm_res.variances[1]) / 2)
        eff_res = (hmm_res.means[1] - hmm_res.means[0]) / pooled_sd_res

        regime_rows.append(
            {
                "Region": region,
                "ResidualModel": "one_state_gaussian",
                "LogLikelihood": round(ll1, 4),
                "Parameters": 2,
                "AIC": round(aic1, 4),
                "BIC": round(bic1, 4),
            }
        )
        regime_rows.append(
            {
                "Region": region,
                "ResidualModel": "two_state_hmm",
                "LogLikelihood": round(hmm_res.log_likelihood, 4),
                "Parameters": 7,
                "AIC": round(aic2, 4),
                "BIC": round(bic2, 4),
            }
        )

        # seasonality of decoded labels before vs after deseasonalisation
        hmm_raw = fit_gaussian_hmm(y, 2)
        decoded_raw = viterbi(y, hmm_raw)
        shares_raw = monthly_high_shares(decoded_raw, months)
        shares_res = monthly_high_shares(decoded_res, months)
        range_raw, sd_raw = spread(shares_raw)
        range_res, sd_res = spread(shares_res)
        seasonality_compare_rows.append(
            {
                "Region": region,
                "RawHMM_MonthShareRange": round(range_raw, 4),
                "RawHMM_MonthShareSD": round(sd_raw, 4),
                "ResidualHMM_MonthShareRange": round(range_res, 4),
                "ResidualHMM_MonthShareSD": round(sd_res, 4),
                "ResidualHMM_EffectSize": round(eff_res, 4),
                "ResidualHMM_Overlap": round(overlap_res, 4),
                "RegimeSurvivesBIC": "yes" if bic2 < bic1 else "no",
                "RegimeSurvivesAIC": "yes" if aic2 < aic1 else "no",
            }
        )

    RESULT_TABLES.mkdir(parents=True, exist_ok=True)

    def write(path, fields, data):
        with path.open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(data)

    write(RESULT_TABLES / "seasonal_model_coefficients.csv",
          ["Region", "Coefficient", "Estimate", "StdError", "tValue"], seasonal_rows)
    write(RESULT_TABLES / "residual_regime_test.csv",
          ["Region", "ResidualModel", "LogLikelihood", "Parameters", "AIC", "BIC"], regime_rows)
    write(RESULT_TABLES / "seasonality_before_after.csv",
          ["Region", "RawHMM_MonthShareRange", "RawHMM_MonthShareSD", "ResidualHMM_MonthShareRange",
           "ResidualHMM_MonthShareSD", "ResidualHMM_EffectSize", "ResidualHMM_Overlap",
           "RegimeSurvivesBIC", "RegimeSurvivesAIC"], seasonality_compare_rows)

    print("=== Seasonal model coefficients (with SE) ===")
    for r in seasonal_rows:
        print(r)
    print("\n=== Residual regime test (AIC/BIC) ===")
    for r in regime_rows:
        print(r)
    print("\n=== Seasonality before/after deseasonalisation ===")
    for r in seasonality_compare_rows:
        print(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
