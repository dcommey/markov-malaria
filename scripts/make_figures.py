#!/usr/bin/env python3
"""Generate publication-quality figures for the manuscript (matplotlib -> PDF).

Reads only generated artefacts (decoded states and corrected diagnostic tables)
so figures are reproducible from the analysis outputs. Produces vector PDFs in
results/figures/ that are embedded directly by the LaTeX source.
"""
from __future__ import annotations

import csv
import math
import os
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "tmp" / "matplotlib"
XDG_CACHE = ROOT / "tmp" / "cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
(XDG_CACHE / "fontconfig").mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))
os.environ.setdefault("XDG_CACHE_HOME", str(XDG_CACHE))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator

TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
PROCESSED = ROOT / "data" / "processed"

# Okabe-Ito colourblind-safe palette
C_LOW = "#56B4E9"     # sky blue
C_HIGH = "#D55E00"    # vermillion
C_GREEN = "#009E73"
C_GREY = "#999999"
REGIONS = ["Ashanti", "Eastern", "Volta"]
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.linewidth": 0.7,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as h:
        return list(csv.DictReader(h))


def fig_decoded():
    rows = read_csv(PROCESSED / "routine_hmm_corrected_decoded_states.csv")
    by = defaultdict(list)
    for r in rows:
        by[r["Region"]].append(r)
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.6), sharex=True)
    for ax, region in zip(axes, REGIONS):
        rr = sorted(by[region], key=lambda x: x["MonthStart"])
        x = list(range(len(rr)))
        y = [int(r["MalariaCases"]) for r in rr]
        states = [1 if r["DecodedState"] == "higher" else 0 for r in rr]
        ax.plot(x, y, color="#222222", lw=1.3, zorder=3)
        # shade higher-state months
        for i, s in enumerate(states):
            if s == 1:
                ax.axvspan(i - 0.5, i + 0.5, color=C_HIGH, alpha=0.16, lw=0, zorder=1)
        # mark points by state
        ax.scatter([i for i in x if states[i] == 1], [y[i] for i in x if states[i] == 1],
                   s=14, color=C_HIGH, zorder=4, label="higher")
        ax.scatter([i for i in x if states[i] == 0], [y[i] for i in x if states[i] == 0],
                   s=14, color=C_LOW, zorder=4, label="lower")
        ax.set_ylabel("Malaria cases")
        ax.set_title(region, loc="left", fontweight="bold")
        ax.grid(True, axis="y", color=C_GREY, alpha=0.3, lw=0.5)
        ax.margins(x=0.01)
        ax.ticklabel_format(axis="y", style="plain")
        ax.yaxis.set_major_formatter(lambda v, _: f"{int(v):,}")
    # x ticks at January of each year
    yearstart = [i for i, r in enumerate(sorted(by[REGIONS[0]], key=lambda x: x["MonthStart"]))
                 if int(r["Month"]) == 1]
    yearlabels = [sorted(by[REGIONS[0]], key=lambda x: x["MonthStart"])[i]["Year"] for i in yearstart]
    axes[-1].set_xticks(yearstart)
    axes[-1].set_xticklabels(yearlabels)
    axes[-1].set_xlabel("Year")
    handles = [Patch(facecolor=C_HIGH, label="higher state"), Patch(facecolor=C_LOW, label="lower state")]
    axes[0].legend(handles=handles, loc="upper right", frameon=False, ncol=2, fontsize=8)
    fig.suptitle("Monthly malaria case counts and decoded two-state HMM regimes, 2016--2023",
                 fontsize=11, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(FIGS / "routine_hmm_decoded_states.pdf")
    fig.savefig(FIGS / "routine_hmm_decoded_states.png", dpi=150)
    plt.close(fig)


def fig_month_share():
    rows = read_csv(TABLES / "hmm_seasonality_by_month.csv")
    by = defaultdict(dict)
    for r in rows:
        if r["HigherStateShare"] != "":
            by[r["Region"]][int(r["Month"])] = float(r["HigherStateShare"])
    # peak months from seasonal model
    coef = read_csv(TABLES / "seasonal_model_coefficients.csv")
    peak = {}
    for r in coef:
        if r["Coefficient"] == "first_harmonic_peak_month":
            peak[r["Region"]] = int(float(r["Estimate"]))
    colours = {"Ashanti": C_LOW, "Eastern": C_GREEN, "Volta": C_HIGH}
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.2), sharex=True)
    for ax, region in zip(axes, REGIONS):
        shares = [by[region].get(m, 0.0) for m in range(1, 13)]
        bars = ax.bar(range(1, 13), shares, color=colours[region], alpha=0.85, width=0.7, zorder=3)
        if region in peak:
            pm = peak[region]
            ax.axvline(pm, color="#222222", ls="--", lw=1.0, zorder=2)
            ax.text(pm + 0.15, 0.92, f"seasonal peak\n(month {pm})", fontsize=7, va="top")
        ax.set_ylim(0, 1.0)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_ylabel("Higher-state\nshare")
        ax.set_title(region, loc="left", fontweight="bold")
        ax.grid(True, axis="y", color=C_GREY, alpha=0.3, lw=0.5)
    axes[-1].set_xticks(range(1, 13))
    axes[-1].set_xticklabels(MONTHS)
    axes[-1].set_xlabel("Month of year")
    fig.suptitle("Share of months decoded as higher HMM state, by calendar month",
                 fontsize=11, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(FIGS / "hmm_high_state_by_month.pdf")
    fig.savefig(FIGS / "hmm_high_state_by_month.png", dpi=150)
    plt.close(fig)


def fig_model_comparison():
    rows = read_csv(TABLES / "corrected_model_comparison.csv")
    label = {"one_state_gaussian": "1-state\nGauss.",
             "seasonal_trend_covid_gaussian": "Seasonal\nbase.",
             "hmm_2_state": "2-state\nHMM", "hmm_3_state": "3-state\nHMM"}
    order = ["one_state_gaussian", "seasonal_trend_covid_gaussian", "hmm_2_state", "hmm_3_state"]
    by = defaultdict(dict)
    for r in rows:
        by[r["Region"]][r["Model"]] = float(r["BIC"])
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.3), sharey=False)
    for ax, region in zip(axes, REGIONS):
        base = by[region]["seasonal_trend_covid_gaussian"]
        vals = [by[region][m] - base for m in order]
        colours = [C_GREEN if m == "seasonal_trend_covid_gaussian" else C_GREY for m in order]
        ax.bar(range(len(order)), vals, color=colours, width=0.6)
        ax.axhline(0, color="#222222", lw=0.8)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([label[m] for m in order], fontsize=7.2)
        ax.set_xlim(-0.6, len(order) - 0.4)
        ax.set_title(region, fontweight="bold")
        ax.grid(True, axis="y", color=C_GREY, alpha=0.3, lw=0.5)
        if region == REGIONS[0]:
            ax.set_ylabel(r"$\Delta$BIC vs seasonal baseline")
    fig.suptitle(r"Model comparison: $\Delta$BIC relative to the seasonal/trend/COVID baseline (lower is better)",
                 fontsize=10.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIGS / "model_comparison_bic.pdf")
    fig.savefig(FIGS / "model_comparison_bic.png", dpi=150)
    plt.close(fig)


def fig_residual_regime():
    comp = read_csv(TABLES / "seasonality_before_after.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.2))
    x = range(len(REGIONS))
    raw = [float(next(r for r in comp if r["Region"] == reg)["RawHMM_MonthShareSD"]) for reg in REGIONS]
    res = [float(next(r for r in comp if r["Region"] == reg)["ResidualHMM_MonthShareSD"]) for reg in REGIONS]
    w = 0.36
    ax1.bar([i - w / 2 for i in x], raw, width=w, color=C_HIGH, label="raw HMM")
    ax1.bar([i + w / 2 for i in x], res, width=w, color=C_LOW, label="residual HMM")
    ax1.set_xticks(list(x))
    ax1.set_xticklabels(REGIONS)
    ax1.set_ylabel("SD of monthly higher-state share")
    ax1.set_title("Seasonality of decoded states\nbefore vs after deseasonalising", fontsize=9.5)
    ax1.legend(frameon=False, fontsize=8)
    ax1.grid(True, axis="y", color=C_GREY, alpha=0.3, lw=0.5)

    reg = read_csv(TABLES / "residual_regime_test.csv")
    one = {r["Region"]: float(r["BIC"]) for r in reg if r["ResidualModel"] == "one_state_gaussian"}
    two = {r["Region"]: float(r["BIC"]) for r in reg if r["ResidualModel"] == "two_state_hmm"}
    delta = [two[reg_] - one[reg_] for reg_ in REGIONS]
    colours = [C_GREEN if d < 0 else C_GREY for d in delta]
    ax2.bar(list(x), delta, width=0.6, color=colours)
    ax2.axhline(0, color="#222222", lw=0.8)
    ax2.set_xticks(list(x))
    ax2.set_xticklabels(REGIONS)
    ax2.set_ylabel(r"$\Delta$BIC (2-state $-$ 1-state)")
    ax2.set_title("Residual regime test\n($\\Delta$BIC<0: regime survives)", fontsize=9.5)
    ax2.grid(True, axis="y", color=C_GREY, alpha=0.3, lw=0.5)
    fig.tight_layout()
    fig.savefig(FIGS / "residual_regime_test.pdf")
    fig.savefig(FIGS / "residual_regime_test.png", dpi=150)
    plt.close(fig)


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    fig_decoded()
    fig_month_share()
    fig_model_comparison()
    fig_residual_regime()
    print("Wrote figures to", FIGS)


if __name__ == "__main__":
    main()
