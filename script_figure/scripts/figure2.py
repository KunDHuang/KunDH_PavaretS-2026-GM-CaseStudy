#!/usr/bin/env python3
"""
Figure 2 — Longitudinal diversity, stability, day-of-week, and diet.

Panel A–B : Alpha diversity time series (Richness, Shannon) + cross-cohort.
Panel C   : BC-distance stability (baseline) + cross-cohort.
Panel D–E : Day-of-week diversity patterns + weekday vs weekend.
Panel G–H : Diversity–diet temporal synchronisation.

Outputs:
    Fig2_Richness_Longitudinal_CrossCohort.svg
    Fig2_Shannon_Longitudinal_CrossCohort.svg
    Fig2C_BCStability_CrossCohort.svg
    Fig2_Richness_DayWeek.svg
    Fig2_Shannon_DayWeek.svg
    Fig2GH_Richness_vs_total_cured_meats.svg   (and other metric × food combos)
"""

import sys, os
import warnings
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import seaborn as sns
import statsmodels.api as sm
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multicomp import pairwise_tukeyhsd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from config.paths import (
    METADATA_TSV, ALPHA_TSV, CROSS_COHORT_ALPHA_TSV, BC_DISTANCE_TSV,
    PCOA_FRANCESCA_TSV, PCOA_MARCO_TSV, PCOA_NUTRIIMMUNE_TSV,
    PCOA_SHETTY_TSV, DIVERSITY_GAM_TSV, OUTPUT_DIR, FONT_DIR,
)
from scripts.utils import (
    setup_font, savefig, smooth, bc_mean,
    COHORTS, COHORT_COLORS, AXIS_KW, BOX_KW, POINT_KW, SIGMA,
)

warnings.filterwarnings("ignore", category=FutureWarning)

BASELINE_COL = "Ext_106_01_Italian_MV_1a_S165"
DAY_ORDER = [
    "Monday", "Tuesday", "Wednesday", "Thursday",
    "Friday", "Saturday", "Sunday",
]
METRICS = ["Richness", "Shannon"]


# ═══════════════════════════════════════════════════════════════════════════
# PANEL A–B  Alpha diversity time series + cross-cohort boxplot
# ═══════════════════════════════════════════════════════════════════════════

def panel_ab(alpha_df, cross_plot, output_dir):
    for metric in METRICS:
        ts = alpha_df[["DATE", "Day_num", metric]].copy()
        ts["DATE"] = pd.to_datetime(ts["DATE"], format="%Y-%m-%d")

        fig, (ax1, ax2) = plt.subplots(
            figsize=(8, 5), ncols=2, gridspec_kw={"width_ratios": [2, 1]},
        )

        # Left — time series + LOESS + mean ± 1 SD
        sns.lineplot(data=ts, x="Day_num", y=metric, ax=ax1, color="#a4abbd", linewidth=1.5)
        lowess = sm.nonparametric.lowess(ts[metric], ts["Day_num"], frac=0.3, return_sorted=True)
        ax1.plot(lowess[:, 0], lowess[:, 1], color="#3f5372", ls="--", lw=1.8, label="Trend (LOESS)")
        ax1.legend(loc="upper left", fontsize=10, frameon=True)

        mean_val, std_val = ts[metric].mean(), ts[metric].std()
        ax1.axhline(mean_val,           color="black", ls="-", lw=1.0)
        ax1.axhline(mean_val + std_val, color="black", ls=":", lw=1.0)
        ax1.axhline(mean_val - std_val, color="black", ls=":", lw=1.0)

        ax1.set_xlabel("Number of Day", **AXIS_KW)
        ax1.set_ylabel(metric.capitalize(), **AXIS_KW)
        ax1.tick_params(axis="x", rotation=90, labelsize=10)
        ax1.tick_params(axis="y", labelsize=12)
        ax1.minorticks_on()
        ax1.set_xlim(1, 96)
        ax1.xaxis.set_major_locator(mticker.MultipleLocator(12))

        _, max_x = ax1.get_xlim()
        lx = max_x - 0.5
        for val, txt in [(mean_val, "  Mean"),
                         (mean_val + std_val, "  +1 SD"),
                         (mean_val - std_val, "  -1 SD")]:
            ax1.text(lx, val, txt, va="center", ha="left", fontsize=10)

        # Right — cross-cohort boxplot
        sns.boxplot(data=cross_plot, x="Cohort", y=metric, ax=ax2,
                    palette=COHORT_COLORS, **BOX_KW)
        ax2.yaxis.set_minor_locator(mticker.AutoMinorLocator())
        ax2.minorticks_on()
        ax2.grid(True, which="major", axis="y", ls="--", lw=0.7, alpha=0.7)
        ax2.tick_params(axis="x", labelbottom=False)
        ax2.set_xlabel("", **AXIS_KW)
        ax2.set_ylabel("", **AXIS_KW)
        ax2.tick_params(axis="both", labelsize=12)

        handles = [mpatches.Patch(facecolor=COHORT_COLORS[c], label=c) for c in COHORTS]
        ax2.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
                   frameon=False, fontsize=10)

        plt.tight_layout()
        savefig(fig, output_dir, f"Fig2_{metric}_Longitudinal_CrossCohort.svg")


# ═══════════════════════════════════════════════════════════════════════════
# PANEL C  BC-distance stability + cross-cohort
# ═══════════════════════════════════════════════════════════════════════════

def panel_c(metadata, bc_dist, merged_mean, output_dir):
    instab = bc_dist[["SampleID", BASELINE_COL]].merge(metadata, on="SampleID", how="left")
    ts = instab[["DATE", "Day_num", BASELINE_COL]].copy()
    ts["DATE"] = pd.to_datetime(ts["DATE"], format="%Y-%m-%d")
    ts = ts.iloc[1:].reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(figsize=(8, 5), ncols=2,
                                    gridspec_kw={"width_ratios": [2, 1]})

    # Left — time series
    sns.lineplot(data=ts, x="Day_num", y=BASELINE_COL, ax=ax1, color="#a4abbd", linewidth=1.5)
    lowess = sm.nonparametric.lowess(ts[BASELINE_COL], ts["Day_num"], frac=0.3, return_sorted=True)
    ax1.plot(lowess[:, 0], lowess[:, 1], color="#3f5372", ls="--", lw=1.8, label="Trend (LOESS)")
    ax1.legend(loc="upper left", fontsize=10, frameon=True)

    mean_val, std_val = ts[BASELINE_COL].mean(), ts[BASELINE_COL].std()
    ax1.axhline(mean_val,           color="black", ls="-", lw=1.0)
    ax1.axhline(mean_val + std_val, color="black", ls=":", lw=1.0)
    ax1.axhline(mean_val - std_val, color="black", ls=":", lw=1.0)

    ax1.set_xlabel("Number of Day", **AXIS_KW)
    ax1.set_ylabel("BC distance - Baseline", **AXIS_KW)
    ax1.tick_params(axis="x", rotation=90, labelsize=10)
    ax1.tick_params(axis="y", labelsize=12)
    ax1.minorticks_on()
    ax1.set_xlim(1, 96)

    _, max_x = ax1.get_xlim()
    lx = max_x - 0.5
    for val, txt in [(mean_val, "  Mean"),
                     (mean_val + std_val, "  +1 SD"),
                     (mean_val - std_val, "  -1 SD")]:
        ax1.text(lx, val, txt, va="center", ha="left", fontsize=10)

    # Right — cross-cohort boxplot
    sns.boxplot(data=merged_mean, x="Cohort", y="BC_mean", ax=ax2,
                palette=COHORT_COLORS, **BOX_KW)
    ax2.yaxis.set_minor_locator(mticker.AutoMinorLocator())
    ax2.minorticks_on()
    ax2.grid(True, which="major", axis="y", ls="--", lw=0.7, alpha=0.7)
    ax2.tick_params(axis="x", labelbottom=False)
    ax2.set_xlabel("", **AXIS_KW)
    ax2.set_ylabel("BC distance (Avg)", **AXIS_KW)
    ax2.tick_params(axis="both", labelsize=12)

    handles = [mpatches.Patch(facecolor=COHORT_COLORS[c], label=c) for c in COHORTS]
    ax2.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
               frameon=False, fontsize=10)

    plt.tight_layout()
    savefig(fig, output_dir, "Fig2C_BCStability_CrossCohort.svg")

    # Statistical tests
    kw_stat, kw_p = kruskal(
        *[g["BC_mean"].values for _, g in merged_mean.groupby("Cohort")]
    )
    print(f"  Panel C — Kruskal–Wallis H = {kw_stat:.4f}, p = {kw_p:.2e}")
    print(pairwise_tukeyhsd(merged_mean["BC_mean"], merged_mean["Cohort"]))


# ═══════════════════════════════════════════════════════════════════════════
# PANEL D–E  Day-of-week diversity + weekday vs weekend
# ═══════════════════════════════════════════════════════════════════════════

def _calculate_cv(df, metric):
    mean_s = df.groupby("Day")[metric].mean()
    std_s  = df.groupby("Day")[metric].std()
    cv = (std_s / mean_s) * 100
    cv.name = f"{metric}_CV"
    return cv.to_frame()


def panel_de(alpha_df, output_dir):
    week = alpha_df.copy()
    week["DATE"] = pd.to_datetime(week["DATE"], format="%Y-%m-%d")
    week["Day"]  = week["DATE"].dt.day_name()
    week["Weekend-Weekday"] = week["Day"].apply(
        lambda x: "Weekend" if x in ("Saturday", "Sunday") else "Weekday"
    )

    # CV per day
    cv_df = pd.DataFrame()
    for m in METRICS:
        cv_df = pd.concat([cv_df, _calculate_cv(week, m)], axis=1)
    cv_df = cv_df.reindex(DAY_ORDER)

    for metric in METRICS:
        cv_col = f"{metric}_CV"
        plot_dv = week[["Day", metric]].copy()
        plot_cv = cv_df.reset_index()[["Day", cv_col]].copy()

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4.5), sharey=True)

        # Left — per-day boxplot + CV
        sns.boxplot(data=plot_dv, x="Day", y=metric, ax=ax1, order=DAY_ORDER, **BOX_KW)
        ax1.set_xlabel("", **AXIS_KW)
        ax1.set_ylabel(metric, **AXIS_KW)
        ax1.tick_params(axis="x", rotation=90, labelsize=14)
        ax1.tick_params(axis="y", labelsize=14)
        ax1.grid(True, ls="--", alpha=0.45)
        ax1.minorticks_on()

        ax1_cv = ax1.twinx()
        sns.pointplot(data=plot_cv, x="Day", y=cv_col, hue=cv_col,
                      ax=ax1_cv, order=DAY_ORDER, **POINT_KW)
        ax1_cv.set_ylabel("Coefficient of Variation (%)", **AXIS_KW)
        ax1_cv.minorticks_on()
        ax1_cv.tick_params(axis="y", labelsize=12)
        if ax1_cv.legend_:
            ax1_cv.legend_.remove()
        ax1_cv.grid(False)

        # Right — weekday vs weekend
        sns.boxplot(data=week, x="Weekend-Weekday", y=metric, ax=ax2, **BOX_KW)
        ax2.set_xlabel("", **AXIS_KW)
        ax2.set_ylabel(metric, **AXIS_KW)
        ax2.tick_params(axis="x", rotation=90, labelsize=14)
        ax2.tick_params(axis="y", labelsize=14)
        ax2.grid(True, ls="--", alpha=0.45)
        ax2.minorticks_on()

        plt.tight_layout()
        savefig(fig, output_dir, f"Fig2_{metric}_DayWeek.svg")

    # Statistical tests
    for metric in METRICS:
        groups = [g[metric].values for _, g in week.groupby("Weekend-Weekday")]
        stat, p = mannwhitneyu(*groups, alternative="two-sided")
        print(f"  Panel D–E — Mann–Whitney U ({metric}): U={stat:.4f}, p={p:.4f}")

        groups_all = [g[metric].values for _, g in week.groupby("Day")]
        kw_stat, kw_p = kruskal(*groups_all)
        print(f"  Panel D–E — Kruskal–Wallis ({metric}): H={kw_stat:.4f}, p={kw_p:.4f}")
        if kw_p < 0.05:
            print(pairwise_tukeyhsd(week[metric], week["Day"], alpha=0.05))


# ═══════════════════════════════════════════════════════════════════════════
# PANEL G–H  Diversity–diet synchronisation
# ═══════════════════════════════════════════════════════════════════════════

FOOD_CATEGORIES_GH = ["total_cured_meats", "total_oil"]
COLOR_DIVERSITY = "#000000"
COLOR_FOOD      = "tab:red"


def panel_gh(output_dir):
    df = pd.read_csv(DIVERSITY_GAM_TSV, sep="\t")

    for metric in METRICS:
        smoothed_div = smooth(df[metric])
        for food in FOOD_CATEGORIES_GH:
            smoothed_food = smooth(df[food])
            food_label = food.replace("total_", "").replace("_", " ").title()

            fig, ax1 = plt.subplots(figsize=(3.7, 2.3))
            ax1.plot(df["Day_num"], df[metric], color=COLOR_DIVERSITY, alpha=0.3, lw=1)
            ax1.plot(df["Day_num"], smoothed_div, color=COLOR_DIVERSITY, lw=2, ls="--")
            ax1.set_xlabel("Day Number", fontsize=14)
            ax1.set_ylabel(metric, fontsize=14)
            ax1.tick_params(labelcolor="black")
            ax1.minorticks_on()
            ax1.grid(True, alpha=0.2)

            ax2 = ax1.twinx()
            ax2.plot(df["Day_num"], df[food], color=COLOR_FOOD, alpha=0.15)
            ax2.plot(df["Day_num"], smoothed_food, color=COLOR_FOOD, lw=2, ls="--")
            ax2.set_ylabel(food_label, fontsize=14)
            ax2.tick_params(labelcolor="black")
            ax2.minorticks_on()

            fig.tight_layout()
            savefig(fig, output_dir, f"Fig2GH_{metric}_vs_{food}.svg")


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    setup_font(FONT_DIR)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # --- Shared data loads ---------------------------------------------
    metadata  = pd.read_csv(METADATA_TSV, sep="\t")
    alpha_df  = pd.read_csv(ALPHA_TSV, sep="\t").merge(metadata, on="SampleID", how="left")
    cross_df  = pd.read_csv(CROSS_COHORT_ALPHA_TSV, sep="\t")
    bc_dist   = pd.read_csv(BC_DISTANCE_TSV, sep="\t")

    cross_plot = cross_df[cross_df["Cohort"] != "Guthrie_2022"].copy()
    cross_plot["Cohort"] = pd.Categorical(cross_plot["Cohort"], categories=COHORTS, ordered=True)

    # Cross-cohort mean BC distance
    pcoa_files = [
        (PCOA_FRANCESCA_TSV,   "Francesca_2019"),
        (PCOA_MARCO_TSV,       "Marco"),
        (PCOA_NUTRIIMMUNE_TSV, "Huang_2024"),
        (PCOA_SHETTY_TSV,      "Shetty_2022"),
    ]
    mean_dfs = []
    for path, cohort in pcoa_files:
        df = pd.read_csv(path, sep="\t")
        df["Cohort"] = cohort
        mean_dfs.append(bc_mean(df))
    merged_mean = pd.concat(mean_dfs, ignore_index=True)

    # --- Generate panels -----------------------------------------------
    print("Panel A–B: alpha diversity …")
    panel_ab(alpha_df, cross_plot, OUTPUT_DIR)

    print("Panel C: BC stability …")
    panel_c(metadata, bc_dist, merged_mean, OUTPUT_DIR)

    print("Panel D–E: day-of-week …")
    panel_de(alpha_df, OUTPUT_DIR)

    print("Panel G–H: diversity–diet …")
    panel_gh(OUTPUT_DIR)

    print("Figure 2 — done.")


if __name__ == "__main__":
    main()
