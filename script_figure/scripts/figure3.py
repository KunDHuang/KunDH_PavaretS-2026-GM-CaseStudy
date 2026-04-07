#!/usr/bin/env python3
"""
Figure 3 — SGB–diet associations and species co-variation.

Panel B : SGB relative-abundance vs food-intake temporal synchronisation.
Panel D : M. smithii co-variation with A. shahii and A. faecicola
          (time-series overlays + scatter plots with Spearman statistics).

Outputs:
    Fig3B_<SGB>_<food>.svg         — individual SGB × food dual-axis plots
    Fig3B_Combined_CuredMeats.svg  — 3-row panel (SGB714 / SGB15318 / SGB1588)
    Fig3D_TimeSeries_Msmithii_vs_<species>.svg
    Fig3D_Scatter_Msmithii_vs_<species>.svg
    Fig3D_Combined_Msmithii_Comparisons.svg  — 2×2 panel
"""

import sys, os
import warnings
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from config.paths import MPA_TSV, GAM_METADATA_TSV, OUTPUT_DIR, FONT_DIR
from scripts.utils import setup_font, savefig, smooth, load_sgb_data, SIGMA

warnings.filterwarnings("ignore", category=FutureWarning)

COLOR_RA      = "#000000"
COLOR_FOOD    = "tab:red"
COLOR_SMITHII = "#556a83"
COLOR_OTHER   = "#e24766"

# SGB → food pairings for Panel B individual plots
SGB_FOOD_PAIRS = {
    "t__SGB714":   ["total_cured_meats", "total_soy"],
    "t__SGB15318": ["total_cured_meats", "total_soy"],
    "t__SGB1588":  ["total_cured_meats", "total_soy", "total_fruits"],
    "t__SGB1814":  ["total_soy"],
    "t__SGB4874":  ["total_dark_chocolate"],
}

# SGBs used in the combined cured-meats panel
COMBINED_SGBS = ["t__SGB714", "t__SGB15318", "t__SGB1588"]

# Full clade names for Panel D
SGB_SELECTED_D = [
    ("k__Bacteria|p__Bacteroidota|c__Bacteroidia|o__Bacteroidales"
     "|f__Rikenellaceae|g__Alistipes|s__Alistipes_shahii|t__SGB2295"),
    ("k__Bacteria|p__Firmicutes|c__Clostridia|o__Eubacteriales"
     "|f__Lachnospiraceae|g__Anaerotignum|s__Anaerotignum_faecicola|t__SGB5190"),
    ("k__Archaea|p__Euryarchaeota|c__Methanobacteria|o__Methanobacteriales"
     "|f__Methanobacteriaceae|g__Methanobrevibacter"
     "|s__Methanobrevibacter_smithii|t__SGB714"),
]


# ═══════════════════════════════════════════════════════════════════════════
# PANEL B — SGB–diet temporal synchronisation
# ═══════════════════════════════════════════════════════════════════════════

def _plot_sgb_vs_food(mapped_df, food_col, title, output_path, figsize=(4, 2.5)):
    """Dual-axis plot: smoothed RA vs smoothed food intake."""
    smoothed_ra   = smooth(mapped_df["RA"].values)
    smoothed_food = smooth(mapped_df[food_col].values)
    food_label = food_col.replace("total_", "").replace("_", " ").title()

    fig, ax1 = plt.subplots(figsize=figsize)
    ax1.plot(mapped_df["Day_num"], mapped_df["RA"], color=COLOR_RA, alpha=0.3, lw=1)
    ax1.plot(mapped_df["Day_num"], smoothed_ra,     color=COLOR_RA, lw=2, ls="--")
    ax1.set_xlabel("Day Number", fontsize=14)
    ax1.set_ylabel("Relative Abundance (%)", fontsize=14)
    ax1.tick_params(labelcolor="black")
    ax1.minorticks_on()
    ax1.grid(True, alpha=0.2)

    ax2 = ax1.twinx()
    ax2.plot(mapped_df["Day_num"], mapped_df[food_col], color=COLOR_FOOD, alpha=0.15, lw=1)
    ax2.plot(mapped_df["Day_num"], smoothed_food,       color=COLOR_FOOD, lw=2, ls="--")
    ax2.set_ylabel(food_label, fontsize=14)
    ax2.tick_params(labelcolor="black")
    ax2.minorticks_on()

    ax1.set_title(title, fontsize=14, pad=10)
    fig.tight_layout()
    savefig(fig, os.path.dirname(output_path), os.path.basename(output_path))


def panel_b(mpa_df, metadata, output_dir):
    # Individual SGB × food plots
    for sgb_id, foods in SGB_FOOD_PAIRS.items():
        mapped = load_sgb_data(mpa_df, metadata, sgb_id)
        sgb_short = sgb_id.replace("t__", "")
        for food in foods:
            food_short = food.replace("total_", "")
            _plot_sgb_vs_food(
                mapped, food,
                title=f"{sgb_id} vs {food_short.replace('_', ' ').title()}",
                output_path=os.path.join(output_dir, f"Fig3B_{sgb_short}_{food_short}.svg"),
            )

    # Combined 3-row panel (cured meats)
    fig, axes = plt.subplots(nrows=3, ncols=1, figsize=(5, 4.7), sharex=True)
    for idx, sgb_id in enumerate(COMBINED_SGBS):
        mapped = load_sgb_data(mpa_df, metadata, sgb_id)
        smoothed_ra   = smooth(mapped["RA"].values)
        smoothed_food = smooth(mapped["total_cured_meats"].values)

        ax1 = axes[idx]
        ax1.plot(mapped["Day_num"], mapped["RA"], color=COLOR_RA, alpha=0.3, lw=1)
        ax1.plot(mapped["Day_num"], smoothed_ra,  color=COLOR_RA, lw=2, ls="--")
        ax1.set_ylabel("RA", fontsize=12)
        ax1.tick_params(labelcolor="black")
        ax1.minorticks_on()
        ax1.grid(True, alpha=0.2)
        ax1.set_title(sgb_id.replace("t__", ""), fontsize=12, pad=8)

        ax2 = ax1.twinx()
        ax2.plot(mapped["Day_num"], mapped["total_cured_meats"], color=COLOR_FOOD, alpha=0.15, lw=1)
        ax2.plot(mapped["Day_num"], smoothed_food, color=COLOR_FOOD, lw=2, ls="--")
        ax2.set_ylabel("Cured Meats", fontsize=12)
        ax2.tick_params(labelcolor="black")
        ax2.minorticks_on()

    axes[-1].set_xlabel("Day Number", fontsize=12)
    fig.tight_layout()
    savefig(fig, output_dir, "Fig3B_Combined_CuredMeats.svg")


# ═══════════════════════════════════════════════════════════════════════════
# PANEL D — M. smithii co-variation (time series + scatter)
# ═══════════════════════════════════════════════════════════════════════════

def _prepare_covariation_data(mpa_path, meta_path):
    """Load selected SGBs, melt, merge, log-transform."""
    mpa  = pd.read_csv(mpa_path, sep="\t")
    meta = pd.read_csv(meta_path, sep="\t")
    mpa  = mpa[mpa["clade_name"].isin(SGB_SELECTED_D)].reset_index(drop=True)

    melted = mpa.melt(id_vars="clade_name", value_name="RA", var_name="SampleID")
    melted = melted.merge(meta[["SampleID", "Day_num"]], on="SampleID")
    melted["Label"] = melted["clade_name"].apply(lambda x: x.split("|")[-2].replace("s__", ""))
    melted["RA"] = np.log2(melted["RA"])
    return melted


def panel_d(output_dir):
    mapped = _prepare_covariation_data(MPA_TSV, GAM_METADATA_TSV)

    m_smithii = mapped[mapped["Label"] == "Methanobrevibacter_smithii"].sort_values("Day_num")
    other_species = [l for l in mapped["Label"].unique() if l != "Methanobrevibacter_smithii"]

    pivot = mapped.pivot_table(
        index=["SampleID", "Day_num"], columns="Label", values="RA",
    ).reset_index()

    # --- Individual time-series overlays -------------------------------
    for species in other_species:
        sp_data = mapped[mapped["Label"] == species].sort_values("Day_num")

        fig, ax = plt.subplots(figsize=(2, 3))
        ax.plot(m_smithii["Day_num"], m_smithii["RA"], color=COLOR_SMITHII, alpha=0.3, lw=1.5)
        ax.plot(m_smithii["Day_num"], smooth(m_smithii["RA"].values),
                color=COLOR_SMITHII, ls="--", lw=2.5, label="M. smithii")
        ax.plot(sp_data["Day_num"], sp_data["RA"], color=COLOR_OTHER, alpha=0.3, lw=1.5)
        ax.plot(sp_data["Day_num"], smooth(sp_data["RA"].values),
                color=COLOR_OTHER, ls="--", lw=2.5, label=species.replace("_", " "))
        ax.set_xlabel("Day Number", fontsize=14)
        ax.set_ylabel("Log2(Relative Abundance)", fontsize=14)
        ax.grid(True, alpha=0.2, lw=0.5)
        ax.minorticks_on()
        ax.tick_params(labelsize=12)
        plt.tight_layout()
        savefig(fig, output_dir, f"Fig3D_TimeSeries_Msmithii_vs_{species}.svg")

    # --- Individual scatter plots --------------------------------------
    for species in other_species:
        pdata = pivot[["Day_num", "Methanobrevibacter_smithii", species]].dropna()
        if pdata.empty:
            continue

        pr, pp     = pearsonr(pdata["Methanobrevibacter_smithii"], pdata[species])
        sr, sp_val = spearmanr(pdata["Methanobrevibacter_smithii"], pdata[species])

        fig, ax = plt.subplots(figsize=(6, 4))
        sc = ax.scatter(
            pdata["Methanobrevibacter_smithii"], pdata[species],
            c=pdata["Day_num"], cmap="viridis", s=60, alpha=0.7,
            edgecolors="black", linewidth=0.5,
        )
        plt.colorbar(sc, ax=ax).set_label("Day Number", fontsize=14)

        z = np.polyfit(pdata["Methanobrevibacter_smithii"], pdata[species], 1)
        x_line = np.linspace(
            pdata["Methanobrevibacter_smithii"].min(),
            pdata["Methanobrevibacter_smithii"].max(), 100,
        )
        ax.plot(x_line, np.poly1d(z)(x_line), "r--", alpha=0.8, lw=2)

        sp_label = species.replace("_", " ")
        ax.set_xlabel("M. smithii — Log2(RA)", fontsize=14)
        ax.set_ylabel(f"{sp_label} — Log2(RA)", fontsize=14)
        ax.text(
            0.05, 0.95, f"Spearman ρ = {sr:.3f} (p = {sp_val:.3e})",
            transform=ax.transAxes, fontsize=10, va="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
        )
        ax.grid(True, alpha=0.2, lw=0.5)
        ax.minorticks_on()
        ax.tick_params(labelsize=12)
        plt.tight_layout()
        savefig(fig, output_dir, f"Fig3D_Scatter_Msmithii_vs_{species}.svg")

        print(f"  M. smithii vs {species}: Pearson r={pr:.3f}, Spearman ρ={sr:.3f}")

    # --- Combined 2×2 panel -------------------------------------------
    comparisons = [
        ("Alistipes_shahii",       "A. shahii (t__SGB2295)"),
        ("Anaerotignum_faecicola", "A. faecicola (t__SGB5190)"),
    ]

    fig = plt.figure(figsize=(7.7, 5.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.5, 1], height_ratios=[1, 1],
                           hspace=0.35, wspace=0.3)

    for idx, (species, sp_label) in enumerate(comparisons):
        sp_data = mapped[mapped["Label"] == species].sort_values("Day_num")

        # Time series (left)
        ax_ts = fig.add_subplot(gs[idx, 0])
        ax_ts.plot(m_smithii["Day_num"], m_smithii["RA"], color=COLOR_SMITHII, alpha=0.3, lw=1.5)
        ax_ts.plot(m_smithii["Day_num"], smooth(m_smithii["RA"].values),
                   color=COLOR_SMITHII, ls="--", lw=2.5, label="M. smithii (t__SGB714)")
        ax_ts.plot(sp_data["Day_num"], sp_data["RA"], color=COLOR_OTHER, alpha=0.3, lw=1.5)
        ax_ts.plot(sp_data["Day_num"], smooth(sp_data["RA"].values),
                   color=COLOR_OTHER, ls="--", lw=2.5, label=sp_label)
        ax_ts.set_xlabel("Day Number", fontsize=12)
        ax_ts.set_ylabel("Log2(RA)", fontsize=12)
        ax_ts.legend(fontsize=9, loc="best", framealpha=0.9)
        ax_ts.grid(True, alpha=0.2, lw=0.5)
        ax_ts.minorticks_on()

        # Scatter (right)
        ax_sc = fig.add_subplot(gs[idx, 1])
        pdata = pivot[["Day_num", "Methanobrevibacter_smithii", species]].dropna()
        if pdata.empty:
            continue
        sr, sp_val = spearmanr(pdata["Methanobrevibacter_smithii"], pdata[species])
        sc = ax_sc.scatter(
            pdata["Methanobrevibacter_smithii"], pdata[species],
            c=pdata["Day_num"], cmap="viridis", s=50, alpha=0.7,
            edgecolors="black", linewidth=0.5,
        )
        z = np.polyfit(pdata["Methanobrevibacter_smithii"], pdata[species], 1)
        x_line = np.linspace(
            pdata["Methanobrevibacter_smithii"].min(),
            pdata["Methanobrevibacter_smithii"].max(), 100,
        )
        ax_sc.plot(x_line, np.poly1d(z)(x_line), "r--", alpha=0.8, lw=2)
        ax_sc.set_xlabel("M. smithii (t__SGB714)\nLog2(RA)", fontsize=12)
        ax_sc.set_ylabel(f"{sp_label}\nLog2(RA)", fontsize=12)
        ax_sc.text(
            0.05, 0.95, f"Spearman ρ = {sr:.2f}\nP: {sp_val:.1e}",
            transform=ax_sc.transAxes, fontsize=10, va="top",
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9),
        )
        ax_sc.grid(True, alpha=0.2, lw=0.5)
        ax_sc.minorticks_on()
        plt.colorbar(sc, ax=ax_sc, shrink=0.8).set_label("Day Number", fontsize=10)

    savefig(fig, output_dir, "Fig3D_Combined_Msmithii_Comparisons.svg")


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    setup_font(FONT_DIR)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    mpa_df   = pd.read_csv(MPA_TSV, sep="\t")
    metadata = pd.read_csv(GAM_METADATA_TSV, sep="\t")

    print("Panel B: SGB–diet synchronisation …")
    panel_b(mpa_df, metadata, OUTPUT_DIR)

    print("Panel D: M. smithii co-variation …")
    panel_d(OUTPUT_DIR)

    print("Figure 3 — done.")


if __name__ == "__main__":
    main()
