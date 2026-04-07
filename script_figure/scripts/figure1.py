#!/usr/bin/env python3
"""
Figure 1 — Top-50 SGB dispersion and coefficient of variation.

Panel C:
    Horizontal boxplots of relative abundance for the 50 most abundant SGBs,
    split by Known / Unknown taxonomy, with a secondary axis for scaled CV.

Outputs:
    Fig1C_Dispersion_Known.svg
    Fig1C_Dispersion_Unknown.svg
    Fig1C_Dispersion_Legend.svg
"""

import sys, os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from config.paths import DISPERSION_TSV, MPA_TSV, OUTPUT_DIR, FONT_DIR
from scripts.utils import setup_font, savefig, extract_sgb_id, CV_COLORS


# ═══════════════════════════════════════════════════════════════════════════
# PANEL C — Dispersion boxplot + CV overlay
# ═══════════════════════════════════════════════════════════════════════════

def panel_c(dispersion_df, mpa_df, output_dir):
    """Generate dispersion plots for Known and Unknown taxa."""

    # --- Top-50 SGBs by mean RA ----------------------------------------
    top50 = (
        dispersion_df.sort_values("Mean", ascending=False)
        .head(50)["clade_name"]
        .tolist()
    )

    # --- Prepare dispersion labels -------------------------------------
    top_disp = dispersion_df[dispersion_df["clade_name"].isin(top50)].copy()
    top_disp["Species"] = top_disp["clade_name"].apply(lambda x: x.split("|")[-2])
    top_disp["SGB"]     = top_disp["clade_name"].apply(lambda x: x.split("|")[-1])
    top_disp["Label"]   = top_disp["Species"] + " (" + top_disp["SGB"] + ")"

    # --- Melt MPA table ------------------------------------------------
    mpa_filt = mpa_df[mpa_df["clade_name"].isin(top50)].copy()
    melted = mpa_filt.melt(id_vars="clade_name", value_name="RA", var_name="SampleID")
    melted["Species"] = melted["clade_name"].apply(lambda x: x.split("|")[-2])
    melted["SGB"]     = melted["clade_name"].apply(lambda x: x.split("|")[-1])
    melted["Phylum"]  = melted["clade_name"].apply(lambda x: x.split("|")[1])
    melted["Label"]   = melted["Species"] + " (" + melted["SGB"] + ")"
    melted["TaxClass"] = np.where(
        melted["Species"].str.contains("GB|unclassified", regex=True),
        "Unknown", "Known",
    )

    # --- Merge with CV stats -------------------------------------------
    merge_cols = ["clade_name", "CV_Class", "MixMax_CV", "Mean", "CV"]
    merged = melted.merge(top_disp[merge_cols], on="clade_name", how="left")
    merged["Label"] = merged["Label"].str.replace("s__", "", regex=False)
    merged["Label"] = merged["Label"].str.replace("t__", "", regex=False)

    # --- Compute plot order (median RA, grouped by phylum) -------------
    median_ra = (
        merged.groupby(["Phylum", "Label"])
        .agg({"RA": "median"})
        .reset_index()
    )
    order_df = median_ra.sort_values(["Phylum", "RA", "Label"], ascending=False)
    if len(order_df) >= 2:
        order_df = pd.concat([
            order_df.iloc[2:],
            order_df.iloc[:2].sort_values(["Phylum", "RA", "Label"], ascending=True),
        ])
    plot_order = order_df["Label"].tolist()

    # --- One plot per taxonomic class ----------------------------------
    for tax_class in ["Known", "Unknown"]:
        subset = merged[merged["TaxClass"] == tax_class].copy()

        if tax_class == "Unknown":
            subset["Label"] = subset["Label"].apply(extract_sgb_id)

        available = subset["Label"].unique()
        if tax_class == "Known":
            sub_order = [l for l in plot_order if l in available]
        else:
            sub_order = list(dict.fromkeys(
                extract_sgb_id(l) for l in plot_order
                if extract_sgb_id(l) in available
            ))
        if not sub_order:
            continue

        figsize = (2.5, 5) if tax_class == "Known" else (4, 10)
        fig, ax1 = plt.subplots(figsize=figsize)

        # Boxplot (primary axis — bottom x)
        sns.boxplot(
            data=subset, y="Label", x="RA", ax=ax1,
            order=sub_order, color="#a4abbd", linewidth=1.5, orient="h",
        )
        ax1.set_ylabel("")
        ax1.set_xlabel("Relative Abundance (%)", fontsize=14, fontweight="bold")
        ax1.tick_params(axis="y", labelsize=14)
        ax1.tick_params(axis="x", labelsize=14)
        ax1.grid(True, linestyle="--", alpha=0.45, axis="x")
        ax1.minorticks_on()
        ax1.grid(which="minor", axis="x", linestyle="--", alpha=0.15)

        # CV pointplot (secondary axis — top x)
        ax2 = ax1.twiny()
        cv_data = (
            subset.groupby("Label")
            .agg({"MixMax_CV": "first", "CV_Class": "first"})
            .reset_index()
        )
        cv_data = cv_data[cv_data["Label"].isin(sub_order)]
        sns.pointplot(
            data=cv_data, y="Label", x="MixMax_CV", hue="CV_Class",
            palette=CV_COLORS, ax=ax2, dodge=False, markers="D",
            linestyles="", join=False, markersize=10, order=sub_order,
            alpha=0.65, legend=False, orient="h",
        )
        ax2.set_xlabel("Scaled CV", fontsize=14, fontweight="bold")
        ax2.set_ylabel("")
        ax2.tick_params(axis="x", labelsize=12)
        ax2.tick_params(axis="y", labelsize=0)
        ax2.grid(False)

        plt.tight_layout()
        savefig(fig, output_dir, f"Fig1C_Dispersion_{tax_class}.svg")

    # --- Standalone legend ---------------------------------------------
    fig, ax = plt.subplots(figsize=(4, 2))
    for label, color in CV_COLORS.items():
        ax.plot([], [], marker="D", color=color, ls="", markersize=10, label=label)
    ax.legend(title="CV Class", fontsize=12, title_fontsize=14, loc="center")
    ax.axis("off")
    plt.tight_layout()
    savefig(fig, output_dir, "Fig1C_Dispersion_Legend.svg")


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    setup_font(FONT_DIR)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    dispersion_df = pd.read_csv(DISPERSION_TSV, sep="\t")
    mpa_df        = pd.read_csv(MPA_TSV, sep="\t")

    panel_c(dispersion_df, mpa_df, OUTPUT_DIR)

    print("Figure 1 — done.")


if __name__ == "__main__":
    main()
