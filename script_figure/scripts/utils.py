"""
Shared utilities for all figure scripts.

Provides common plot styling, font setup, and reusable data-loading helpers
so that individual figure scripts stay short and focused.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.ndimage import gaussian_filter1d


# ═══════════════════════════════════════════════════════════════════════════
# 1. STYLE CONSTANTS
# ═══════════════════════════════════════════════════════════════════════════

AXIS_KW      = dict(fontsize=14, fontweight="bold")
BOX_KW       = dict(color="#a4abbd", linewidth=1.5)
POINT_KW     = dict(markers="D", linestyles="", join=False, scale=1.5, alpha=0.85)
GRID_KW      = dict(linestyle="--", alpha=0.45)
MINOR_GRID_KW = dict(linestyle="--", alpha=0.15)

COHORTS = ["Huang_2024", "Francesca_2019", "Shetty_2022", "Marco"]
COHORT_COLORS = {
    "Huang_2024":     "#DA6C6C",
    "Francesca_2019": "#a4abbd",
    "Shetty_2022":    "#abd4a4",
    "Marco":          "#bda4ab",
}

CV_COLORS = {
    "Low":       "#F6DED8",
    "Medium":    "#F2B28C",
    "High":      "#D2665A",
    "Very High": "#B82132",
}

SIGMA = 2  # Gaussian smoothing sigma used throughout


# ═══════════════════════════════════════════════════════════════════════════
# 2. FONT SETUP
# ═══════════════════════════════════════════════════════════════════════════

def setup_font(font_dir=None):
    """Register a custom font directory (e.g. Arial) and set as default."""
    if font_dir and os.path.isdir(font_dir):
        for f in font_manager.findSystemFonts(fontpaths=[font_dir]):
            font_manager.fontManager.addfont(f)
        plt.rcParams["font.family"] = "Arial"


# ═══════════════════════════════════════════════════════════════════════════
# 3. REUSABLE DATA-LOADING HELPERS
# ═══════════════════════════════════════════════════════════════════════════

def load_sgb_data(mpa_df, metadata, sgb_id):
    """
    Extract one SGB from the wide MPA table, merge with metadata,
    and return a day-sorted DataFrame with columns [SampleID, SGB, RA, ...].
    """
    wide = mpa_df.set_index("clade_name").T.reset_index()
    melted = wide.melt(id_vars="index", var_name="SGB", value_name="RA")
    melted["SGB"] = melted["SGB"].apply(lambda x: x.split("|")[-1])
    melted = melted[melted["SGB"] == sgb_id].copy()
    melted.columns = ["SampleID", "SGB", "RA"]
    merged = melted.merge(metadata, on="SampleID")
    return merged.sort_values("Day_num").reset_index(drop=True)


def bc_mean(df):
    """Melt a PCoA result table → per-sample mean BC distance."""
    m = pd.melt(df, id_vars=["SampleID", "Cohort"], value_name="BC", var_name="PC")
    return m.groupby(["SampleID", "Cohort"]).agg(BC_mean=("BC", "mean")).reset_index()


def smooth(arr, sigma=SIGMA):
    """Convenience wrapper around gaussian_filter1d."""
    return gaussian_filter1d(np.asarray(arr, dtype=float), sigma=sigma)


# ═══════════════════════════════════════════════════════════════════════════
# 4. REUSABLE PLOT HELPERS
# ═══════════════════════════════════════════════════════════════════════════

def extract_sgb_id(label):
    """Extract SGB identifier from a label like 'Species (SGBxxxx)'."""
    if isinstance(label, str) and "(" in label and ")" in label:
        start, end = label.rfind("("), label.rfind(")")
        part = label[start + 1 : end]
        if part.startswith("SGB"):
            return part
    if isinstance(label, str):
        for part in label.split("_"):
            if part.startswith("SGB"):
                return part
    return label


def savefig(fig, output_dir, filename, dpi=300):
    """Save a figure and close it."""
    os.makedirs(output_dir, exist_ok=True)
    fig.savefig(os.path.join(output_dir, filename), dpi=dpi, bbox_inches="tight")
    plt.close(fig)
