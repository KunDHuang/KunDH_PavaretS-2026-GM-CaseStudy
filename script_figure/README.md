# Longitudinal Gut Microbiome Analysis — Manuscript Code

Code repository accompanying the manuscript on longitudinal gut microbiome
dynamics, diet–microbiome interactions, and strain-level diversity.

## Repository Structure

```
├── config/
│   └── paths.py            # All file paths — edit once before running
├── scripts/
│   ├── utils.py            # Shared style constants, fonts, and helper functions
│   ├── figure1.py          # Figure 1: Top-50 SGB dispersion & CV
│   ├── figure2.py          # Figure 2: Alpha diversity, beta stability,
│   │                       #           day-of-week patterns, diet–diversity
│   ├── figure3.py          # Figure 3: SGB–diet synchronisation,
│   │                       #           M. smithii co-variation & correlation
│   └── figure5.py          # Figure 5: Phylogenetic diversity & mutation profiles
├── requirements.txt
├── .gitignore
├── LICENSE
└── README.md
```

## Quick Start

```bash
# 1. Clone
git clone <repo-url>
cd marco_manuscript

# 2. Install dependencies
pip install -r requirements.txt

# 3. Configure paths
#    Open config/paths.py and set DATA_DIR and OUTPUT_DIR.

# 4. Run a single figure
python scripts/figure1.py
python scripts/figure2.py
python scripts/figure3.py
python scripts/figure5.py

# 5. Run all figures at once
for f in scripts/figure*.py; do python "$f"; done
```

## Script Overview

| Script | Panels | Description |
|--------|--------|-------------|
| `figure1.py` | 1C | Top-50 SGB dispersion boxplots with scaled CV overlay |
| `figure2.py` | 2A–B, 2C, 2D–E, 2G–H | Longitudinal alpha diversity + cross-cohort; BC-distance stability; day-of-week patterns; diversity–diet synchronisation |
| `figure3.py` | 3B, 3D | SGB–diet temporal synchronisation (individual + combined panels); M. smithii co-variation with time series + scatter |
| `figure5.py` | 5A–D | Phylogenetic branch lengths, core-gene SNV rates, syn/non-syn, strain clusters |
| `utils.py` | — | Shared constants (colours, fonts, axis styles), `smooth()`, `load_sgb_data()`, `savefig()` |

## Data Requirements

Input data files (not included) should be accessible at paths configured in
`config/paths.py`:

| File | Description |
|------|-------------|
| `Marco_Dispersion_df_06052025.tsv` | SGB dispersion statistics |
| `Marco_processed_mpa_df_RA0.01_Prev5_410SGB_06052025.tsv` | MetaPhlAn abundance table |
| `Marco_CompleteMetadata.tsv` | Sample metadata |
| `Marco_AlphaDiverTable_df_06052025.tsv` | Alpha diversity metrics |
| `Marco_BC_Distance_06052025.tsv` | Bray–Curtis distance matrix |
| `Combine_CrossCohort_AlphaDiversity_01062025.tsv` | Cross-cohort alpha diversity |
| `CompleteDataFor_GAM.tsv` | Combined metadata + diet for GAM |
| `CompleteData_Diversity_GAM.tsv` | Diversity + diet merged for Figure 2G–H |
| `PCoA_*_result_df.tsv` | Per-cohort PCoA results (4 files) |
| `IQTree_method_28SGB_clustering_summary.tsv` | Strain clustering summary |
| `SGB*_gene_variants.tsv` | Core gene mutation profiles |

## Dependencies

- Python ≥ 3.9
- pandas, numpy, matplotlib, seaborn, scikit-learn
- scipy, statsmodels
- ete3 (Figure 5 only)

## License

MIT — see [LICENSE](LICENSE).
