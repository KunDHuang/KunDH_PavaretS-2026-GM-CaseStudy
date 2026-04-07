"""
Central path configuration for all analysis scripts.

Instructions:
    1. Set DATA_DIR to the folder containing your input TSV files.
    2. Set OUTPUT_DIR to where you want figures saved.
    3. (Optional) Set FONT_DIR if you need a custom font directory.
"""

import os

# ── Base directories (EDIT THESE) ──────────────────────────────────────────
DATA_DIR = "input_data"
OUTPUT_DIR = os.path.join(DATA_DIR, "figures")

# ── Font (set to None to use matplotlib defaults) ─────────────────────────
FONT_DIR = None  # e.g. "/path/to/ARIAL"

# ── Input files ────────────────────────────────────────────────────────────
DISPERSION_TSV = os.path.join(
    DATA_DIR,
    "dispersion_df.tsv"
)
MPA_TSV = os.path.join(
    DATA_DIR,
    "merge_metaphlan_tables_sgb_001relab_5prev.tsv"
)
METADATA_TSV = os.path.join(
    DATA_DIR,
    "Mmetadata.tsv"
)
ALPHA_TSV = os.path.join(
    DATA_DIR,
    "alphaDiver_df.tsv"
)
BC_DISTANCE_TSV = os.path.join(
    DATA_DIR,
    "bc_distance.tsv"
)
CROSS_COHORT_ALPHA_TSV = os.path.join(
    DATA_DIR,
    "combine_crossCohort_alpha_diversity.tsv"
)
GAM_METADATA_TSV = os.path.join(
    DATA_DIR,
    "gam_data.tsv"
)
DIVERSITY_GAM_TSV = os.path.join(
    DATA_DIR,
    "diversity_gam.tsv"
)

# Cross-cohort PCoA files
PCOA_DIR = os.path.join(
    DATA_DIR,
    "pcoa_data"
)
PCOA_FRANCESCA_TSV = os.path.join(PCOA_DIR, "PCoA_Francesca_result_df.tsv")
PCOA_MARCO_TSV = os.path.join(PCOA_DIR, "PCoA_Marco_result_df.tsv")
PCOA_NUTRIIMMUNE_TSV = os.path.join(PCOA_DIR, "PCoA_NutriImmune_result_df.tsv")
PCOA_SHETTY_TSV = os.path.join(PCOA_DIR, "PCoA_Shetty_result_df.tsv")

# Phylogenetic / mutation data
IQTREE_GLOB = os.path.join(
    DATA_DIR,
    "treefile/t__SGB*/core_gene_alignment.aln.treefile",
)
MUTATION_GLOB = os.path.join(
    DATA_DIR,
    "mutation_profiles_persisting_SGBs_typed/SGB*_gene_variants.tsv"
)
CORE_GENE_DIR = os.path.join(
    "/vol/projects/khuang/downstream_analysis/marco_diet/strain_analysis",
    "coregenome_persisting_SGBs/roary_opt"
)
CLUSTERING_TSV = os.path.join(
    DATA_DIR,
    "IQTree_method_28SGB_clustering_summary.tsv"
)
