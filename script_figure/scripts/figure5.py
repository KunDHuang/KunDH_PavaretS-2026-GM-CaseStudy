#!/usr/bin/env python3
"""
Figure 5 — Phylogenetic diversity and mutation profiles.

Panel A : Total branch length (normalised by genome count) from IQ-TREE files.
Panel B–C : Percentage of core genes carrying variable sites; syn / non-syn.
Panel D : Number of strain types (clusters at 99.99% ANI).

All panels are merged into a single summary table and saved as TSV.

NOTE: Requires the ``ete3`` package for tree parsing.

Outputs:
    Fig5_PhyloDiv_Summary.tsv
"""

import sys, os
import glob
import pandas as pd
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from config.paths import (
    IQTREE_GLOB, MUTATION_GLOB, CORE_GENE_DIR, CLUSTERING_TSV, OUTPUT_DIR,
)


# ═══════════════════════════════════════════════════════════════════════════
# PANEL A — Total branch length
# ═══════════════════════════════════════════════════════════════════════════

def panel_a(tree_glob):
    """Parse IQ-TREE files → total & normalised branch lengths per SGB."""
    from ete3 import Tree

    records = []
    for path in glob.glob(tree_glob):
        tree = Tree(path)
        sgb = path.split("/")[-2].split("_")[2]
        total_bl  = sum(node.dist for node in tree.traverse())
        n_genomes = len(tree.get_leaves())
        records.append({
            "SGB": sgb,
            "Total_Branch_Length": total_bl,
            "Num_Genomes": n_genomes,
            "Normalized_Branch_Length": total_bl / n_genomes,
        })
    return pd.DataFrame(records)


# ═══════════════════════════════════════════════════════════════════════════
# PANEL B–C — Core-gene SNV rate and syn / non-syn proportions
# ═══════════════════════════════════════════════════════════════════════════

def panel_bc(mutation_glob, core_gene_dir):
    """Per-SGB: % core genes with SNVs and syn / non-syn proportions."""
    records = []
    for fpath in glob.glob(mutation_glob):
        sgb = os.path.basename(fpath).replace("_gene_variants.tsv", "")
        aln_pattern = os.path.join(core_gene_dir, f"t__{sgb}_core_gene_alns", "*.fa.aln")
        total_core = len(glob.glob(aln_pattern))

        df = pd.read_csv(fpath, sep="\t")[["gene_name", "mutation_type"]]
        pct_snv = len(df["gene_name"].unique()) * 100.0 / total_core if total_core else np.nan

        counts = df["mutation_type"].value_counts(normalize=True)
        records.append({
            "SGB": sgb,
            "syn_rate":    counts.get("synonymous", 0.0),
            "nonsyn_rate": counts.get("nonsynonymous", 0.0),
            "percent_SNV": pct_snv,
        })
    return pd.DataFrame(records)


# ═══════════════════════════════════════════════════════════════════════════
# PANEL D — Strain clusters
# ═══════════════════════════════════════════════════════════════════════════

def panel_d(clustering_tsv):
    """Load clustering summary at 99.99% threshold."""
    df = pd.read_csv(clustering_tsv, sep="\t")
    df["SGB"] = df["sgb_name"].apply(lambda x: x.replace("t__", "").replace("_coregenome", ""))
    return df.loc[df["threshold"] == "99.99%", ["SGB", "n_clusters"]].reset_index(drop=True)


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("Panel A: branch lengths …")
    bl_df = panel_a(IQTREE_GLOB)

    print("Panel B–C: mutation profiles …")
    mut_df = panel_bc(MUTATION_GLOB, CORE_GENE_DIR)

    print("Panel D: strain clusters …")
    clust_df = panel_d(CLUSTERING_TSV)

    # Merge all panels
    final = bl_df.merge(clust_df, on="SGB").merge(mut_df, on="SGB")

    out_path = os.path.join(OUTPUT_DIR, "Fig5_PhyloDiv_Summary.tsv")
    final.to_csv(out_path, sep="\t", index=False)
    print(f"Summary table → {out_path}")
    print(final.to_string(index=False))

    print("Figure 5 — done.")


if __name__ == "__main__":
    main()
