# ============================================================
# CLOUD FULL-RUN / b2_02_fibroblast_senescence.py
# Source: bioinfo/scripts/b2_02_fibroblast_senescence.py (paths via config).
# Input:  output_full/b2/DFU_foot_integrated.h5ad
# Output: lineage counts, fibroblast subclusters, D2 tables, annotated h5ad
# Statistics unit: biological sample; no cell-level inference.
# Run: python scripts/b2_02_fibroblast_senescence.py
# ============================================================

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_02_cloud")

LINEAGE_MARKERS = {
    "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"],
    "Keratinocyte": ["KRT14", "KRT5", "KRT10", "KRT1"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5"],
    "Melanocyte": ["MLANA", "PMEL", "DCT"],
    "Myeloid": ["LYZ", "CD68", "S100A8", "S100A9"],
    "T_cell": ["CD3D", "CD3E", "TRAC"],
    "Smooth_muscle_Pericyte": ["RGS5", "ACTA2", "MYH11"],
    "Neuronal": ["UCHL1", "SCG2", "RBFOX3"],
}
SENESCENCE_PANEL = {
    "cell_cycle_arrest": ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "GLB1", "SERPINE1"],
    "SASP": ["IL6", "CXCL8", "CCL2", "CXCL1", "CXCL2", "MMP1", "MMP3", "MMP10",
             "MMP14", "TIMP1", "TIMP2", "IGFBP3", "IL1B", "TNFRSF1B"],
    "YAP_targets": ["CTGF", "CYR61", "ANKRD1", "WWTR1", "YAP1"],
    "piezo": ["PIEZO1"],
}
NEUROPEPTIDE_RECEPTORS = ["RAMP1", "CALCRL", "TACR1", "NTRK1", "NPR3"]


def score(adata, genes, name):
    genes_in = [g for g in genes if g in adata.var_names]
    if not genes_in:
        log.warning("No genes found for %s", name)
        return None
    import scanpy as sc
    sc.tl.score_genes(adata, gene_list=genes_in, score_name=f"s_{name}")
    log.info("%s: %d/%d genes used", name, len(genes_in), len(genes))
    return genes_in


def main() -> None:
    import scanpy as sc
    from scipy.stats import kruskal, mannwhitneyu, wilcoxon

    sc.settings.verbosity = 1
    sc.settings.figdir = config.B2
    adata = sc.read_h5ad(config.B2 / "DFU_foot_integrated.h5ad")
    log.info("Loaded %d cells", adata.n_obs)

    for name, genes in LINEAGE_MARKERS.items():
        genes_in = [g for g in genes if g in adata.var_names]
        if len(genes_in) >= 2:
            sc.tl.score_genes(adata, gene_list=genes_in, score_name=f"l_{name}",
                              use_raw=False)
    lcols = [c for c in adata.obs.columns if c.startswith("l_")]
    if not lcols:
        raise RuntimeError("No lineage scores computed — marker genes missing")
    ldf = adata.obs[lcols]
    adata.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"
    log.info("Lineage counts:\n%s", adata.obs["lineage"].value_counts().to_string())
    adata.obs["lineage"].value_counts().to_csv(
        config.B2 / "b2_lineage_counts.csv", lineterminator="\n")

    fib = adata[adata.obs["lineage"] == "Fibroblast"].copy()
    log.info("Fibroblasts: %d cells across %d samples",
             fib.n_obs, fib.obs["gsm"].nunique())
    sc.pp.neighbors(fib, use_rep="X_pca_harmony",
                    n_neighbors=config.N_NEIGHBORS)
    sc.tl.leiden(fib, resolution=config.LEIDEN_RES_FIBRO,
                 key_added="fib_leiden", flavor="igraph", n_iterations=2)
    sc.tl.umap(fib)
    log.info("Fibroblast subclusters: %d", fib.obs["fib_leiden"].nunique())

    for name, genes in SENESCENCE_PANEL.items():
        score(fib, genes, name)

    sc.tl.rank_genes_groups(fib, groupby="fib_leiden", method="wilcoxon")
    pd.DataFrame(fib.uns["rank_genes_groups"]["names"]).head(20).to_csv(
        config.B2 / "b2_fibroblast_subcluster_top20.csv",
        index=False, lineterminator="\n")

    comp = fib.obs.groupby(["fib_leiden", "condition"]).size().unstack(fill_value=0)
    comp.to_csv(config.B2 / "b2_fibroblast_subcluster_by_condition.csv",
                lineterminator="\n")
    log.info("Subcluster x condition:\n%s", comp.to_string())

    sc.pl.umap(fib, color=["fib_leiden", "condition", "s_cell_cycle_arrest",
                           "s_SASP", "s_piezo"], ncols=3,
               save="_b2_fibro.png", show=False)

    # ---- cell-level summary, sample-level inference ----
    pz = fib[:, "PIEZO1"].X
    piezo_vec = (np.asarray(pz.todense()).ravel() if hasattr(pz, "todense")
                 else np.asarray(pz).ravel())
    fib.obs["piezo1_pos"] = piezo_vec > 0
    cell_level = fib.obs.groupby(["gsm", "condition", "piezo1_pos"])[
        ["s_cell_cycle_arrest", "s_SASP", "s_YAP_targets"]].mean().reset_index()
    cell_level.to_csv(config.B2 / "D2_senescence_by_piezo1_per_sample.csv",
                      index=False, lineterminator="\n")
    piv = cell_level.pivot_table(index=["gsm", "condition"], columns="piezo1_pos",
                                 values=["s_cell_cycle_arrest", "s_SASP"])
    piv.columns = [f"{a}_{'pos' if b else 'neg'}" for a, b in piv.columns]
    piv = piv.dropna()
    piv.to_csv(config.B2 / "D2_paired_senescence_scores.csv", lineterminator="\n")
    if {"s_cell_cycle_arrest_pos", "s_cell_cycle_arrest_neg"}.issubset(piv.columns):
        w = wilcoxon(piv["s_cell_cycle_arrest_pos"], piv["s_cell_cycle_arrest_neg"])
        u = mannwhitneyu(
            piv.loc[piv.index.get_level_values(1) == "DFU_healer", "s_cell_cycle_arrest_pos"],
            piv.loc[piv.index.get_level_values(1) == "DFU_nonhealer", "s_cell_cycle_arrest_pos"])
        log.info("Wilcoxon paired (arrest pos vs neg): %s", w)
        log.info("Healer vs nonhealer (arrest pos): %s", u)

    frac = fib.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index()
    frac.to_csv(config.B2 / "D2_piezo1_fraction_per_sample.csv",
                index=False, lineterminator="\n")
    groups = [g["piezo1_pos"].values for _, g in frac.groupby("condition")]
    log.info("Kruskal across 4 conditions: %s", kruskal(*groups))

    recs = [r for r in NEUROPEPTIDE_RECEPTORS if r in fib.var_names]
    sub = fib[:, recs]
    rec_expr = np.asarray(sub.X.toarray() if hasattr(sub.X, "toarray") else sub.X)
    rec_df = pd.DataFrame(rec_expr, columns=recs, index=fib.obs_names)
    rec_df["condition"] = fib.obs["condition"].values
    rec_df["gsm"] = fib.obs["gsm"].values
    rec_df["fib_leiden"] = fib.obs["fib_leiden"].values
    rec_df.groupby(["condition", "gsm"])[recs].mean().reset_index().to_csv(
        config.B2 / "D3_receptor_expr_per_sample.csv",
        index=False, lineterminator="\n")

    fib.write_h5ad(config.B2 / "DFU_fibroblasts_annotated.h5ad", compression="gzip")
    log.info("DONE b2_02 (cloud full-run)")


if __name__ == "__main__":
    main()
