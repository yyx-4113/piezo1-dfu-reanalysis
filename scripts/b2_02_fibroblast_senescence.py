# ============================================================
# b2_02_fibroblast_senescence.py — B2 核心：成纤维细胞衰老亚群定量
# 前置：b2_01_load_qc.py -> DFU_foot_integrated.h5ad
# 任务：
#   T1. 主要细胞谱系注释（canonical markers）
#   T2. 成纤维细胞亚聚类 + 衰老/SASP/YAP 靶基因打分
#   T3. D2 判定：Piezo1+ 与衰老共定位（细胞水平）+ healing vs
#       non-healing 对比（统计单位 = 样本，Mann-Whitney）
# 衰老面板：curated（CDKN 家族 + core SASP + YAP 靶基因），
#           SenMayo 全集待 MSigDB 核验后替换（标注 provenance）
# 运行：python b2_02_fibroblast_senescence.py
# ============================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "b2"
OUT.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_02")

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
    sc.tl.score_genes(adata, gene_list=genes_in, score_name=f"s_{name}")
    log.info("%s: %d/%d genes used", name, len(genes_in), len(genes))
    return genes_in


def main() -> None:
    sc.settings.verbosity = 1
    sc.settings.figdir = OUT

    adata = sc.read_h5ad(OUT / "DFU_foot_integrated.h5ad")
    log.info("Loaded %d cells", adata.n_obs)

    # ---------- T1 谱系注释 ----------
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
    # 非成纤维但低分化信号标记为未定
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"
    log.info("Lineage counts:\n%s", adata.obs["lineage"].value_counts().to_string())
    adata.obs["lineage"].value_counts().to_csv(OUT / "b2_lineage_counts.csv", lineterminator="\n")

    # ---------- T2 成纤维细胞亚聚类 ----------
    fib = adata[adata.obs["lineage"] == "Fibroblast"].copy()
    log.info("Fibroblasts: %d cells across %d samples", fib.n_obs, fib.obs["gsm"].nunique())
    # fib 的 X 已是 log1p（b2_01 完成），直接在 harmony PCA 上重聚类
    sc.pp.neighbors(fib, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.leiden(fib, resolution=0.6, key_added="fib_leiden",
                 flavor="igraph", n_iterations=2)
    sc.tl.umap(fib)
    log.info("Fibroblast subclusters: %d", fib.obs["fib_leiden"].nunique())

    # 衰老/YAP/Piezo 打分（X = log1p）
    for name, genes in SENESCENCE_PANEL.items():
        score(fib, genes, name)

    # 亚簇标记基因（成纤维亚群 top genes）
    sc.tl.rank_genes_groups(fib, groupby="fib_leiden", method="wilcoxon")
    deg = pd.DataFrame(fib.uns["rank_genes_groups"]["names"]).head(20)
    deg.to_csv(OUT / "b2_fibroblast_subcluster_top20.csv", index=False, lineterminator="\n")

    # 亚簇组成 x 条件
    comp = (fib.obs.groupby(["fib_leiden", "condition"]).size().unstack(fill_value=0))
    comp.to_csv(OUT / "b2_fibroblast_subcluster_by_condition.csv", lineterminator="\n")
    log.info("Subcluster x condition:\n%s", comp.to_string())

    sc.pl.umap(fib, color=["fib_leiden", "condition", "s_cell_cycle_arrest",
                           "s_SASP", "s_piezo"], ncols=3, save="_b2_fibro.png", show=False)

    # ---------- T3 D2 判定 ----------
    # (a) 细胞水平：Piezo1+ vs Piezo1- 成纤维细胞的衰老评分
    pz = fib[:, "PIEZO1"].X
    piezo_vec = (np.asarray(pz.todense()).ravel() if hasattr(pz, "todense")
                 else np.asarray(pz).ravel())
    fib.obs["piezo1_pos"] = piezo_vec > 0   # log1p(0)=0，>0 即原计数>0
    cell_level = fib.obs.groupby(["gsm", "condition", "piezo1_pos"])[
        ["s_cell_cycle_arrest", "s_SASP", "s_YAP_targets"]].mean().reset_index()
    cell_level.to_csv(OUT / "D2_senescence_by_piezo1_per_sample.csv", index=False, lineterminator="\n")
    piv = cell_level.pivot_table(index=["gsm", "condition"], columns="piezo1_pos",
                                 values=["s_cell_cycle_arrest", "s_SASP"])
    piv.columns = [f"{a}_{'pos' if b else 'neg'}" for a, b in piv.columns]
    piv = piv.dropna()
    piv.to_csv(OUT / "D2_paired_senescence_scores.csv", lineterminator="\n")
    if {"s_cell_cycle_arrest_pos", "s_cell_cycle_arrest_neg"}.issubset(piv.columns):
        from scipy.stats import wilcoxon, mannwhitneyu
        w = wilcoxon(piv["s_cell_cycle_arrest_pos"], piv["s_cell_cycle_arrest_neg"])
        u = mannwhitneyu(piv.loc[piv.index.get_level_values(1) == "DFU_healer",
                                 "s_cell_cycle_arrest_pos"],
                         piv.loc[piv.index.get_level_values(1) == "DFU_nonhealer",
                                 "s_cell_cycle_arrest_pos"])
        log.info("Wilcoxon paired (arrest pos vs neg, per sample): %s", w)
        log.info("Healer vs nonhealer (arrest pos fraction): %s", u)

    # (b) 样本水平：Piezo1+ 成纤维细胞比例，四组对比
    frac = (fib.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index())
    frac.to_csv(OUT / "D2_piezo1_fraction_per_sample.csv", index=False, lineterminator="\n")
    from scipy.stats import kruskal
    groups = [g["piezo1_pos"].values for _, g in frac.groupby("condition")]
    log.info("Kruskal across 4 conditions: %s", kruskal(*groups))

    # (c) 神经肽受体在成纤维细胞的表达（B3 前置）
    recs = [r for r in NEUROPEPTIDE_RECEPTORS if r in fib.var_names]
    sub = fib[:, recs]
    rec_expr = np.asarray(sub.X.toarray() if hasattr(sub.X, "toarray")
                          else sub.X)
    rec_df = pd.DataFrame(rec_expr, columns=recs, index=fib.obs_names)
    rec_df["condition"] = fib.obs["condition"].values
    rec_df["gsm"] = fib.obs["gsm"].values
    rec_df["fib_leiden"] = fib.obs["fib_leiden"].values
    rec_df.groupby(["condition", "gsm"])[recs].mean().reset_index() \
        .to_csv(OUT / "D3_receptor_expr_per_sample.csv", index=False, lineterminator="\n")

    fib.write_h5ad(OUT / "DFU_fibroblasts_annotated.h5ad", compression="gzip")
    log.info("DONE b2_02")


if __name__ == "__main__":
    main()
