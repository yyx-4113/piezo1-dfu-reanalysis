# ============================================================
# b2_01_load_qc.py — DFU scRNA-seq（GSE165816）足部皮肤加载/QC/整合
# 内存约束版：本机 8 GB RAM，两遍法 + 稀疏矩阵
#   Pass 1: 逐样本统计基因检出（gene, n_cells）→ 全局白名单
#   Pass 2: 逐样本加载并切白名单列 → 稀疏 AnnData → QC → Harmony
#   scale/PCA 仅对 HVG（子集后 dense 可控）
# 数据：GSE165816，Theocharidis et al., Nat Commun 2022（PMID 35013299）
# 元数据：程序化解析 series matrix
# 运行：python b2_01_load_qc.py
# ============================================================

import os
import gc
import gzip
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "data" / "GSE165816"
SM = PROJ / "data" / "GSE165816_series_matrix.txt.gz"
OUT = PROJ / "output" / "b2"
OUT.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_01")

MIN_CELLS_PER_GENE = 100  # 全数据集中基因被 >=100 个细胞检出才保留（内存约束）
MIN_CELLS = 200           # QC：核/细胞基因数下限
MAX_CELLS = 6000
MAX_MT = 15.0
MIN_COUNTS = 1000
MAX_PER_SAMPLE = 1200     # 每样本随机降采样上限（固定种子，条件内无偏；内存约束）


def parse_series_matrix(path: Path) -> pd.DataFrame:
    rows = {}
    gsm_order = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("!Sample_geo_accession"):
                gsm_order = [t.strip('"') for t in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                rows["title"] = [t.strip('"') for t in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [t.strip('"') for t in line.split("\t")[1:]]
                if vals and vals[0].startswith("tissue:"):
                    rows["tissue"] = [v.split("tissue:")[1].strip() for v in vals]
                elif vals and vals[0].startswith("disease:"):
                    rows["disease"] = [v.split("disease:")[1].strip() for v in vals]
    df = pd.DataFrame({"gsm": gsm_order})
    for k in ("title", "tissue", "disease"):
        df[k] = rows[k]
    return df


def load_sample_counts(f: Path) -> pd.DataFrame:
    """读单样本 dense CSV（gene x cell），返回 cell x gene。"""
    return pd.read_csv(f, index_col=0).T


def main() -> None:
    import scanpy as sc
    import anndata as ad
    sc.settings.verbosity = 1
    sc.settings.figdir = OUT

    meta = parse_series_matrix(SM)
    foot = meta[meta["tissue"] == "Foot skin"].copy()
    foot["condition"] = foot["disease"].map({
        "Non-diabetic": "Healthy",
        "Non-DFU Diabetic": "Diabetic_noUlcer",
        "DFU-healer": "DFU_healer",
        "DFU-nonhealer": "DFU_nonhealer",
    })
    log.info("Foot-skin samples:\n%s", foot["condition"].value_counts().to_string())
    foot.to_csv(OUT / "b2_foot_sample_metadata.csv", index=False, lineterminator="\n")

    # 文件索引：GSM -> csv 路径
    def sample_file(row):
        tag = row["title"].split(":")[0]
        return DATA / f"{row['gsm']}_{tag}counts.csv.gz"

    foot["file"] = foot.apply(sample_file, axis=1)
    foot = foot[foot["file"].apply(lambda p: p.exists())].reset_index(drop=True)
    log.info("Samples with files: %d", len(foot))

    # ---------- Pass 1：基因检出统计 ----------
    det_frames = []
    for _, row in foot.iterrows():
        X = load_sample_counts(row["file"])              # cells x genes
        detected = (X > 0).sum(axis=0)                   # per gene
        det_frames.append(pd.DataFrame({"gene": detected.index,
                                        "n_cells": detected.values}))
        del X
        gc.collect()
        log.info("Pass1 done %s", row["gsm"])
    det = pd.concat(det_frames).groupby("gene")["n_cells"].sum()
    keep_genes = sorted(det[det >= MIN_CELLS_PER_GENE].index)
    log.info("Gene whitelist: %d / %d", len(keep_genes), det.shape[0])
    pd.Series(keep_genes).to_csv(OUT / "b2_gene_whitelist.csv", index=False, lineterminator="\n")
    del det, det_frames
    gc.collect()

    # ---------- Pass 2：稀疏加载 + QC + 每样本降采样 ----------
    rng = np.random.default_rng(12345)
    adatas, keys = [], []
    for _, row in foot.iterrows():
        X = load_sample_counts(row["file"])
        common = [g for g in keep_genes if g in X.columns]
        Xs = X[common]
        a = sc.AnnData(X=sp.csr_matrix(Xs.values.astype(np.float32)),
                       obs=pd.DataFrame(index=Xs.index),
                       var=pd.DataFrame(index=common))
        a.obs["gsm"] = row["gsm"]
        a.obs["condition"] = row["condition"]
        a.var["mt"] = a.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                                   log1p=False, inplace=True)
        a = a[(a.obs["n_genes_by_counts"] > MIN_CELLS)
              & (a.obs["n_genes_by_counts"] < MAX_CELLS)
              & (a.obs["pct_counts_mt"] < MAX_MT)
              & (a.obs["total_counts"] > MIN_COUNTS)].copy()
        if a.n_obs > MAX_PER_SAMPLE:
            sel = rng.choice(a.n_obs, size=MAX_PER_SAMPLE, replace=False)
            a = a[sel].copy()
        adatas.append(a)
        keys.append(row["gsm"])
        del X, Xs
        gc.collect()
        log.info("Pass2 done %s (%d cells kept)", row["gsm"], a.n_obs)

    adata = ad.concat(adatas, label="sample", keys=keys, index_unique="-")
    del adatas
    gc.collect()
    log.info("Cells after QC: %d | genes: %d", adata.n_obs, adata.n_vars)
    adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt", "condition"]] \
        .to_csv(OUT / "b2_qc_per_cell.csv", lineterminator="\n")
    adata.obs.groupby(["condition", "gsm"])[
        ["n_genes_by_counts", "pct_counts_mt"]].median().to_csv(OUT / "b2_qc_per_sample.csv", lineterminator="\n")

    # ---------- 归一化 + Harmony 整合 ----------
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    # 注意：不设 adata.raw（8GB 内存约束，raw 会整体复制稀疏矩阵）。
    # X 即 log1p 矩阵，打分/阳性率均基于 X（log1p(0)=0，>0 判阳性成立）。
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="gsm")
    hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=30, svd_solver="arpack")

    import harmonypy as hm
    ho = hm.run_harmony(hvg.obsm["X_pca"], hvg.obs, ["gsm"], random_state=12345)
    adata.obsm["X_pca_harmony"] = np.asarray(ho.Z_corr.T)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.leiden(adata, resolution=0.5, key_added="leiden",
                 flavor="igraph", n_iterations=2)
    sc.tl.umap(adata)
    log.info("Major clusters: %d", adata.obs["leiden"].nunique())

    adata.write_h5ad(OUT / "DFU_foot_integrated.h5ad", compression="gzip")
    sc.pl.umap(adata, color=["condition", "leiden"], save="_b2_cond_leiden.png",
               wspace=0.35, show=False)
    log.info("DONE b2_01")


if __name__ == "__main__":
    main()
