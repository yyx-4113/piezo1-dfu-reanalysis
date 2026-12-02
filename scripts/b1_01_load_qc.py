# ============================================================
# b1_01_load_qc.py — hDRG snRNA-seq 数据加载、QC、聚类（scanpy 版）
# 课题：Piezo1 介导神经-成纤维细胞交互紊乱（AIM 0 / B1）
# 数据：GSE168243（Nguyen/Ryba/Davidson 2021, eLife 10:e71752）
#       PRJNA706664，5 供体 6 prep，processed dense CSV（gene × cell）
# 纪律：随机种子固定；QC 前后细胞数落盘；图表全部落盘 output/b1/
# 运行：python b1_01_load_qc.py
# 注：原 R/Seurat 方案因 R-4.4.3 无 Rtools 且 CRAN 无 R-4.6.0
#     Windows 二进制而不可行，scanpy 为既定执行路径（2026-12-02 决策）。
# ============================================================

import os
import gzip
import logging
import random
from pathlib import Path

import numpy as np
import pandas as pd

random.seed(12345)
np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "data" / "GSE168243"
OUT = PROJ / "output" / "b1"
OUT.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b1_01")


def load_prep(path: Path) -> pd.DataFrame:
    """读取 gene x cell dense CSV.gz，转置为 cell x gene DataFrame。"""
    df = pd.read_csv(path, index_col=0)
    return df.T  # cells x genes


def main() -> None:
    import scanpy as sc

    sc.settings.verbosity = 2
    sc.settings.figdir = OUT

    prep_files = sorted(DATA.glob("GSM51345*_prep*.csv.gz"))
    assert len(prep_files) == 6, f"expected 6 preps, found {len(prep_files)}"

    adatas = []
    prep_keys = []
    for f in prep_files:
        gsm = f.name.split("_")[0]          # GSM5134537
        prep_id = "prep" + f.name.split("_prep")[1].removesuffix(".csv.gz")  # prep1
        log.info("Reading %s -> %s", f.name, prep_id)
        X = load_prep(f)                    # cells x genes (counts)
        a = sc.AnnData(X=X.astype(np.float32))
        a.obs["prep_id"] = prep_id
        a.obs["gsm"] = gsm
        adatas.append(a)
        prep_keys.append(prep_id)

    import anndata as ad
    adata = ad.concat(adatas, label="prep_batch", keys=prep_keys, index_unique="-")
    adata.obs["prep_id"] = adata.obs["prep_id"].astype(str)
    log.info("Total nuclei before QC: %d", adata.n_obs)

    # ---------- QC（snRNA 参数） ----------
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    qc_before = adata.obs.groupby("prep_id")[
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
    ].median()
    qc_before.to_csv(OUT / "qc_stats_per_prep_before.csv", lineterminator="\n")
    log.info("QC medians per prep:\n%s", qc_before)

    adata = adata[(adata.obs["n_genes_by_counts"] > 200)
                  & (adata.obs["n_genes_by_counts"] < 8000)
                  & (adata.obs["pct_counts_mt"] < 10)
                  & (adata.obs["total_counts"] > 500)].copy()
    log.info("Nuclei after QC: %d", adata.n_obs)
    adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt", "prep_id"]].to_csv(
        OUT / "qc_per_cell_after.csv", lineterminator="\n")

    # ---------- 归一化与降维 ----------
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key="prep_id")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=30, svd_solver="arpack")
    sc.pp.neighbors(adata, n_pcs=20)
    sc.tl.leiden(adata, resolution=0.4, key_added="leiden", flavor="igraph", n_iterations=2)
    sc.tl.umap(adata)
    log.info("Clusters found: %d", adata.obs["leiden"].nunique())

    adata.write_h5ad(OUT / "hDRG_qc_clustered.h5ad")
    sc.pl.umap(adata, color=["prep_id", "leiden"], save="_b1_prep_leiden.png",
               wspace=0.35, show=False)

    # ---------- 标记基因检查（注释前 sanity check） ----------
    markers = ["PIEZO1", "PIEZO2",
               "RBFOX3", "NEFH", "NEFL", "SCN10A", "TRPV1", "CALCA", "TAC1",
               "MRGPRD", "NPPB", "SSTR2", "PVALB", "NTRK2", "NTRK3", "RET",
               "MPZ", "PLP1", "SOX10", "PTPRC", "PDGFRA", "COL1A1"]
    markers_in = [m for m in markers if m in adata.var_names]
    missing = sorted(set(markers) - set(markers_in))
    if missing:
        log.warning("Markers absent from matrix: %s", missing)

    # X 经 scale 后为 z-score；均值与阳性率均用 log1p 层（raw，log1p(0)=0，>0 即原计数>0）
    raw = adata.raw[:, markers_in]
    Xr = raw.X.toarray() if hasattr(raw.X, "toarray") else np.asarray(raw.X)
    md = pd.DataFrame(Xr, columns=markers_in, index=adata.obs_names)
    md["leiden"] = adata.obs["leiden"].values
    avg = md.groupby("leiden").mean().round(3)
    avg.to_csv(OUT / "marker_avg_expr_by_cluster.csv", lineterminator="\n")
    log.info("Marker means (log1p):\n%s", avg.loc[:, ["PIEZO1", "PIEZO2", "CALCA", "SCN10A", "MPZ"]].to_string())

    pos_rate = {}
    for m in ["PIEZO1", "PIEZO2"]:
        if m in markers_in:
            pos_rate[m] = (md[m] > 0).groupby(adata.obs["leiden"].values).mean().round(4)
    pd.DataFrame(pos_rate).to_csv(OUT / "piezo1_piezo2_positive_rate_by_cluster.csv", lineterminator="\n")

    log.info("DONE b1_01 — next: b1_02 annotation & PIEZO1 quantification")


if __name__ == "__main__":
    main()
