# ============================================================
# CLOUD FULL-RUN / b1_01_load_qc.py
# Source: bioinfo/scripts/b1_01_load_qc.py, adapted for cloud paths + central config.
# Data: GSE168243 human DRG snRNA-seq (Nguyen et al., eLife 2021)
# Output: output_full/b1/hDRG_qc_clustered.h5ad + QC tables/plots
# NOTE: B1 is unchanged by the no-downsampling decision (DRG data are small),
#       but is re-run here so the whole pipeline is self-contained in the cloud.
# Run: python scripts/b1_01_load_qc.py
# ============================================================

import gzip
import logging
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd

random.seed(config.SEED)
np.random.seed(config.SEED)

OUT = config.B1
OUT.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b1_01_cloud")


def load_prep(path: Path) -> pd.DataFrame:
    """Read gene x cell dense CSV.gz and return cell x gene DataFrame."""
    return pd.read_csv(path, index_col=0).T


def main() -> None:
    import anndata as ad
    import scanpy as sc

    sc.settings.verbosity = 1
    sc.settings.figdir = OUT

    prep_files = sorted(config.DRG_DATA.glob("GSM51345*_prep*.csv.gz"))
    assert len(prep_files) == 6, f"expected 6 preps, found {len(prep_files)}"

    adatas, prep_keys = [], []
    for f in prep_files:
        gsm = f.name.split("_")[0]
        prep_id = "prep" + f.name.split("_prep")[1].removesuffix(".csv.gz")
        log.info("Reading %s -> %s", f.name, prep_id)
        df = load_prep(f)  # cells x genes, index=cell, columns=gene
        a = sc.AnnData(
            X=df.values.astype(np.float32),
            obs=pd.DataFrame(index=df.index),
            var=pd.DataFrame(index=df.columns),
        )
        a.obs["prep_id"] = prep_id
        a.obs["gsm"] = gsm
        adatas.append(a)
        prep_keys.append(prep_id)

    adata = ad.concat(adatas, label="prep_batch", keys=prep_keys, index_unique="-")
    del adatas
    adata.obs["prep_id"] = adata.obs["prep_id"].astype(str)
    log.info("Total nuclei before QC: %d", adata.n_obs)

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)

    qc_before = adata.obs.groupby("prep_id")[
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"]].median()
    qc_before.to_csv(OUT / "qc_stats_per_prep_before.csv", lineterminator="\n")

    adata = adata[(adata.obs["n_genes_by_counts"] > 200)
                  & (adata.obs["n_genes_by_counts"] < 8000)
                  & (adata.obs["pct_counts_mt"] < 10)
                  & (adata.obs["total_counts"] > 500)].copy()
    log.info("Nuclei after QC: %d", adata.n_obs)
    adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt", "prep_id"]].to_csv(
        OUT / "qc_per_cell_after.csv", lineterminator="\n")

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key="prep_id")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=30, svd_solver="arpack")
    sc.pp.neighbors(adata, n_pcs=20)
    sc.tl.leiden(adata, resolution=0.4, key_added="leiden",
                 flavor="igraph", n_iterations=2)
    sc.tl.umap(adata)
    log.info("Clusters found: %d", adata.obs["leiden"].nunique())

    adata.write_h5ad(OUT / "hDRG_qc_clustered.h5ad")
    sc.pl.umap(adata, color=["prep_id", "leiden"], save="_b1_prep_leiden.png",
               wspace=0.35, show=False)

    markers = ["PIEZO1", "PIEZO2", "RBFOX3", "NEFH", "NEFL", "SCN10A", "TRPV1",
               "CALCA", "TAC1", "MRGPRD", "NPPB", "SSTR2", "PVALB", "NTRK2",
               "NTRK3", "RET", "MPZ", "PLP1", "SOX10", "PTPRC", "PDGFRA", "COL1A1"]
    markers_in = [m for m in markers if m in adata.var_names]
    raw = adata.raw[:, markers_in]
    Xr = raw.X.toarray() if hasattr(raw.X, "toarray") else np.asarray(raw.X)
    md = pd.DataFrame(Xr, columns=markers_in, index=adata.obs_names)
    md["leiden"] = adata.obs["leiden"].values
    md.groupby("leiden").mean().round(3).to_csv(
        OUT / "marker_avg_expr_by_cluster.csv", lineterminator="\n")

    pos_rate = {}
    for m in ["PIEZO1", "PIEZO2"]:
        if m in markers_in:
            pos_rate[m] = (md[m] > 0).groupby(adata.obs["leiden"].values).mean().round(4)
    pd.DataFrame(pos_rate).to_csv(
        OUT / "piezo1_piezo2_positive_rate_by_cluster.csv", lineterminator="\n")

    log.info("DONE b1_01 (cloud full-run)")


if __name__ == "__main__":
    main()
