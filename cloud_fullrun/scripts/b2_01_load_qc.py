# ============================================================
# CLOUD FULL-RUN / b2_01_load_qc.py — DFU scRNA-seq loading, QC, integration
# Source: bioinfo/scripts/b2_01_load_qc.py
# KEY CHANGE: MAX_PER_SAMPLE = None (config.py) -> all QC-passing cells retained.
# Two-pass gene whitelist + sparse CSR are kept to control memory on the way in;
# the Harmony/leiden/UMAP stages then scale with the full ~80k cells.
# Recommended RAM: >= 32 GB. Output: output_full/b2/DFU_foot_integrated.h5ad
# Run: python scripts/b2_01_load_qc.py
# ============================================================

import gc
import gzip
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd
import scipy.sparse as sp

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_01_cloud")

OUT = config.B2
OUT.mkdir(parents=True, exist_ok=True)


def warn_ram() -> None:
    try:
        with open("/proc/meminfo", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    gb = int(line.split()[1]) / 1024 / 1024
                    if gb < 24:
                        log.warning("Detected RAM %.1f GB; full run recommends >=32 GB", gb)
                    else:
                        log.info("Detected RAM %.1f GB", gb)
                    return
    except OSError:
        pass
    log.info("RAM check unavailable on this OS; README requires >=32 GB")


def parse_series_matrix(path: Path) -> pd.DataFrame:
    rows: dict[str, list[str]] = {}
    gsm_order: list[str] = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("!Sample_geo_accession"):
                gsm_order = [t.strip('"') for t in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [t.strip('"') for t in line.split("\t")[1:]]
                if not vals:
                    continue
                if vals[0].startswith("tissue:") and "tissue" not in rows:
                    rows["tissue"] = [v.split("tissue:")[1].strip() for v in vals]
                elif vals[0].startswith("disease:") and "disease" not in rows:
                    rows["disease"] = [v.split("disease:")[1].strip() for v in vals]
    return pd.DataFrame({"gsm": gsm_order,
                         "tissue": rows.get("tissue", []),
                         "disease": rows.get("disease", [])})


def load_sample_counts(f: Path) -> pd.DataFrame:
    """Read single-sample dense CSV (gene x cell), return cell x gene."""
    return pd.read_csv(f, index_col=0).T


def main() -> None:
    import anndata as ad
    import scanpy as sc

    sc.settings.verbosity = 1
    sc.settings.figdir = OUT
    warn_ram()
    log.info("MODE: MAX_PER_SAMPLE=%s (None = full cohort)", config.MAX_PER_SAMPLE)

    meta = parse_series_matrix(config.DFU_SERIES_MATRIX)
    foot = meta[meta["tissue"] == "Foot skin"].copy()
    foot["condition"] = foot["disease"].map({
        "Non-diabetic": "Healthy",
        "Non-DFU Diabetic": "Diabetic_noUlcer",
        "DFU-healer": "DFU_healer",
        "DFU-nonhealer": "DFU_nonhealer",
    })
    log.info("Foot-skin samples:\n%s", foot["condition"].value_counts().to_string())
    foot.to_csv(OUT / "b2_foot_sample_metadata.csv", index=False, lineterminator="\n")

    # resolve files by GSM prefix (robust to title formatting)
    files = []
    for gsm in foot["gsm"]:
        matches = sorted(config.DFU_DATA.glob(f"{gsm}_*counts.csv.gz"))
        if len(matches) != 1:
            raise FileNotFoundError(f"Expected exactly one file for {gsm}, got {matches}")
        files.append(matches[0])
    foot = foot.assign(file=files)
    log.info("Samples with files: %d", len(foot))

    # ---------- Pass 1: gene detection counts ----------
    det_frames = []
    for _, row in foot.iterrows():
        X = load_sample_counts(row["file"])
        detected = (X > 0).sum(axis=0)
        det_frames.append(pd.DataFrame({"gene": detected.index,
                                        "n_cells": detected.values}))
        del X
        gc.collect()
        log.info("Pass1 done %s", row["gsm"])
    det = pd.concat(det_frames).groupby("gene")["n_cells"].sum()
    keep_genes = sorted(det[det >= config.MIN_CELLS_PER_GENE].index)
    log.info("Gene whitelist: %d / %d", len(keep_genes), det.shape[0])
    pd.Series(keep_genes).to_csv(OUT / "b2_gene_whitelist.csv",
                                 index=False, lineterminator="\n")
    del det, det_frames
    gc.collect()

    # ---------- Pass 2: sparse load + QC + (optional) cap ----------
    rng = np.random.default_rng(config.SEED)
    adatas, keys = [], []
    total_raw = 0
    total_kept = 0
    for _, row in foot.iterrows():
        X = load_sample_counts(row["file"])
        raw_n = X.shape[0]
        total_raw += raw_n
        common = [g for g in keep_genes if g in X.columns]
        Xs = X[common]
        a = ad.AnnData(X=sp.csr_matrix(Xs.values.astype(np.float32)),
                       obs=pd.DataFrame(index=Xs.index),
                       var=pd.DataFrame(index=common))
        a.obs["gsm"] = row["gsm"]
        a.obs["condition"] = row["condition"]
        a.var["mt"] = a.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                                   log1p=False, inplace=True)
        a = a[(a.obs["n_genes_by_counts"] > config.MIN_CELLS)
              & (a.obs["n_genes_by_counts"] < config.MAX_CELLS)
              & (a.obs["pct_counts_mt"] < config.MAX_MT)
              & (a.obs["total_counts"] > config.MIN_COUNTS)].copy()
        if config.MAX_PER_SAMPLE is not None and a.n_obs > config.MAX_PER_SAMPLE:
            sel = rng.choice(a.n_obs, size=config.MAX_PER_SAMPLE, replace=False)
            a = a[sel].copy()
        total_kept += a.n_obs
        adatas.append(a)
        keys.append(row["gsm"])
        del X, Xs
        gc.collect()
        log.info("Pass2 done %s (%d/%d cells kept)", row["gsm"], a.n_obs, raw_n)

    adata = ad.concat(adatas, label="sample", keys=keys, index_unique="-")
    del adatas
    gc.collect()
    log.info("Raw cells read: %d | cells after QC+cap: %d | genes: %d",
             total_raw, adata.n_obs, adata.n_vars)
    adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt", "condition"]] \
        .to_csv(OUT / "b2_qc_per_cell.csv", lineterminator="\n")
    adata.obs.groupby(["condition", "gsm"])[
        ["n_genes_by_counts", "pct_counts_mt"]].median().to_csv(
        OUT / "b2_qc_per_sample.csv", lineterminator="\n")

    # ---------- normalisation / integration ----------
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=config.N_HVG, batch_key="gsm")
    hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=config.N_PCS, svd_solver="arpack")

    import harmonypy as hm
    ho = hm.run_harmony(hvg.obsm["X_pca"], hvg.obs, ["gsm"],
                        random_state=config.SEED)
    adata.obsm["X_pca_harmony"] = np.asarray(ho.Z_corr.T)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony",
                    n_neighbors=config.N_NEIGHBORS)
    sc.tl.leiden(adata, resolution=config.LEIDEN_RES_MAJOR,
                 key_added="leiden", flavor="igraph", n_iterations=2)
    sc.tl.umap(adata)
    log.info("Major clusters: %d", adata.obs["leiden"].nunique())

    adata.write_h5ad(OUT / "DFU_foot_integrated.h5ad", compression="gzip")
    sc.pl.umap(adata, color=["condition", "leiden"],
               save="_b2_cond_leiden.png", wspace=0.35, show=False)
    log.info("DONE b2_01 (cloud full-run)")


if __name__ == "__main__":
    main()
