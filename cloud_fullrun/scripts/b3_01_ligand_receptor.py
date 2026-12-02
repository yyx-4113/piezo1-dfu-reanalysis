# ============================================================
# CLOUD FULL-RUN / b3_01_ligand_receptor.py
# Source: bioinfo/scripts/b3_01_ligand_receptor.py (paths via config).
# Cross-dataset ligand-receptor ranking only; NOT proof of cell-cell communication.
# Input:  output_full/b1/hDRG_annotated.h5ad
#         output_full/b2/DFU_fibroblasts_annotated.h5ad
# Output: output_full/b3/D3_*.csv
# Run: python scripts/b3_01_ligand_receptor.py
# ============================================================

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd
import scanpy as sc

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b3_01_cloud")

LR_PAIRS = [
    ("CALCA", ["RAMP1", "CALCRL"], "CGRP"),
    ("TAC1", ["TACR1"], "Substance P"),
    ("NPPB", ["NPR3"], "NPPB"),
    ("NGF", ["NTRK1"], "NGF"),
    ("BDNF", ["NTRK2"], "BDNF"),
    ("GDNF", ["GFRA1", "RET"], "GDNF"),
    ("VGF", ["NTRK2", "NTRK1"], "VGF"),
]


def pos_vec(adata, gene):
    if gene not in adata.var_names:
        return None
    X = adata[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v > 0


def mean_vec(adata, gene):
    if gene not in adata.var_names:
        return None
    X = adata[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v


def main() -> None:
    sc.settings.verbosity = 1
    drg = sc.read_h5ad(config.B1 / "hDRG_annotated.h5ad")
    fib = sc.read_h5ad(config.B2 / "DFU_fibroblasts_annotated.h5ad")
    log.info("DRG nuclei: %d | fibroblasts: %d", drg.n_obs, fib.n_obs)

    neuron_mask = drg.obs["annot"].str.contains("Nociceptor|LTMR|A_delta|Proprioceptor")
    pz = pos_vec(drg, "PIEZO1")
    neurons = drg[neuron_mask].copy()
    pz_n = pz[neuron_mask]

    rows = []
    for lig, recs, name in LR_PAIRS:
        lv = pos_vec(neurons, lig)
        if lv is None:
            log.warning("ligand %s absent in DRG", lig)
            continue
        piezo1_pos_n = int(pz_n.sum())
        both = int((lv & pz_n).sum())
        for r in recs:
            rv_f = mean_vec(fib, r)
            rv_f = rv_f if rv_f is not None else np.full(fib.n_obs, np.nan)
            rec_pos = rv_f > 0
            rows.append({
                "ligand": lig, "pathway": name, "receptor": r,
                "drn_piezo1_pos_n": piezo1_pos_n,
                "drn_piezo1_ligand_both_n": both,
                "drn_piezo1_ligand_both_frac": round(both / max(piezo1_pos_n, 1), 3),
                "fib_receptor_pos_frac": round(float(rec_pos.mean()), 3),
                "fib_receptor_mean_log1p": round(float(np.nanmean(rv_f)), 3),
            })
    lr = pd.DataFrame(rows)
    lr.to_csv(config.B3 / "D3_ligand_receptor_priority.csv",
              index=False, lineterminator="\n")
    log.info("D3 table:\n%s", lr.to_string(index=False))

    pz_f = pos_vec(fib, "PIEZO1")
    fib.obs["piezo1_pos"] = pz_f
    recs_all = sorted({r for _, recs, _ in LR_PAIRS for r in recs})
    recs_in = [r for r in recs_all if r in fib.var_names]
    per = fib.obs[["fib_leiden", "condition", "piezo1_pos", "gsm"]].join(
        pd.DataFrame({r: mean_vec(fib, r) for r in recs_in}, index=fib.obs_names))
    per.groupby(["fib_leiden", "piezo1_pos"])[recs_in].mean().round(3).to_csv(
        config.B3 / "D3_receptor_by_subcluster_piezo1.csv", lineterminator="\n")

    for r in recs_in:
        per[f"{r}_pos"] = per[r] > 0
    paired = per.groupby(["gsm", "piezo1_pos"])[recs_in].mean().reset_index()
    piv = paired.pivot(index="gsm", columns="piezo1_pos", values=recs_in)
    piv.columns = [f"{a}_{'pos' if b else 'neg'}" for a, b in piv.columns]
    piv = piv.dropna()
    piv.to_csv(config.B3 / "D3_receptor_paired_per_sample.csv", lineterminator="\n")
    from scipy.stats import wilcoxon
    for r in recs_in:
        c = f"{r}_pos" if f"{r}_pos" in piv.columns else None
        if c and f"{r}_neg" in piv.columns:
            w = wilcoxon(piv[c], piv[f"{r}_neg"])
            log.info("%s Piezo1+ vs - paired: stat=%.1f p=%.4f",
                     r, w.statistic, w.pvalue)
    log.info("DONE b3_01 (cloud full-run)")


if __name__ == "__main__":
    main()
