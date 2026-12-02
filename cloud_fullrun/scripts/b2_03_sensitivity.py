# ============================================================
# CLOUD FULL-RUN / b2_03_sensitivity.py
# Source: bioinfo/scripts/b2_03_sensitivity.py (paths via config).
# Prespecified sensitivity tests S1-S8 with BH-FDR; unit = sample.
# Input:  output_full/b2/DFU_fibroblasts_annotated.h5ad
# Output: D2s_sensitivity_summary.csv, D2s_per_sample_combined.csv,
#         D2s_condition_means.csv
# Run: python scripts/b2_03_sensitivity.py
# ============================================================

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import false_discovery_control, mannwhitneyu, spearmanr, wilcoxon

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_03_cloud")

COND_ORDER = ["Healthy", "Diabetic_noUlcer", "DFU_healer", "DFU_nonhealer"]


def mwu_nh(df, col, group_col="condition"):
    h = df.loc[df[group_col] == "DFU_healer", col].dropna()
    nh = df.loc[df[group_col] == "DFU_nonhealer", col].dropna()
    U, p = mannwhitneyu(nh, h, alternative="two-sided")
    return U, p, len(h), len(nh), float(h.median()), float(nh.median())


def dense_col(adata, gene):
    X = adata[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v


def main() -> None:
    fib = sc.read_h5ad(config.B2 / "DFU_fibroblasts_annotated.h5ad")
    log.info("Loaded fibroblasts: %d cells, %d samples",
             fib.n_obs, fib.obs["gsm"].nunique())

    fib.obs["mki67_pos"] = dense_col(fib, "MKI67") > 0
    log.info("MKI67+ fibroblasts: %d (%.1f%%)",
             int(fib.obs["mki67_pos"].sum()), 100 * fib.obs["mki67_pos"].mean())

    # Proliferating pool = MKI67-detected cells UNION the cycling subcluster.
    # Leiden cluster IDs are NOT stable across runs: the full-cohort run resolves an
    # extra subcluster and renumbers, so the cycling cluster is located from the data
    # (highest mean MKI67) instead of a hard-coded ID. Reference (downsampled) run: "9".
    _mki67_by_cluster = (
        pd.Series(dense_col(fib, "MKI67"), index=fib.obs_names)
        .groupby(fib.obs["fib_leiden"].astype(str).values)
        .mean()
        .sort_index()
    )
    cycling_cl = str(_mki67_by_cluster.idxmax())
    if float(_mki67_by_cluster.max()) < 0.2:
        cycling_cl = None  # no convincing cycling cluster; rely on MKI67 detection only
    log.info("Mean MKI67 by fibroblast subcluster: %s",
             {k: round(float(v), 2) for k, v in _mki67_by_cluster.items()})
    log.info("Cycling subcluster used for the proliferating pool: %s", cycling_cl)
    fib.obs["prolif"] = fib.obs["mki67_pos"]
    if cycling_cl is not None:
        fib.obs["prolif"] = fib.obs["prolif"] | (fib.obs["fib_leiden"].astype(str) == cycling_cl)
    nonprolif = fib[~fib.obs["prolif"]].copy()
    log.info("Non-proliferating fibroblasts: %d cells", nonprolif.n_obs)

    rows, per_sample_frames = [], []

    # S1
    npz_per = nonprolif.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index()
    npz_per.columns = ["gsm", "condition", "piezo1_frac_nonprolif"]
    per_sample_frames.append(npz_per)
    U, p, nh_, nnh, med_h, med_nh = mwu_nh(npz_per, "piezo1_frac_nonprolif")
    rows.append(dict(test="S1_piezo1_frac_nonprolif_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=med_h, median_nonhealer=med_nh))
    log.info("S1: nonhealer %.3f vs healer %.3f, p=%.4f", med_nh, med_h, p)

    all_per = fib.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index()
    all_per.columns = ["gsm", "condition", "piezo1_frac_all"]
    per_sample_frames.append(all_per)
    U2, p2, _, _, mh2, mn2 = mwu_nh(all_per, "piezo1_frac_all")
    rows.append(dict(test="S1b_piezo1_frac_all_nonhealer_vs_healer",
                     statistic=U2, p=p2, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh2, median_nonhealer=mn2))

    # S2
    for score_col, tag in [("s_cell_cycle_arrest", "arrest"), ("s_SASP", "SASP"),
                           ("s_YAP_targets", "YAP")]:
        piv = nonprolif.obs.groupby(["gsm", "condition", "piezo1_pos"])[score_col].mean().unstack()
        piv.columns = ["neg", "pos"]
        piv = piv.dropna()
        piv["diff"] = piv["pos"] - piv["neg"]
        piv = piv.reset_index()
        piv.columns = ["gsm", "condition", f"{tag}_neg", f"{tag}_pos", f"{tag}_diff"]
        per_sample_frames.append(piv[["gsm", "condition", f"{tag}_neg",
                                      f"{tag}_pos", f"{tag}_diff"]])
        stat, pw = wilcoxon(piv[f"{tag}_pos"], piv[f"{tag}_neg"])
        rows.append(dict(test=f"S2_{tag}_pos_minus_neg_nonprolif_paired",
                         statistic=stat, p=pw, n_healer=len(piv), n_nonhealer=len(piv),
                         median_healer=float(piv.loc[piv.condition == "DFU_healer", f"{tag}_diff"].median()),
                         median_nonhealer=float(piv.loc[piv.condition == "DFU_nonhealer", f"{tag}_diff"].median())))
        log.info("S2 %s: %d/%d samples pos>neg, p=%.4f",
                 tag, int((piv[f"{tag}_diff"] > 0).sum()), len(piv), pw)

    # S3
    m3 = nonprolif.obs.groupby(["gsm", "condition"])[
        ["s_cell_cycle_arrest", "s_SASP"]].mean().reset_index()
    per_sample_frames.append(m3.rename(columns={"s_cell_cycle_arrest": "arrest_nonprolif",
                                                "s_SASP": "SASP_nonprolif"}))
    for col, tag in [("s_cell_cycle_arrest", "arrest"), ("s_SASP", "SASP")]:
        U, p, _, _, mh, mn = mwu_nh(m3, col)
        rows.append(dict(test=f"S3_{tag}_nonprolif_nonhealer_vs_healer",
                         statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                         median_healer=mh, median_nonhealer=mn))
        log.info("S3 %s: nonhealer %.3f vs healer %.3f, p=%.4f", tag, mn, mh, p)

    # S4
    for gene in ["CDKN2A", "CDKN1A", "GLB1"]:
        nonprolif.obs[f"{gene}_pos"] = dense_col(nonprolif, gene) > 0
        gp = nonprolif.obs.groupby(["gsm", "condition"])[f"{gene}_pos"].mean().reset_index()
        per_sample_frames.append(gp)
        U, p, _, _, mh, mn = mwu_nh(gp, f"{gene}_pos")
        rows.append(dict(test=f"S4_{gene}_posfrac_nonprolif_nonhealer_vs_healer",
                         statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                         median_healer=mh, median_nonhealer=mn))
        log.info("S4 %s: nonhealer %.3f vs healer %.3f, p=%.4f", gene, mn, mh, p)

    # S5
    nonprolif.obs["sfrp1_pos"] = dense_col(nonprolif, "SFRP1") > 0
    sp = nonprolif.obs.groupby(["gsm", "condition"])["sfrp1_pos"].mean().reset_index()
    per_sample_frames.append(sp)
    U, p, _, _, mh, mn = mwu_nh(sp, "sfrp1_pos")
    rows.append(dict(test="S5_sfrp1_posfrac_nonprolif_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S5 SFRP1+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    # S6
    mp = fib.obs.groupby(["gsm", "condition"])["mki67_pos"].mean().reset_index()
    per_sample_frames.append(mp)
    U, p, _, _, mh, mn = mwu_nh(mp, "mki67_pos")
    rows.append(dict(test="S6_mki67_posfrac_all_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S6 MKI67+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    # S7
    rhos = []
    for gsm, sub in nonprolif.obs.groupby("gsm"):
        idx = sub.index
        if len(idx) < 30:
            continue
        pz = dense_col(nonprolif[idx, :], "PIEZO1")
        ar = sub["s_cell_cycle_arrest"].values
        r, _ = spearmanr(pz, ar)
        rhos.append(dict(gsm=gsm, condition=sub["condition"].iloc[0],
                         n=len(idx), spearman_piezo1_arrest=r))
    rdf = pd.DataFrame(rhos)
    stat, prho = wilcoxon(rdf["spearman_piezo1_arrest"])
    rows.append(dict(test="S7_spearman_piezo1_arrest_nonprolif_signedrank_vs0",
                     statistic=stat, p=prho,
                     n_healer=int((rdf.condition == "DFU_healer").sum()),
                     n_nonhealer=int((rdf.condition == "DFU_nonhealer").sum()),
                     median_healer=float(rdf.loc[rdf.condition == "DFU_healer", "spearman_piezo1_arrest"].median()),
                     median_nonhealer=float(rdf.loc[rdf.condition == "DFU_nonhealer", "spearman_piezo1_arrest"].median())))
    log.info("S7 median rho=%.3f, signed-rank p=%.4f",
             rdf["spearman_piezo1_arrest"].median(), prho)
    per_sample_frames.append(rdf)

    # S8
    pp = fib[fib.obs["piezo1_pos"]].copy()
    s8 = pp.obs.groupby(["gsm", "condition"])["s_cell_cycle_arrest"].mean().reset_index()
    s8.columns = ["gsm", "condition", "arrest_in_piezo1pos"]
    per_sample_frames.append(s8)
    U, p, _, _, mh, mn = mwu_nh(s8, "arrest_in_piezo1pos")
    rows.append(dict(test="S8_arrest_in_piezo1pos_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S8 arrest in Piezo1+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    summ = pd.DataFrame(rows)
    summ["q_BH"] = false_discovery_control(summ["p"].values, method="bh")
    summ.to_csv(config.B2 / "D2s_sensitivity_summary.csv",
                index=False, lineterminator="\n")

    merged = None
    for f in per_sample_frames:
        merged = f if merged is None else merged.merge(f, on=["gsm", "condition"], how="outer")
    merged.to_csv(config.B2 / "D2s_per_sample_combined.csv",
                  index=False, lineterminator="\n")

    view = merged.groupby("condition")[[c for c in merged.columns
                                        if c not in ("gsm", "condition")]].mean(numeric_only=True).round(3)
    view = view.reindex([c for c in COND_ORDER if c in view.index])
    view.to_csv(config.B2 / "D2s_condition_means.csv", lineterminator="\n")
    log.info("Condition means:\n%s", view.to_string())
    log.info("DONE b2_03 (cloud full-run)")


if __name__ == "__main__":
    main()
