# ============================================================
# b2_03_sensitivity.py — 投稿前必办①：Ki-67 排除敏感性分析
# 目的：检验"Piezo1+ 与衰老的关联"及"healer vs nonhealer 差异"
#       是否被增殖性成纤维细胞（MKI67+，簇9）混淆。
# 设计：
#   S1  非增殖成纤维细胞中 Piezo1+ 比例，healer vs nonhealer（MWU）
#   S2  非增殖细胞内 Piezo1+ vs Piezo1- 衰老打分（配对 Wilcoxon）
#   S3  非增殖成纤维细胞 arrest/SASP 打分按 condition 对比（MWU）
#   S4  CDKN2A/CDKN1A/GLB1 阳性率按 condition（MKI67-，MWU）
#   S5  SFRP1+ 比例按 condition（MKI67-，MWU）
#   S6  MKI67+ 比例按 condition（MWU，簇9 身份不参与定义）
#   S7  样本级 Spearman(PIEZO1, arrest) 于 MKI67- 细胞（符号检验）
# 统计单位 = 样本；BH 校正报告 q 值。
# 运行：python b2_03_sensitivity.py
# ============================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu, wilcoxon, spearmanr, false_discovery_control

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "b2"
OUT.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b2_03")

COND_ORDER = ["Healthy", "Diabetic_noUlcer", "DFU_healer", "DFU_nonhealer"]


def mwu_nh(df, col, group_col="condition"):
    """nonhealer vs healer Mann-Whitney（双侧）。返回 (U, p, n_h, n_nh, med_h, med_nh)。"""
    h = df.loc[df[group_col] == "DFU_healer", col].dropna()
    nh = df.loc[df[group_col] == "DFU_nonhealer", col].dropna()
    U, p = mannwhitneyu(nh, h, alternative="two-sided")
    return U, p, len(h), len(nh), float(h.median()), float(nh.median())


def main() -> None:
    fib = sc.read_h5ad(OUT / "DFU_fibroblasts_annotated.h5ad")
    log.info("Loaded fibroblasts: %d cells, %d samples", fib.n_obs, fib.obs["gsm"].nunique())

    # ---------- 增殖定义：MKI67 检出（X 为 log1p 归一化，>0 即检出） ----------
    mki = fib[:, "MKI67"].X
    mki_v = np.asarray(mki.todense()).ravel() if hasattr(mki, "todense") else np.asarray(mki).ravel()
    fib.obs["mki67_pos"] = mki_v > 0
    npz = fib.obs["mki67_pos"].mean()
    log.info("MKI67+ fibroblasts: %d (%.1f%%)", int(fib.obs["mki67_pos"].sum()), 100 * npz)

    fib.obs["prolif"] = fib.obs["mki67_pos"] | (fib.obs["fib_leiden"].astype(str) == "9")
    nonprolif = fib[~fib.obs["prolif"]].copy()
    log.info("Non-proliferating fibroblasts: %d cells", nonprolif.n_obs)

    rows = []  # 汇总表（主检验族，BH 校正）
    per_sample_frames = []

    # ---------- S1 非增殖 Piezo1+ 比例 by condition ----------
    npz_per = nonprolif.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index()
    npz_per.columns = ["gsm", "condition", "piezo1_frac_nonprolif"]
    per_sample_frames.append(npz_per)
    U, p, nh_, nnh, med_h, med_nh = mwu_nh(npz_per, "piezo1_frac_nonprolif")
    rows.append(dict(test="S1_piezo1_frac_nonprolif_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=med_h, median_nonhealer=med_nh))
    log.info("S1: nonhealer median %.3f vs healer %.3f, p=%.4f", med_nh, med_h, p)

    # 全体（含增殖）对照，验证与 b2_02 一致
    all_per = fib.obs.groupby(["gsm", "condition"])["piezo1_pos"].mean().reset_index()
    all_per.columns = ["gsm", "condition", "piezo1_frac_all"]
    per_sample_frames.append(all_per)
    U2, p2, _, _, mh2, mn2 = mwu_nh(all_per, "piezo1_frac_all")
    rows.append(dict(test="S1b_piezo1_frac_all_nonhealer_vs_healer",
                     statistic=U2, p=p2, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh2, median_nonhealer=mn2))

    # ---------- S2 非增殖内 Piezo1+ vs - 衰老打分（样本配对） ----------
    for score_col, tag in [("s_cell_cycle_arrest", "arrest"), ("s_SASP", "SASP"),
                           ("s_YAP_targets", "YAP")]:
        piv = nonprolif.obs.groupby(["gsm", "condition", "piezo1_pos"])[score_col].mean().unstack()
        piv.columns = ["neg", "pos"]
        piv = piv.dropna()
        piv["diff"] = piv["pos"] - piv["neg"]
        piv = piv.reset_index()
        piv.columns = ["gsm", "condition", f"{tag}_neg", f"{tag}_pos", f"{tag}_diff"]
        per_sample_frames.append(piv[["gsm", "condition", f"{tag}_neg", f"{tag}_pos", f"{tag}_diff"]])
        stat, pw = wilcoxon(piv[f"{tag}_pos"], piv[f"{tag}_neg"])
        rows.append(dict(test=f"S2_{tag}_pos_minus_neg_nonprolif_paired",
                         statistic=stat, p=pw, n_healer=len(piv), n_nonhealer=len(piv),
                         median_healer=float(piv.loc[piv.condition == "DFU_healer", f"{tag}_diff"].median()),
                         median_nonhealer=float(piv.loc[piv.condition == "DFU_nonhealer", f"{tag}_diff"].median())))
        # 方向一致性计数
        npos = int((piv[f"{tag}_diff"] > 0).sum())
        log.info("S2 %s: %d/%d samples pos>neg, Wilcoxon p=%.4f", tag, npos, len(piv), pw)

    # ---------- S3 非增殖 arrest/SASP by condition ----------
    m3 = nonprolif.obs.groupby(["gsm", "condition"])[["s_cell_cycle_arrest", "s_SASP"]].mean().reset_index()
    per_sample_frames.append(m3.rename(columns={"s_cell_cycle_arrest": "arrest_nonprolif",
                                                "s_SASP": "SASP_nonprolif"}))
    for col, tag in [("s_cell_cycle_arrest", "arrest"), ("s_SASP", "SASP")]:
        U, p, _, _, mh, mn = mwu_nh(m3, col)
        rows.append(dict(test=f"S3_{tag}_nonprolif_nonhealer_vs_healer",
                         statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                         median_healer=mh, median_nonhealer=mn))
        log.info("S3 %s: nonhealer %.3f vs healer %.3f, p=%.4f", tag, mn, mh, p)

    # ---------- S4 CDKN2A/CDKN1A/GLB1 阳性率 by condition（MKI67-） ----------
    for gene in ["CDKN2A", "CDKN1A", "GLB1"]:
        Xg = nonprolif[:, gene].X
        gv = np.asarray(Xg.todense()).ravel() if hasattr(Xg, "todense") else np.asarray(Xg).ravel()
        nonprolif.obs[f"{gene}_pos"] = gv > 0
        gp = nonprolif.obs.groupby(["gsm", "condition"])[f"{gene}_pos"].mean().reset_index()
        per_sample_frames.append(gp)
        U, p, _, _, mh, mn = mwu_nh(gp, f"{gene}_pos")
        rows.append(dict(test=f"S4_{gene}_posfrac_nonprolif_nonhealer_vs_healer",
                         statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                         median_healer=mh, median_nonhealer=mn))
        log.info("S4 %s: nonhealer %.3f vs healer %.3f, p=%.4f", gene, mn, mh, p)

    # ---------- S5 SFRP1+ 比例 by condition（MKI67-） ----------
    Xs = nonprolif[:, "SFRP1"].X
    sv = np.asarray(Xs.todense()).ravel() if hasattr(Xs, "todense") else np.asarray(Xs).ravel()
    nonprolif.obs["sfrp1_pos"] = sv > 0
    sp = nonprolif.obs.groupby(["gsm", "condition"])["sfrp1_pos"].mean().reset_index()
    per_sample_frames.append(sp)
    U, p, _, _, mh, mn = mwu_nh(sp, "sfrp1_pos")
    rows.append(dict(test="S5_sfrp1_posfrac_nonprolif_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S5 SFRP1+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    # ---------- S6 MKI67+ 比例 by condition（簇9 不参与定义） ----------
    mp = fib.obs.groupby(["gsm", "condition"])["mki67_pos"].mean().reset_index()
    per_sample_frames.append(mp)
    U, p, _, _, mh, mn = mwu_nh(mp, "mki67_pos")
    rows.append(dict(test="S6_mki67_posfrac_all_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S6 MKI67+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    # ---------- S7 样本级 Spearman(PIEZO1, arrest) 于 MKI67- 细胞（限 DFU 两组） ----------
    # v0.8.4 correction: the original loop walked all 33 samples (including 11 Healthy and
    # 8 Diabetic_noUlcer) while recording only n_healer=9 / n_nonhealer=5. The signed-rank
    # null is "median rho = 0" WITHIN a cohort; pooling 19 samples that carry no healing
    # outcome both dilutes the estimate and breaks homogeneity with the other 13 tests in the
    # BH family. Restricted to the 14 DFU samples here; the all-sample version is reported
    # separately in Table S4 as a descriptive row and is NOT part of the correction family.
    rhos = []
    DFU_ARMS = ("DFU_healer", "DFU_nonhealer")
    for gsm, sub in nonprolif.obs.groupby("gsm"):
        idx = sub.index
        if len(idx) < 30:
            continue
        Xi = nonprolif[idx, "PIEZO1"].X
        pz = np.asarray(Xi.todense()).ravel() if hasattr(Xi, "todense") else np.asarray(Xi).ravel()
        ar = sub["s_cell_cycle_arrest"].values
        r, _ = spearmanr(pz, ar)
        rhos.append(dict(gsm=gsm, condition=sub["condition"].iloc[0],
                         n=len(idx), spearman_piezo1_arrest=r))
    rdf_all = pd.DataFrame(rhos)                       # 33 samples, descriptive only
    rdf = rdf_all[rdf_all["condition"].isin(DFU_ARMS)].reset_index(drop=True)
    if len(rdf) != 14:
        raise SystemExit(f"S7: expected 14 DFU samples, got {len(rdf)}")
    stat, prho = wilcoxon(rdf["spearman_piezo1_arrest"])
    rows.append(dict(test="S7_spearman_piezo1_arrest_nonprolif_signedrank_vs0",
                     statistic=stat, p=prho, n_healer=int((rdf.condition == "DFU_healer").sum()),
                     n_nonhealer=int((rdf.condition == "DFU_nonhealer").sum()),
                     median_healer=float(rdf.loc[rdf.condition == "DFU_healer", "spearman_piezo1_arrest"].median()),
                     median_nonhealer=float(rdf.loc[rdf.condition == "DFU_nonhealer", "spearman_piezo1_arrest"].median())))
    log.info("S7 (DFU only, n=%d): median rho=%.3f, signed-rank p=%.4f",
             len(rdf), rdf["spearman_piezo1_arrest"].median(), prho)
    # per-sample table keeps all 33 rows so the merged table is unchanged
    per_sample_frames.append(rdf_all)
    # all-33 version: reported as a descriptive row, explicitly OUTSIDE the BH family
    stat_all, p_all = wilcoxon(rdf_all["spearman_piezo1_arrest"])
    pd.DataFrame([dict(test="S7b_spearman_all33_descriptive", statistic=stat_all, p=p_all,
                       n_samples=len(rdf_all),
                       n_healer=int((rdf_all.condition == "DFU_healer").sum()),
                       n_nonhealer=int((rdf_all.condition == "DFU_nonhealer").sum()),
                       n_other=int(len(rdf_all) - rdf_all.condition.isin(DFU_ARMS).sum()),
                       median_rho=float(rdf_all["spearman_piezo1_arrest"].median()))]
                 ).to_csv(OUT / "D2s_S7_all33_descriptive.csv", index=False, lineterminator="\n")
    log.info("S7b (all %d samples, descriptive, outside BH family): signed-rank p=%.4f",
             len(rdf_all), p_all)

    # ---------- S8 arrest 打分于 Piezo1+ 成纤维细胞（组间，b2_02 遗留检验正式化） ----------
    pp = fib[fib.obs["piezo1_pos"]].copy()
    s8 = pp.obs.groupby(["gsm", "condition"])["s_cell_cycle_arrest"].mean().reset_index()
    s8.columns = ["gsm", "condition", "arrest_in_piezo1pos"]
    per_sample_frames.append(s8)
    U, p, _, _, mh, mn = mwu_nh(s8, "arrest_in_piezo1pos")
    rows.append(dict(test="S8_arrest_in_piezo1pos_nonhealer_vs_healer",
                     statistic=U, p=p, n_healer=nh_, n_nonhealer=nnh,
                     median_healer=mh, median_nonhealer=mn))
    log.info("S8 arrest in Piezo1+: nonhealer %.3f vs healer %.3f, p=%.4f", mn, mh, p)

    # ---------- 汇总 + BH 校正 ----------
    summ = pd.DataFrame(rows)
    summ["q_BH"] = false_discovery_control(summ["p"].values, method="bh")
    summ.to_csv(OUT / "D2s_sensitivity_summary.csv", index=False, lineterminator="\n")

    # 合并 per-sample 表（以 gsm+condition 为键逐列合并）
    merged = None
    for f in per_sample_frames:
        merged = f if merged is None else merged.merge(f, on=["gsm", "condition"], how="outer")
    merged.to_csv(OUT / "D2s_per_sample_combined.csv", index=False, lineterminator="\n")

    # 条件均值速览
    view = merged.groupby("condition")[[c for c in merged.columns
                                        if c not in ("gsm", "condition")]].mean(numeric_only=True).round(3)
    view = view.reindex([c for c in COND_ORDER if c in view.index])
    view.to_csv(OUT / "D2s_condition_means.csv", lineterminator="\n")
    log.info("Condition means:\n%s", view.to_string())
    log.info("DONE b2_03 — primary gate: S1/S2/S3 with q_BH")


if __name__ == "__main__":
    main()
