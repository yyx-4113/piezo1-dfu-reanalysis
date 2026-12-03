# ============================================================
# g3_01_covariates.py — G3：供体协变量核查 + 样本独立性复核
# 来源：Theocharidis et al. 2022 Nat Commun（PMID 35013299）
#       Supplementary Dataset 4（clinical details，含
#       "Foot Skin (sample ID in GSE165816)" 列）。
#   归档：bioinfo/data/GSE165816_supplementary_dataset4_clinical.xlsx
#   sha256 = f40c571ab82aa6f5ff57a24fd9508b1506407f58313524b5aa6815e113e57584
# 内容：
#   T1 样本 → 临床协变量映射（解析 "Yes (G4 & G23)" 多 ID）
#   T2 协变量在 healer vs nonhealer 的平衡性（9H/5NH 样本级）
#   T3 协变量与 arrest/SASP 分数的 Spearman（n=14，秩）
#   T4 患者级聚合复算 S3：同一患者的多个足部样本取均值后
#      7H vs 4NH 精确 MWU（独立性修正后的主发现稳健性）
#   T5 **独立性审计**：对照稿件 v0.8.4 审计注的"各为不同患者"
#      结论，输出临床表证据行
# 运行：python g3_01_covariates.py
# ============================================================

import logging
import os
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "g3"
OUT.mkdir(parents=True, exist_ok=True)
B2 = PROJ / "output" / "b2"
CLIN = PROJ / "data" / "GSE165816_supplementary_dataset4_clinical.xlsx"

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.StreamHandler(),
                              logging.FileHandler(OUT / "g3_run.log", mode="w",
                                                  encoding="utf-8")])
log = logging.getLogger("g3_01")


def force_lf(path: Path) -> None:
    p = Path(path)
    if p.exists():
        p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))


def num(x):
    """'-' / '' -> NaN；其余转 float。"""
    try:
        v = float(str(x).strip())
        return v if np.isfinite(v) else np.nan
    except (ValueError, TypeError):
        return np.nan


def main() -> None:
    # ---------- T1 解析临床表 ----------
    wb = openpyxl.load_workbook(CLIN, read_only=True)
    ws = wb["Sheet1"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    hdr = rows[0]
    dfc = pd.DataFrame(rows[1:], columns=hdr)
    gcol = [c for c in dfc.columns if str(c).startswith("Foot Skin")][0]
    recs = []
    for row_idx, r in dfc.iterrows():
        ids = re.findall(r"G\d+(?![A-Za-z])", str(r[gcol]))  # 排除 G2A 类后缀
        for sid in ids:
            recs.append(dict(sample=sid, group_clin=str(r["Group"]),
                             age=num(r["Age (years)"]), sex=str(r["Sex"]),
                             bmi=num(r["BMI (kg/m²)"]),
                             hba1c=num(r["Hemoglobin A1c (%)"]),
                             wound_area=num(r["Wound Surface Area (cm²)"]),
                             dm_duration=num(r["DM Duration (years)"]),
                             patient_row=row_idx))
    clin = pd.DataFrame(recs)
    clin["patient_id"] = clin["patient_row"]  # 同一临床表行 = 同一患者
    log.info("Clinical table: %d foot samples mapped across %d patients",
             len(clin), clin["patient_id"].nunique())

    # ---------- 与 per-sample 合并 ----------
    ps = pd.read_csv(B2 / "D2s_per_sample_combined.csv")
    dfu = ps[ps.condition.isin(["DFU_healer", "DFU_nonhealer"])].copy()
    dfu["gsm_label"] = dfu["gsm"].str.replace("GSM\\d+_", "", regex=True)
    # GEO 样本标签 G# 出现在 series title；fib h5ad 的 gsm 列是 GSM 编号，
    # 映射用 GEO 标题的 G# 顺序。从 clinical 的 sample id 直接对 G#。
    # fib h5ad 的 obs["gsm"] 形如 GSM5050523；需 G# <-> GSM 映射：
    # 从 b2 的 D2s_per_sample_combined.csv 无 G# 标签 → 用 h5ad 样本序无法直接得。
    # 这里改用 series matrix 的标题映射（下载自 GEO，随脚本外置缓存）。
    srs = pd.read_csv(PROJ / "data" / "GSE165816_gsm_to_gtitle.csv")
    # 列: gsm, title （由 g3_00_fetch_title_map.py 生成）
    srs["glabel"] = srs["title"].str.extract(r"\b(G\d+[A-Z]?)\b", expand=False)
    if srs["glabel"].isna().any():
        bad = srs.loc[srs["glabel"].isna(), "title"].tolist()
        log.warning("samples without G# label: %s", bad)
    merge = dfu.merge(srs[["gsm", "glabel"]], on="gsm", how="left")
    merge = merge.merge(clin, left_on="glabel", right_on="sample", how="left",
                        suffixes=("", "_clin"))
    if merge["patient_id"].isna().any():
        bad = merge.loc[merge["patient_id"].isna(), ["gsm", "glabel"]].to_dict("records")
        raise SystemExit(f"unmapped samples: {bad}")
    if not merge["gsm"].is_unique:
        dup = merge[merge["gsm"].duplicated(keep=False)][["gsm", "glabel", "group_clin"]]
        raise SystemExit(f"ambiguous clinical mapping:\n{dup}")
    mapped = merge["group_clin"].map({"DFU-H": "DFU_healer", "DFU-NH": "DFU_nonhealer"})
    if not (mapped == merge["condition"]).all():
        bad = merge.loc[mapped != merge["condition"], ["gsm", "condition", "group_clin"]]
        raise SystemExit(f"GEO condition vs clinical group mismatch:\n{bad}")
    log.info("GEO condition == clinical group for all 14 samples: PASS")
    merge.to_csv(OUT / "g3_sample_covariates.csv", index=False, lineterminator="\n")
    log.info("Merged table:\n%s", merge[["gsm", "glabel", "condition", "group_clin",
                                          "age", "sex", "hba1c", "wound_area",
                                          "dm_duration", "patient_id",
                                          "arrest_nonprolif"]].to_string(index=False))

    # ---------- T5 独立性审计 ----------
    dup = (merge.groupby("patient_id")["gsm"].count() > 1)
    dup_ids = dup[dup].index.tolist()
    audit_rows = []
    for pid in dup_ids:
        sub = merge[merge.patient_id == pid]
        audit_rows.append(dict(patient_id=pid, n_foot_samples=len(sub),
                               gsm=";".join(sub["gsm"]),
                               conditions=";".join(sub["condition"]),
                               clinical_group=sub["group_clin"].iloc[0]))
    aud = pd.DataFrame(audit_rows)
    aud.to_csv(OUT / "g3_independence_audit.csv", index=False, lineterminator="\n")
    log.info("Same-patient duplicates:\n%s",
             aud.to_string(index=False) if len(aud) else "(none)")

    # ---------- T2 协变量平衡性（样本级） ----------
    bal_rows = []
    for cov in ["age", "bmi", "hba1c", "wound_area", "dm_duration"]:
        h = merge.loc[merge.condition == "DFU_healer", cov].dropna()
        nh = merge.loc[merge.condition == "DFU_nonhealer", cov].dropna()
        if len(h) < 3 or len(nh) < 3:
            bal_rows.append(dict(covariate=cov, n_healer=len(h), n_nonhealer=len(nh),
                                 median_healer=np.nan, median_nonhealer=np.nan,
                                 p=np.nan, note="too few non-missing values"))
            continue
        _, p = mannwhitneyu(nh, h, alternative="two-sided")
        bal_rows.append(dict(covariate=cov, n_healer=len(h), n_nonhealer=len(nh),
                             median_healer=float(h.median()),
                             median_nonhealer=float(nh.median()),
                             p=float(p), note=""))
    # 性别（分类）
    ctab = pd.crosstab(merge["condition"], merge["sex"])
    bal_rows.append(dict(covariate="sex", n_healer=int(ctab.loc["DFU_healer"].sum()),
                         n_nonhealer=int(ctab.loc["DFU_nonhealer"].sum()),
                         median_healer=np.nan, median_nonhealer=np.nan, p=np.nan,
                         note=ctab.to_dict()))
    bal = pd.DataFrame(bal_rows)
    bal.to_csv(OUT / "g3_covariate_balance.csv", index=False, lineterminator="\n")
    log.info("Balance:\n%s", bal.to_string(index=False))

    # ---------- T3 协变量 × 分数 Spearman ----------
    corr_rows = []
    for cov in ["age", "bmi", "hba1c", "wound_area", "dm_duration"]:
        for score in ["arrest_nonprolif", "SASP_nonprolif"]:
            sub = merge[[cov, score]].dropna()
            if len(sub) < 8:
                continue
            r, p = spearmanr(sub[cov], sub[score])
            corr_rows.append(dict(covariate=cov, score=score, n=len(sub),
                                  spearman_r=float(r), p=float(p)))
    cr = pd.DataFrame(corr_rows)
    cr.to_csv(OUT / "g3_covariate_score_spearman.csv", index=False, lineterminator="\n")
    log.info("Spearman covariate x score:\n%s", cr.to_string(index=False))

    # ---------- T4 患者级聚合复算 S3 ----------
    pat = (merge.groupby(["patient_id", "condition"])
           .agg(arrest=("arrest_nonprolif", "mean"),
                sasp=("SASP_nonprolif", "mean"),
                n_samples=("gsm", "count")).reset_index())
    pat.to_csv(OUT / "g3_patient_level_scores.csv", index=False, lineterminator="\n")
    pat_rows = []
    for score_col in ["arrest", "sasp"]:
        h = pat.loc[pat.condition == "DFU_healer", score_col].to_numpy()
        nh = pat.loc[pat.condition == "DFU_nonhealer", score_col].to_numpy()
        n_h, n_nh = len(h), len(nh)
        u, p = mannwhitneyu(nh, h, alternative="two-sided")
        rb = 2 * (n_h * n_nh - u) / (n_h * n_nh) - 1
        # 最小可达 p（完全分离）
        from math import comb
        minp = 2 / comb(n_h + n_nh, n_nh)
        pat_rows.append(dict(endpoint=score_col, n_healer_patients=n_h,
                             n_nonhealer_patients=n_nh, U_nh=float(u), p=float(p),
                             rb=float(rb), min_p_possible=minp,
                             mean_healer=float(h.mean()),
                             mean_nonhealer=float(nh.mean())))
        log.info("T4 patient-level %s: %dH vs %dNH, U=%.1f, p=%.4f, rb=%.3f, "
                 "min p=%.4f", score_col, n_h, n_nh, u, p, rb, minp)
    pt = pd.DataFrame(pat_rows)
    pt.to_csv(OUT / "g3_patient_level_tests.csv", index=False, lineterminator="\n")

    # ---------- 摘要 ----------
    with open(OUT / "g3_summary.txt", "w", newline="\n") as f:
        f.write("G3 — donor covariates & sample independence (GSE165816)\n")
        f.write("source: Supplementary Dataset 4 (clinical details), Nat Commun 2022\n")
        f.write("  PMID 35013299; archived xlsx sha256 f40c571a...37584\n")
        f.write("=" * 72 + "\n\n")
        f.write("T5 INDEPENDENCE AUDIT — same-patient duplicate FOOT samples:\n")
        f.write(aud.to_string(index=False) + "\n")
        f.write("  -> The v0.8.4 audit-note claim '9 heal and 5 non-heal samples are\n")
        f.write("     all distinct patients' is CONTRADICTED by the authors' own\n")
        f.write("     clinical table (see rows above). Consequence: patient-level\n")
        f.write("     inference uses the T4 aggregation.\n\n")
        f.write("T4 PATIENT-LEVEL REANALYSIS of the primary S3 endpoint:\n")
        f.write(pt.to_string(index=False) + "\n\n")
        f.write("T2 covariate balance (healer vs nonhealer, samples):\n")
        f.write(bal.to_string(index=False) + "\n\n")
        f.write("T3 Spearman(covariate, score):\n")
        f.write(cr.to_string(index=False) + "\n")
    force_lf(OUT / "g3_summary.txt")
    for f_ in ["g3_sample_covariates.csv", "g3_independence_audit.csv",
               "g3_covariate_balance.csv", "g3_covariate_score_spearman.csv",
               "g3_patient_level_scores.csv", "g3_patient_level_tests.csv",
               "g3_run.log"]:
        force_lf(OUT / f_)
    log.info("DONE g3_01")


if __name__ == "__main__":
    main()
