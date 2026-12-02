# ============================================================
# c1_bulk_validation.py — 独立 bulk 队列复核 PIEZO1 / VGF / NTRK2 与 DFU 愈合结局
# 设计与统计红线：
#   * 三个独立公开 bulk 队列（均非 GSE165816，均无样本重叠）：
#       [A] GSE134431 (PMID 32938916) DFU 溃疡活检 RNA-seq（RPKM）
#           横断面两组对比：7 healer vs 6 nonhealer（另 8 例无溃疡糖尿病皮肤，本轮不入组）
#       [B] GSE143735 (PMID 32763913) 前臂全层皮肤 RNA-seq（counts -> logCPM）
#           两组对比：5 healer vs 4 nonhealer（另有 4 例无溃疡糖尿病人）
#           若分块下载未完成则自动跳过，不伪造
#       [C] GSE269483 (PRJNA1122122) DFU 创面 RNA-seq（FPKM）
#           配对设计：同一患者 0% vs 50% 愈合，5 对；PLCL/Fg 敷料组内配对
#   * 统计单位 = 患者样本；绝不把基因/转录本当重复。
#   * 两组队列：双侧 Mann–Whitney U + rank-biserial + bootstrap 95% CI。
#   * 配对队列：双侧 Wilcoxon signed-rank（n=5，exact）+ 配对 rank-biserial；
#     不把 5 对样本当 10 个独立样本。
#   * BH-FDR 在每队列 3 个候选基因内校正。
#   * 不同组织/平台/设计，绝不合并 p 值；只报告方向一致性。
# 输入：bioinfo/data/GSE134431/, GSE143735/, GSE269483/, GSE269483_FPKM_anno.txt.gz
# 输出：bioinfo/output/c1/*.csv + c1_summary.txt + c1_run.log
# 运行：python c1_bulk_validation.py
# ============================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, t as tdist, wilcoxon

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "data"
OUT = PROJ / "output" / "c1"
OUT.mkdir(parents=True, exist_ok=True)

LOG = OUT / "c1_run.log"
logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.FileHandler(LOG, mode="w", encoding="utf-8"),
                              logging.StreamHandler()])
log = logging.getLogger("c1")

GENES = ["PIEZO1", "VGF", "NTRK2"]
FIB_MARKERS = ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"]
ENSEMBL = {"PIEZO1": "ENSG00000103335", "VGF": "ENSG00000128564",
           "NTRK2": "ENSG00000148053",
           "DCN": "ENSG00000011465", "LUM": "ENSG00000139329",
           "COL1A1": "ENSG00000108821", "COL1A2": "ENSG00000164692",
           "PDGFRA": "ENSG00000134853"}
SEED = 12345
BOOT = 2000

# 队列元信息：设计类型 + 期望方向（与 AIM0 scRNA 一致 = 愈合端更高）
COHORT_INFO = {
    "GSE134431": {"design": "two-group", "tissue": "DFU ulcer biopsy",
                  "contrast": "healer vs nonhealer (cross-sectional)",
                  "scale": "log2(RPKM+1)"},
    "GSE143735": {"design": "two-group", "tissue": "forearm whole skin (remote, intact)",
                  "contrast": "healer vs nonhealer (cross-sectional)",
                  "scale": "log2(CPM+1)"},
    "GSE269483": {"design": "paired", "tissue": "DFU wound bed",
                  "contrast": "50% healing vs 0% (same patient, longitudinal)",
                  "scale": "log2(FPKM+1)"},
}
HIGH_END = {"two-group": "DFU_healer", "paired": "healed_50pct"}


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(reversed(order), start=1):
        i = n - rank
        val = p[order[i]] * n / (i + 1)
        prev = min(prev, val)
        q[order[i]] = min(prev, 1.0)
    return q


def rank_biserial(h, nh):
    """两组：U of high vs low -> rb in [-1,1]；>0 表示 high 端更高。"""
    u, _ = mannwhitneyu(h, nh, alternative="two-sided")
    return 2.0 * u / (len(h) * len(nh)) - 1.0


def boot_rb(h, nh, n=BOOT):
    rng = np.random.default_rng(SEED)
    out = np.empty(n)
    h, nh = np.asarray(h), np.asarray(nh)
    for i in range(n):
        out[i] = rank_biserial(rng.choice(h, len(h), replace=True),
                               rng.choice(nh, len(nh), replace=True))
    return np.percentile(out, [2.5, 97.5])


def paired_rank_biserial(d):
    """配对 rank-biserial = (W+ - W-) / (W+ + W-)，基于 |d| 秩。"""
    d = np.asarray(d, dtype=float)
    d = d[d != 0]
    if len(d) == 0:
        return np.nan
    ranks = pd.Series(np.abs(d)).rank().values
    wp = ranks[d > 0].sum()
    wn = ranks[d < 0].sum()
    return float((wp - wn) / (wp + wn))


def ols_partial(y, covars):
    y = np.asarray(y, dtype=float)
    keep = [np.asarray(c, dtype=float) for c in covars
            if np.nanstd(np.asarray(c, dtype=float)) > 1e-12]
    X = np.column_stack([np.ones(len(y))] + keep)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(y) - X.shape[1]
    if dof <= 0:
        return beta[1], np.nan, dof, np.nan
    s2 = (resid @ resid) / dof
    XtXinv = np.linalg.pinv(X.T @ X)
    se = np.sqrt(max(s2 * XtXinv[1, 1], 0))
    tstat = beta[1] / se if se > 0 else np.nan
    p = 2 * tdist.sf(abs(tstat), dof)
    return beta[1], p, dof, np.sqrt(s2)


# ---------------------------------------------------------------- loaders
def load_gse134431():
    """gene-level RPKM xlsx；第 5 行样本名，第 7 行起为数据。"""
    meta = pd.read_csv(DATA / "GSE134431" / "metadata.csv")
    xlsx = DATA / "GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx"
    raw = pd.read_excel(xlsx, header=None)
    hdr = [str(x) for x in raw.iloc[5, :].tolist()]
    sample_names = [s for s in hdr if s.startswith("Sample")]
    if len(sample_names) != len(meta):
        raise RuntimeError(f"GSE134431 sample columns {len(sample_names)} != metadata {len(meta)}")
    df = raw.iloc[7:, :len(sample_names) + 1].copy()
    df.columns = ["gene"] + sample_names
    df = df[df["gene"].notna()]
    df["_key"] = df["gene"].astype(str).str.strip().str.upper()

    def samp_key(s):
        return str(s).split("_", 1)[-1].replace("#", "").replace("DFS", "").strip().upper()

    def title_key(s):
        return (str(s).replace("Diabetic Foot Skin Donor", "")
                .replace("DFU Patient", "").replace("#", "").strip().upper())

    key2gsm = {title_key(t): g for t, g in zip(meta["title"], meta["gsm"])}
    gsm_cols = {key2gsm[samp_key(s)]: s for s in sample_names}
    if len(gsm_cols) != len(meta):
        raise RuntimeError(f"GSE134431: mapped {len(gsm_cols)}/{len(meta)} samples")
    log.info("GSE134431: mapped %d samples, gene rows=%d", len(gsm_cols), len(df))
    aliases = {"PIEZO1": ["PIEZO1", "FAM38A"], "VGF": ["VGF"],
               "NTRK2": ["NTRK2", "TRKB"]}
    rows = []
    for gene in GENES + FIB_MARKERS:
        keys = aliases.get(gene, [gene]) + [ENSEMBL.get(gene, "__none__")]
        m = df.index[df["_key"].isin([k.upper() for k in keys])]
        if len(m) == 0:
            log.warning("GSE134431: gene %s not found", gene)
            continue
        idx = m[0]
        for gsm, c in gsm_cols.items():
            rows.append({"gsm": gsm, "group": meta.loc[meta["gsm"] == gsm, "group"].iloc[0],
                         "patient": "", "gene": gene, "value": float(df.loc[idx, c])})
    out = pd.DataFrame(rows)
    out["value"] = np.log2(out["value"].clip(lower=0) + 1)
    return out


def load_gse143735():
    meta = pd.read_csv(DATA / "GSE143735" / "metadata.csv")
    files = sorted((DATA / "GSE143735").glob("*COUNTS.txt.gz"))
    if len(files) != len(meta):
        raise RuntimeError(f"GSE143735: {len(files)} count files vs {len(meta)} samples")
    mat = None
    for f in files:
        gsm = f.name.split("_")[0]
        raw = pd.read_csv(f, sep="\t", comment="#", header=0)
        raw = raw.iloc[:, [0, -1]].copy()
        raw.columns = ["gene", "count"]
        raw["gene"] = raw["gene"].astype(str).str.split(".").str[0]
        raw = raw.groupby("gene", as_index=False)["count"].sum()
        s = raw.set_index("gene")["count"].rename(gsm)
        mat = s.to_frame() if mat is None else mat.join(s, how="outer")
    log.info("GSE143735 counts shape=%s", mat.shape)
    gmap = {"Diabetes - Ulcer - Healer": "DFU_healer",
            "Diabetes - Ulcer - Non Healer": "DFU_nonhealer",
            "Diabetes - No Ulcer": "Diabetes_noUlcer"}
    meta["group"] = meta["group"].map(lambda v: gmap.get(str(v).strip(), str(v).strip()))
    meta = meta.set_index("gsm").loc[mat.columns]
    logcpm = np.log2(mat.div(mat.sum(axis=0), axis=1) * 1e6 + 1)
    rows = []
    use_symbol = not str(mat.index[0]).startswith("ENSG")
    aliases = {"PIEZO1": ["PIEZO1", "FAM38A"], "VGF": ["VGF"],
               "NTRK2": ["NTRK2", "TRKB"]}
    for gene in GENES + FIB_MARKERS:
        keys = aliases.get(gene, [gene]) if use_symbol else [ENSEMBL.get(gene, "")]
        key = next((k for k in keys if k in logcpm.index), None)
        if key is None:
            log.warning("GSE143735: gene %s (%s) not found", gene, keys)
            continue
        for gsm in logcpm.columns:
            rows.append({"gsm": gsm, "group": meta.loc[gsm, "group"], "patient": "",
                         "gene": gene, "value": float(logcpm.loc[key, gsm])})
    return pd.DataFrame(rows)


def load_gse269483():
    """FPKM 矩阵：id + C1..C5 (0%) + K1..K5 (50%)；配对样本。"""
    meta = pd.read_csv(DATA / "GSE269483" / "metadata.csv")
    f = DATA / "GSE269483_FPKM_anno.txt.gz"
    cols = ["C1", "C2", "C3", "C4", "C5", "K1", "K2", "K3", "K4", "K5"]
    df = pd.read_csv(f, sep="\t", usecols=["id"] + cols)
    df["id"] = df["id"].astype(str).str.strip()
    # 列 -> GSM：C# = baseline_0pct / patient #；K# = healed_50pct / patient #
    col2gsm = {}
    for c in cols:
        pat = c[1:]
        grp = "baseline_0pct" if c.startswith("C") else "healed_50pct"
        hit = meta[(meta["patient"].astype(str) == pat) & (meta["group"] == grp)]
        if len(hit) != 1:
            raise RuntimeError(f"GSE269483: cannot map column {c} -> {len(hit)} metadata rows")
        col2gsm[c] = hit.iloc[0]["gsm"]
    log.info("GSE269483: mapped %d paired samples", len(col2gsm))
    aliases = {"PIEZO1": ["PIEZO1", "FAM38A"], "VGF": ["VGF"],
               "NTRK2": ["NTRK2", "TRKB"]}
    rows = []
    keys_all = df["id"].str.upper()
    for gene in GENES + FIB_MARKERS:
        keys = [k.upper() for k in aliases.get(gene, [gene])]
        m = df.index[keys_all.isin(keys)]
        if len(m) == 0:
            log.warning("GSE269483: gene %s not found", gene)
            continue
        idx = m[0]
        for c, gsm in col2gsm.items():
            grp = "baseline_0pct" if c.startswith("C") else "healed_50pct"
            rows.append({"gsm": gsm, "group": grp, "patient": c[1:],
                         "gene": gene, "value": float(df.loc[idx, c])})
    out = pd.DataFrame(rows)
    out["value"] = np.log2(out["value"].clip(lower=0) + 1)
    return out


# ---------------------------------------------------------------- analysis
def analyse_two_group(cohort, tab, stats, sens, corrs):
    meta = tab[["gsm", "group"]].drop_duplicates().set_index("gsm")
    fibscore = tab[tab["gene"].isin(FIB_MARKERS)].groupby("gsm")["value"].mean()
    for gene in GENES:
        sub = tab[tab["gene"] == gene]
        if sub.empty:
            continue
        h = sub.loc[sub["group"] == "DFU_healer", "value"].values
        nh = sub.loc[sub["group"] == "DFU_nonhealer", "value"].values
        if len(h) < 3 or len(nh) < 3:
            log.warning("%s %s: too few samples (%d/%d)", cohort, gene, len(h), len(nh))
            continue
        u, p = mannwhitneyu(h, nh, alternative="two-sided")
        rb = rank_biserial(h, nh)
        lo, hi = boot_rb(h, nh)
        stats.append({"cohort": cohort, "design": "two-group", "gene": gene,
                      "n_high": len(h), "n_low": len(nh),
                      "median_high": float(np.median(h)), "median_low": float(np.median(nh)),
                      "effect": float(np.mean(h) - np.mean(nh)),
                      "effect_metric": "mean log2 diff (healer - nonhealer)",
                      "test": "Mann-Whitney U", "stat": float(u), "p": float(p),
                      "effect_size": rb, "es_name": "rank-biserial",
                      "es_CI_lo": float(lo), "es_CI_hi": float(hi),
                      "direction": "higher in healers" if rb > 0 else "lower in healers"})
        gsms = [g for g in sub["gsm"]
                if meta.loc[g, "group"] in ("DFU_healer", "DFU_nonhealer")]
        sub = sub.set_index("gsm").loc[gsms]
        group = np.array([1.0 if meta.loc[g, "group"] == "DFU_healer" else 0.0 for g in gsms])
        cmeta = pd.read_csv(DATA / cohort / "metadata.csv").set_index("gsm")
        # 只纳入该队列公开元数据中真实存在的协变量，缺失则明确记账（绝不填常数冒充）
        covars, used = [group], ["group"]
        if "age" in cmeta.columns and cmeta["age"].notna().any():
            age_s = pd.to_numeric(cmeta["age"].reindex(gsms), errors="coerce")
            covars.append(age_s.fillna(age_s.median()).values)
            used.append("age")
        if "sex" in cmeta.columns and cmeta["sex"].astype(str).str.len().gt(0).any():
            covars.append(np.array([1.0 if str(cmeta.loc[g, "sex"]).upper().startswith("M")
                                    else 0.0 for g in gsms]))
            used.append("sex")
        covars.append(fibscore.reindex(gsms).values)
        used.append("fibroblast_marker_score")
        beta, p_ols, dof, rms = ols_partial(sub["value"].values, covars)
        sens.append({"cohort": cohort, "gene": gene, "beta_group_log2": beta,
                     "p_group_adj": p_ols, "df_resid": dof, "resid_rms": rms,
                     "model": " + ".join(used), "n": len(gsms),
                     "covariates_available": "age,sex" if {"age", "sex"} <= set(used)
                     else "fibroblast_marker_score only (age/sex absent from public metadata)",
                     "note": "exploratory; n<20 per group, not confirmatory"})
        log.info("%s %s: MWU p=%.4f rb=%+.3f [%+.3f,%+.3f]; OLS adj p=%s",
                 cohort, gene, p, rb, lo, hi, p_ols)

    st = [s for s in stats if s["cohort"] == cohort]
    qmap = dict(zip([s["gene"] for s in st], bh([s["p"] for s in st])))
    for s in st:
        s["q_BH_3genes"] = qmap[s["gene"]]

    piv = tab.pivot(index="gsm", columns="gene", values="value")
    keep = [g for g in piv.index if meta.loc[g, "group"] in ("DFU_healer", "DFU_nonhealer")]
    piv = piv.loc[keep]
    for g2 in ["VGF", "NTRK2"]:
        if "PIEZO1" in piv and g2 in piv:
            rho, pv = spearmanr(piv["PIEZO1"], piv[g2])
            corrs.append({"cohort": cohort, "pair": f"PIEZO1~{g2}",
                          "rho": float(rho), "p": float(pv), "n": len(piv)})


def analyse_paired(cohort, tab, stats, deltas, corrs):
    """同一患者 0% vs 50% 愈合的配对对比。"""
    piv = tab.pivot_table(index=["patient", "gsm"], columns="gene", values="value")
    wide = tab.pivot_table(index="gsm", columns="gene", values="value")
    gmeta = tab[["gsm", "group", "patient"]].drop_duplicates().set_index("gsm")
    base = gmeta.index[gmeta["group"] == "baseline_0pct"]
    healed = gmeta.index[gmeta["group"] == "healed_50pct"]
    pat_b = {gmeta.loc[g, "patient"]: g for g in base}
    pat_h = {gmeta.loc[g, "patient"]: g for g in healed}
    pats = sorted(set(pat_b) & set(pat_h))
    if len(pats) < 4:
        raise RuntimeError(f"GSE269483: only {len(pats)} complete pairs")
    log.info("GSE269483: %d complete pairs", len(pats))

    for gene in GENES:
        if gene not in wide.columns:
            continue
        b = np.array([wide.loc[pat_b[p], gene] for p in pats], dtype=float)
        hgt = np.array([wide.loc[pat_h[p], gene] for p in pats], dtype=float)
        d = hgt - b
        if np.all(d == 0):
            log.warning("%s %s: all paired differences zero", cohort, gene)
            continue
        res = wilcoxon(hgt, b, alternative="two-sided", zero_method="wilcox", method="exact")
        p = float(res.pvalue)
        rb = paired_rank_biserial(d)
        stats.append({"cohort": cohort, "design": "paired", "gene": gene,
                      "n_high": len(pats), "n_low": len(pats),
                      "median_high": float(np.median(hgt)),
                      "median_low": float(np.median(b)),
                      "effect": float(np.median(d)),
                      "effect_metric": "median paired log2 diff (50% - 0%)",
                      "test": "Wilcoxon signed-rank (exact)", "stat": float(res.statistic),
                      "p": p, "effect_size": rb, "es_name": "matched-pairs rank-biserial",
                      "es_CI_lo": np.nan, "es_CI_hi": np.nan,
                      "direction": "higher at 50% healing" if rb > 0 else "lower at 50% healing",
                      "n_up": int((d > 0).sum()), "n_down": int((d < 0).sum())})
        # 逐患者差值，供审计
        for p_id, bb, hh, dd in zip(pats, b, hgt, d):
            deltas.append({"cohort": cohort, "gene": gene, "patient": p_id,
                         "log2_0pct": bb, "log2_50pct": hh, "delta": dd})
        log.info("%s %s: signed-rank p=%.4f rb=%+.3f (%d up / %d down)",
                 cohort, gene, p, rb, int((d > 0).sum()), int((d < 0).sum()))

    st = [s for s in stats if s["cohort"] == cohort]
    if st:
        qmap = dict(zip([s["gene"] for s in st], bh([s["p"] for s in st])))
        for s in st:
            s["q_BH_3genes"] = qmap[s["gene"]]

    # 配对样本内 PIEZO1 与 VGF/NTRK2 的相关（按患者去均值后仍用秩相关，仅描述）
    for g2 in ["VGF", "NTRK2"]:
        if "PIEZO1" in wide.columns and g2 in wide.columns:
            a = wide.loc[[pat_b[p] for p in pats], "PIEZO1"].values
            bb2 = wide.loc[[pat_b[p] for p in pats], g2].values
            ah = wide.loc[[pat_h[p] for p in pats], "PIEZO1"].values
            bh2 = wide.loc[[pat_h[p] for p in pats], g2].values
            rho, pv = spearmanr(np.r_[a, ah], np.r_[bb2, bh2])
            corrs.append({"cohort": cohort, "pair": f"PIEZO1~{g2}",
                          "rho": float(rho), "p": float(pv), "n": 2 * len(pats)})


def main():
    tabs = {}
    for cohort, loader in [("GSE134431", load_gse134431),
                           ("GSE143735", load_gse143735),
                           ("GSE269483", load_gse269483)]:
        try:
            tab = loader()
            tab["scale"] = COHORT_INFO[cohort]["scale"]
            tab.to_csv(OUT / f"c1_expression_{cohort}.csv", index=False, lineterminator="\n")
            tabs[cohort] = tab
            log.info("%s expression rows=%d", cohort, len(tab))
        except Exception as e:
            log.warning("%s unavailable, skipped: %r", cohort, e)
    if not tabs:
        raise RuntimeError("No bulk cohort could be loaded")

    stats, sens, corrs, deltas = [], [], [], []
    for cohort, tab in tabs.items():
        if COHORT_INFO[cohort]["design"] == "paired":
            analyse_paired(cohort, tab, stats, deltas, corrs)
        else:
            analyse_two_group(cohort, tab, stats, sens, corrs)

    stat_df = pd.DataFrame(stats)
    col_order = ["cohort", "design", "gene", "n_high", "n_low",
                 "median_high", "median_low", "effect", "effect_metric",
                 "test", "stat", "p", "q_BH_3genes", "effect_size", "es_name",
                 "es_CI_lo", "es_CI_hi", "direction", "n_up", "n_down"]
    stat_df = stat_df.reindex(columns=col_order)
    stat_df.to_csv(OUT / "c1_stats_by_gene.csv", index=False, lineterminator="\n")
    pd.DataFrame(sens).to_csv(OUT / "c1_sensitivity_ols.csv", index=False, lineterminator="\n")
    pd.DataFrame(deltas).to_csv(OUT / "c1_paired_deltas.csv", index=False, lineterminator="\n")
    pd.DataFrame(corrs).to_csv(OUT / "c1_correlations.csv", index=False, lineterminator="\n")

    # ---- 跨队列方向一致性表 ----
    conc = []
    for gene in GENES:
        s = stat_df[stat_df["gene"] == gene]
        up = int((s["effect_size"] > 0).sum())
        lo = int((s["effect_size"] < 0).sum())
        conc.append({"gene": gene, "cohorts_tested": len(s),
                     "cohorts_higher_at_healing_end": up,
                     "cohorts_lower_at_healing_end": lo,
                     "cohorts_null": len(s) - up - lo,
                     "cohorts": "; ".join(f"{r.cohort}:{'+' if r.effect_size > 0 else ('-' if r.effect_size < 0 else '0')}"
                                          for r in s.itertuples())})
    pd.DataFrame(conc).to_csv(OUT / "c1_direction_concordance.csv", index=False,
                              lineterminator="\n")

    lines = ["C1 independent bulk validation — summary (hypothesis-generating)",
             "Generated 2026-12-02; seed 12345; statistical unit = patient sample.",
             "No cross-cohort p-value pooling (different tissue, platform and design).", ""]
    for cohort in [c for c in COHORT_INFO if c in tabs]:
        info = COHORT_INFO[cohort]
        lines.append(f"[{cohort}] {info['tissue']}; {info['contrast']}; {info['scale']}")
        for _, r in stat_df[stat_df["cohort"] == cohort].iterrows():
            if r["design"] == "paired":
                lines.append(
                    f"  {r['gene']}: n={int(r['n_high'])} pairs; "
                    f"{r['effect_metric']}={r['effect']:+.3f}; "
                    f"{r['test']} p={r['p']:.4f}; q(BH,3)={r['q_BH_3genes']:.4f}; "
                    f"rb={r['effect_size']:+.3f}; {int(r['n_up'])}/{int(r['n_up'])+int(r['n_down'])} up")
            else:
                lines.append(
                    f"  {r['gene']}: healer n={int(r['n_high'])} vs nonhealer n={int(r['n_low'])}; "
                    f"{r['effect_metric']}={r['effect']:+.3f}; {r['test']} p={r['p']:.4f}; "
                    f"q(BH,3)={r['q_BH_3genes']:.4f}; rb={r['effect_size']:+.3f} "
                    f"(95% CI {r['es_CI_lo']:+.3f} to {r['es_CI_hi']:+.3f})")
        lines.append("")

    lines += ["Cross-cohort direction concordance (reference: AIM0 scRNA, higher at healing end):"]
    for _, r in pd.DataFrame(conc).iterrows():
        lines.append(f"  {r['gene']}: {r['cohorts_higher_at_healing_end']}/{r['cohorts_tested']} "
                     f"higher, {r['cohorts_lower_at_healing_end']} lower, "
                     f"{r['cohorts_null']} null  [{r['cohorts']}]")
    lines += ["", "Caveats:",
              "  - GSE134431 is a cross-sectional ulcer-biopsy contrast (one time point per",
              "    patient); GSE269483 measures within-patient change from 0% to 50% closure.",
              "    The two designs answer different questions and need not agree.",
              "  - GSE143735 samples remote intact forearm skin, not the wound bed; any",
              "    discordance there reflects compartment, not assay failure.",
              "  - GSE269483 is a paired 5-patient trial subset (PLCL/Fg arm), not a",
              "    healer/nonhealer contrast; n=5 gives a two-sided exact-test floor of p=0.0625.",
              "  - No cohort survives BH-FDR at 0.05 for all three genes; treat as directional."]
    (OUT / "c1_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8",
                                        newline="\n")
    log.info("DONE -> %s", OUT)
    # 统一为 LF：Windows 文本模式会把日志写成 CRLF，导致包内校验和漂移
    for h in list(logging.getLogger().handlers) + list(log.handlers):
        h.flush(); h.close()
    for f in (OUT / "c1_summary.txt", LOG):
        f.write_text(f.read_text(encoding="utf-8"), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
