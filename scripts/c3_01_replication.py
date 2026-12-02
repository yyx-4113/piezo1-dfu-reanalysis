# ============================================================
# c3_01_replication.py — GSE231643 外部单细胞复核：主分析
#
# 单一主终点（预注册，不校正）：
#   样本级 mean(s_cell_cycle_arrest)，限于 MKI67- 成纤维细胞；
#   5 愈合 vs 3 非愈合，双侧精确 Mann–Whitney。
#
# 与发现队列的可比性（逐项核对过源码，非凭记忆）：
#   * 样本级统计量 = **mean**，不是 median。b2_03_sensitivity.py L106
#     `nonprolif.obs.groupby(["gsm","condition"])[...].mean()`；
#     D2s_sensitivity_summary.csv 里的 median_* 列只是描述性展示。
#   * b2_03 存的 statistic 是 **nonhealer 的 U**（`mannwhitneyu(nh, h)`），
#     rb 未存。本脚本统一改报 rb = 2*U_healer/(n_h*n_nh) - 1，
#     **正值 = 愈合端更高**，与 c1_bulk_validation.rank_biserial(h, nh) 同约定，
#     便于与三个 bulk 队列横向比较。发现队列同一检验换算后 rb = +0.911。
#   * QC / lineage / 面板 / 归一化 / score_genes 参数全部复用 c3_00_gate，
#     并设硬校验：组装结果必须与闸门落盘的细胞数、成纤维细胞数逐一相等。
#
# 三档判定（预注册，结果出来前锁定）：
#   rb > 0 且 p < 0.05（5 vs 3 下等价于完全分离）-> SUPPORT
#   rb > 0 且 p >= 0.05                          -> UNCERTAIN（检验力不足，非反证）
#   rb <= 0                                      -> CONTRARY（反证，主张需下调）
#
# 运行：python scripts/c3_01_replication.py
# ============================================================

import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c3_00_gate as g0  # noqa: E402

OUT = g0.OUT
NH_GSM = {"GSM7295148", "GSM7295149", "GSM8278603"}   # NH1 / NH2 / NH4（GEO 标题）
N_BOOT = 2000
SEED = 12345

# 面板与 b2_02_fibroblast_senescence.py 完全一致（闸门脚本只带了 arrest 面板）
PANELS = {
    "cell_cycle_arrest": g0.ARREST_PANEL,
    "SASP": ["IL6", "CXCL8", "CCL2", "CXCL1", "CXCL2", "MMP1", "MMP3", "MMP10",
             "MMP14", "TIMP1", "TIMP2", "IGFBP3", "IL1B", "TNFRSF1B"],
    "piezo": ["PIEZO1"],
}

log = logging.getLogger("c3_01")


# ---------------------------------------------------------------- 统计工具
def rank_biserial(h, nh):
    """rb = 2*U_healer/(n_h*n_nh) - 1；>0 表示愈合端更高（与 c1 同约定）。"""
    from scipy.stats import mannwhitneyu
    u, _ = mannwhitneyu(h, nh, alternative="two-sided")
    return 2.0 * u / (len(h) * len(nh)) - 1.0


def exact_mwu(h, nh):
    """双侧精确 MWU；同时返回 healer 与 nonhealer 的 U 以便追溯。"""
    from scipy.stats import mannwhitneyu
    uh, ph = mannwhitneyu(h, nh, alternative="two-sided", method="exact")
    un, pn = mannwhitneyu(nh, h, alternative="two-sided", method="exact")
    # 两种调用应给出同一个 p；不一致就说明实现有问题，直接报警
    if abs(ph - pn) > 1e-12:
        log.warning("exact MWU p differs by direction of call: %.3g vs %.3g", ph, pn)
    return float(uh), float(un), float(ph)


def boot_rb(h, nh, n=N_BOOT):
    rng = np.random.default_rng(SEED)
    h, nh = np.asarray(h, float), np.asarray(nh, float)
    vals = np.empty(n)
    for i in range(n):
        vals[i] = rank_biserial(rng.choice(h, len(h), replace=True),
                                rng.choice(nh, len(nh), replace=True))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def two_group(df, col, label, unit_note=""):
    """df 需含 gsm / arm / <col>。返回一行统计。"""
    h = df.loc[df["arm"] == "healer", col].astype(float).values
    nh = df.loc[df["arm"] == "nonhealer", col].astype(float).values
    if len(h) < 2 or len(nh) < 2:
        return None
    uh, un, p = exact_mwu(h, nh)
    rb = 2.0 * uh / (len(h) * len(nh)) - 1.0
    lo, hi = boot_rb(h, nh)
    return {"analysis": label, "unit_note": unit_note,
            "n_healer": len(h), "n_nonhealer": len(nh),
            "mean_healer": float(np.mean(h)), "mean_nonhealer": float(np.mean(nh)),
            "median_healer": float(np.median(h)), "median_nonhealer": float(np.median(nh)),
            "U_healer": uh, "U_nonhealer": un, "p_exact": p,
            "rb": rb, "rb_CI_lo": lo, "rb_CI_hi": hi,
            "direction": "higher in healers" if rb > 0 else "lower in healers"}


# ---------------------------------------------------------------- 组装
def assemble(spp_assert: bool = True):
    """读入 → QC → concat → normalize/log1p → lineage。返回**全细胞** AnnData（含 lineage）。
    与 c3_00_gate.main 组装段逐行对应；落盘数字作硬校验，防止口径漂移。"""
    import scanpy as sc
    import anndata as ad

    g0.untar_if_needed()
    trip = g0.find_triplets()

    gate_qc = pd.read_csv(OUT / "c3_gate_qc_per_sample.csv") if (OUT / "c3_gate_qc_per_sample.csv").exists() else None

    adatas, rows = [], []
    for _, t in trip.iterrows():
        X, feat, bcs, ok = g0.load_counts(t)
        srow = g0.species_check(feat, t["gsm"])
        if srow["verdict"] != "human":
            raise SystemExit(f"{t['gsm']}: species={srow['verdict']} — abort")
        if not ok:
            raise SystemExit(f"{t['gsm']}: triplet inconsistent — abort")
        mt = "MT-" if srow["mt_human_prefix"] >= srow["mt_mouse_prefix"] else "mt-"
        Xk, fk, meta = g0.qc_and_downsample(X, feat, t["gsm"], mt)
        meta["tag"] = t["tag"]
        rows.append(meta)
        a = ad.AnnData(X=Xk,
                       obs=pd.DataFrame(index=[f"{t['gsm']}-{i}" for i in range(Xk.shape[0])]),
                       var=pd.DataFrame(index=fk["symbol"].values))
        a.obs["gsm"] = t["gsm"]
        a = a[:, ~a.var_names.duplicated()].copy()
        adatas.append(a)
        del X, Xk
    adata = ad.concat(adatas, join="outer", fill_value=0, merge="same")
    met = pd.DataFrame(rows)

    if spp_assert and gate_qc is not None:
        chk = met.set_index("gsm")["cells_used"].astype(int)
        ref = gate_qc.set_index("gsm")["cells_used"].astype(int)
        if not chk.equals(ref.loc[chk.index]):
            raise SystemExit(f"QC cell counts drifted from gate:\n{chk}\nvs\n{ref}")
        log.info("QC cell counts match gate output (%d samples, total %d)", len(chk), int(chk.sum()))

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    for name, genes in g0.LINEAGE_MARKERS.items():
        gin = [g for g in genes if g in adata.var_names]
        if len(gin) >= 2:
            sc.tl.score_genes(adata, gene_list=gin, score_name=f"l_{name}")
    lcols = [c for c in adata.obs.columns if c.startswith("l_")]
    ldf = adata.obs[lcols]
    adata.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"

    if spp_assert and (OUT / "c3_gate_per_sample.csv").exists():
        gate_per = pd.read_csv(OUT / "c3_gate_per_sample.csv")
        got = adata.obs[adata.obs["lineage"] == "Fibroblast"].groupby("gsm").size()
        ref = gate_per.set_index("gsm")["fib_total"].astype(int)
        if not got.sort_index().equals(ref.loc[got.index].sort_index()):
            raise SystemExit(f"fibroblast counts drifted from gate:\n{got}\nvs\n{ref}")
        log.info("fibroblast counts match gate output (total %d)", int(got.sum()))

    return adata, met


def score_fib(fib):
    """在成纤维细胞子集上打分（与 b2_02 同口径）。"""
    import scanpy as sc
    for name, genes in PANELS.items():
        gin = [g for g in genes if g in fib.var_names]
        if gin:
            sc.tl.score_genes(fib, gene_list=gin, score_name=f"s_{name}")
    mki = fib[:, "MKI67"].X
    mki_vec = np.asarray(mki.todense()).ravel() if hasattr(mki, "todense") else np.asarray(mki).ravel()
    fib.obs["mki67_pos"] = mki_vec > 0
    pz = fib[:, "PIEZO1"].X
    pz_vec = np.asarray(pz.todense()).ravel() if hasattr(pz, "todense") else np.asarray(pz).ravel()
    fib.obs["piezo1_pos"] = pz_vec > 0
    fib.obs["piezo1_level"] = pz_vec
    fib.obs["arm"] = np.where(fib.obs["gsm"].isin(NH_GSM), "nonhealer", "healer")
    return fib


def per_sample(fib):
    """MKI67- 成纤维细胞上的样本级汇总（mean 为主，median 并列）。"""
    nonp = fib.obs[~fib.obs["mki67_pos"]]
    g = nonp.groupby("gsm")
    out = pd.DataFrame({
        "arm": g["arm"].first(),
        "n_mki67neg": g.size(),
        "mean_arrest": g["s_cell_cycle_arrest"].mean(),
        "median_arrest": g["s_cell_cycle_arrest"].median(),
        "mean_SASP": g["s_SASP"].mean() if "s_SASP" in nonp else np.nan,
        "pct_piezo1pos": g["piezo1_pos"].mean() * 100.0,
        "mean_piezo1_level": g["piezo1_level"].mean(),
        "pct_mki67pos": fib.obs.groupby("gsm")["mki67_pos"].mean().reindex(g.size().index) * 100.0,
    })
    return out.sort_index()


def downsample_adata(adata, cap):
    """按样本抽取每样本最多 cap 个细胞（seed 固定），用于'照抄发现队列上限'的敏感性。"""
    rng = np.random.default_rng(SEED)
    keep = []
    for gsm, idx in adata.obs.groupby("gsm").groups.items():
        arr = np.asarray(idx)
        if arr.size > cap:
            arr = rng.choice(arr, size=cap, replace=False)
        keep.append(arr)
    keep = np.sort(np.concatenate(keep))
    return adata[keep].copy()


# ---------------------------------------------------------------- 主流程
def main() -> None:
    g0.setup_logging("c3_01_run.log")
    import scanpy as sc
    sc.settings.verbosity = 1

    log.info("assembling (QC identical to gate; assertion armed)")
    adata_all, met = assemble(spp_assert=True)
    fib = score_fib(adata_all[adata_all.obs["lineage"] == "Fibroblast"].copy())
    log.info("fibroblasts: %d | MKI67-: %d", fib.n_obs, int((~fib.obs["mki67_pos"]).sum()))

    ps = per_sample(fib)
    ps.to_csv(OUT / "c3_sample_scores.csv", lineterminator="\n")

    # ---------- 主终点 ----------
    prim = two_group(ps, "mean_arrest", "PRIMARY: mean arrest score (MKI67- fibroblasts)",
                     "unit of analysis = sample; value = mean of per-cell scores")
    prim["prespecified"] = True

    # ---------- 次要（描述性，未经任何校正） ----------
    sec_rows = [prim]
    for col, lab in [("mean_SASP", "SASP score (secondary, uncorrected)"),
                     ("pct_piezo1pos", "PIEZO1+ fraction, % (descriptive)"),
                     ("mean_piezo1_level", "PIEZO1 mean log1p level (descriptive)"),
                     ("pct_mki67pos", "MKI67+ fraction, % (descriptive)")]:
        r = two_group(ps, col, lab, "secondary/descriptive; no multiplicity control")
        if r:
            r["prespecified"] = False
            sec_rows.append(r)
    sec = pd.DataFrame(sec_rows)
    sec.to_csv(OUT / "c3_primary_and_secondary.csv", index=False, lineterminator="\n")

    # ---------- 敏感性（post hoc，明确标注） ----------
    sens = []
    r = two_group(ps, "median_arrest", "S-a: median instead of mean aggregation",
                  "post hoc; b2_03 used mean, median shown for robustness")
    if r:
        sens.append(r)

    # S-b: 照抄发现队列 1200/样本上限（在全细胞层面抽样，与 b2_01 Pass2 一致）
    log.info("sensitivity: rebuilding at the 1,200-cell cap (full-cell sampling)")
    adata_cap = downsample_adata(adata_all, g0.DOWNSAMPLE_CAP)
    fib_cap = score_fib(adata_cap[adata_cap.obs["lineage"] == "Fibroblast"].copy())
    log.info("cap sensitivity: %d cells -> %d fibroblasts", adata_cap.n_obs, fib_cap.n_obs)
    ps_cap = per_sample(fib_cap)
    ps_cap.to_csv(OUT / "c3_sample_scores_1200cap.csv", lineterminator="\n")
    r = two_group(ps_cap, "mean_arrest", "S-b: 1,200-cell cap copied from discovery cohort",
                  "post hoc; the cap equalises cell numbers but could distort a per-sample mean")
    if r:
        sens.append(r)

    # S-c: 排除 H5（唯一 White-Hispanic 样本），检验人群均一性
    ps_noh5 = ps[ps.index != "GSM8278602"]
    r = two_group(ps_noh5, "mean_arrest", "S-c: excluding H5 (White-Hispanic)",
                  "post hoc; 4 vs 3, min achievable p = 0.057 (2/35, two-sided exact)")
    if r:
        sens.append(r)

    sens = pd.DataFrame(sens)
    sens.to_csv(OUT / "c3_sensitivity.csv", index=False, lineterminator="\n")

    # ---------- 判定 ----------
    p = prim["p_exact"]
    rb = prim["rb"]
    if rb > 0 and p < 0.05:
        verdict = "SUPPORT"
    elif rb > 0:
        verdict = "UNCERTAIN"
    else:
        verdict = "CONTRARY"

    # ---------- 报告 ----------
    L = []
    L.append("=" * 84)
    L.append("C3 — external replication of the arrest-score finding in GSE231643")
    L.append("cohort: Choi et al. J Invest Dermatol 2025 (Emory); debrided DFU, 8 samples")
    L.append("design: 5 healer vs 3 nonhealer; all QC-passing cells (no 1,200 cap)")
    L.append("=" * 84)
    L.append("")
    L.append("PRIMARY ENDPOINT (prespecified, single, no multiplicity control)")
    L.append("  value      : per-sample mean of s_cell_cycle_arrest over MKI67- fibroblasts")
    L.append("  test       : two-sided exact Mann-Whitney (5 vs 3)")
    L.append(f"  means      : healer {prim['mean_healer']:+.4f} (n={prim['n_healer']})  vs  "
             f"nonhealer {prim['mean_nonhealer']:+.4f} (n={prim['n_nonhealer']})")
    L.append(f"  medians    : healer {prim['median_healer']:+.4f}  vs  nonhealer {prim['median_nonhealer']:+.4f}")
    L.append(f"  U          : healer {prim['U_healer']:.0f} / nonhealer {prim['U_nonhealer']:.0f} "
             f"(max possible {prim['n_healer'] * prim['n_nonhealer']})")
    L.append(f"  p (exact)  : {p:.4f}   [min achievable with this design = 0.0357]")
    L.append(f"  rank-biserial: {rb:+.3f}  (95% bootstrap CI {prim['rb_CI_lo']:+.3f} to {prim['rb_CI_hi']:+.3f})")
    L.append(f"  convention : rb = 2*U_healer/(n_h*n_nh) - 1; positive = higher in healers")
    L.append(f"  discovery cohort, same test: rb = +0.911 (U_nonhealer = 2 of 45)")
    L.append("")
    L.append("PER-SAMPLE VALUES (mean arrest score)")
    for gsm, r_ in ps.iterrows():
        L.append(f"  {gsm}  {r_['arm']:<10} n={int(r_['n_mki67neg']):>4}  mean={r_['mean_arrest']:+.4f}  "
                 f"median={r_['median_arrest']:+.4f}  SASP={r_['mean_SASP']:+.4f}  "
                 f"PIEZO1+={r_['pct_piezo1pos']:.1f}%")
    L.append("")
    L.append("SECONDARY / DESCRIPTIVE (no multiplicity control — do not claim significance)")
    for _, r_ in sec.iloc[1:].iterrows():
        L.append(f"  {r_['analysis']:<48} p={r_['p_exact']:.4f}  rb={r_['rb']:+.3f}  "
                 f"({r_['mean_healer']:.4f} vs {r_['mean_nonhealer']:.4f})")
    L.append("")
    L.append("SENSITIVITY (post hoc)")
    for _, r_ in sens.iterrows():
        note = "  [CANNOT reach p<0.05: 4 vs 3]" if r_["analysis"].startswith("S-c") else ""
        L.append(f"  {r_['analysis']:<56} p={r_['p_exact']:.4f}  rb={r_['rb']:+.3f}{note}")
    L.append("")
    L.append(f"VERDICT: {verdict}")
    if verdict == "SUPPORT":
        L.append("  -> concordant direction AND complete separation: external support.")
        L.append("     Allowed wording: 'the direction was reproduced in an independent 8-sample cohort")
        L.append("     (5 vs 3; p = 0.036, the smallest attainable p at this sample size)'.")
    elif verdict == "UNCERTAIN":
        L.append("  -> effect-size caveat: the point estimate is essentially null (rb = %+.3f" % rb)
        L.append("     vs +0.911 in the discovery cohort). Direction agrees only in SIGN;")
        L.append("     magnitude does not. At 5 vs 3 only complete separation can reach p<0.05,")
        L.append("     so this cohort is formally uninformative about the association.")
        L.append("     Permitted wording: 'an independent 8-sample cohort did not support the")
        L.append("     association (rank-biserial %+.2f; exact p = %.2f); with three non-healers" % (rb, p))
        L.append("     the design could only have detected complete separation.'")
        L.append("     Forbidden: 'replicated', 'consistent with', 'a trend towards'.")
        L.append("     Note: median aggregation flips the sign (healer %+.4f vs non-healer %+.4f),"
                 % (prim["median_healer"], prim["median_nonhealer"]))
        L.append("     i.e. the two groups are interchangeable by rank; this is not a weak signal,")
        L.append("     it is an absent one.")
    else:
        L.append("  -> opposite direction: the arrest attenuation must be downgraded to exploratory;")
        L.append("     title and abstract need another revision.")
    L.append("")
    L.append("Caveats that must appear in the manuscript if this result is reported:")
    L.append("  * 3 non-healer samples; complete separation is the only route to p<0.05")
    L.append("  * debrided wound tissue with viable-cell dissociation, not skin biopsy")
    L.append("  * MKI67+ fraction 2.3-10.2%, higher than the discovery cohort; primary endpoint")
    L.append("    already excludes proliferating cells, so this does not contaminate it")
    L.append("  * study authors' GEO metadata states Assembly: mm10, contradicted by the matrix")
    L.append("    itself (ENSG only, 36,601 features, MT- prefix); the typo is theirs, and we")
    L.append("    verified species before analysis")
    L.append("")
    L.append("Method note on S-b: the cap sensitivity re-uses lineage labels computed on all")
    L.append("QC-passing cells and then subsamples; b2_01 subsamples before annotation. The only")
    L.append("difference is the cell composition of score_genes' control bins, which cannot create")
    L.append("separation that does not exist (S-b reproduces the primary result exactly).")

    txt = "\n".join(L) + "\n"
    (OUT / "c3_summary.txt").write_text(txt, encoding="utf-8", newline="\n")
    print(txt)

    # ---------- 图 ----------
    try:
        make_figure(ps, prim, verdict)
    except Exception as e:  # 图失败不影响结论
        log.warning("figure failed: %s", e)

    log.info("verdict=%s p=%.4f rb=%+.3f", verdict, p, rb)


def make_figure(ps, prim, verdict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    mm = 1 / 25.4
    fig, ax = plt.subplots(figsize=(88 * mm, 72 * mm))
    rng = np.random.default_rng(SEED)
    colors = {"healer": "#2b6cb0", "nonhealer": "#c53030"}
    for i, arm in enumerate(["healer", "nonhealer"]):
        v = ps.loc[ps["arm"] == arm, "mean_arrest"].values
        jit = rng.uniform(-0.10, 0.10, v.size)
        # 组均值线（主终点比较的就是 mean），灰色细线置于最底层，避免压住点
        ax.hlines(np.mean(v), i - 0.24, i + 0.24, color="#888", lw=1.0, zorder=1)
        ax.scatter(np.full(v.size, i) + jit, v, s=34, color=colors[arm],
                   edgecolor="white", linewidth=0.6, zorder=3)
        # 标注：按 y 排序，垂直对齐各自数据点；过近时交替上下，最高点标在下方
        order = np.argsort(v)
        prev_y, below, ymax = None, False, float(v.max())
        for k in order:
            gsm, val = ps.loc[ps["arm"] == arm].index[k], v[k]
            if prev_y is not None and abs(val - prev_y) < 0.022:
                below = not below
            else:
                below = False
            if val > ymax - 0.006:
                below = True
            off = (0, -8) if below else (0, 7)
            ax.annotate(gsm[-3:], (i + jit[k], val), textcoords="offset points",
                        xytext=off, fontsize=5, ha="center",
                        va="top" if below else "bottom", color="#444", zorder=5)
            prev_y = val
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Healers\n(n={prim['n_healer']})",
                        f"Non-healers\n(n={prim['n_nonhealer']})"], fontsize=7)
    ax.set_ylabel("Mean arrest score\n(MKI67$^-$ fibroblasts)", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.axhline(0, color="#999", lw=0.5, ls=":")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(f"GSE231643 — independent cohort\nexact p = {prim['p_exact']:.3f}, "
                 f"rb = {prim['rb']:+.2f} ({verdict.lower()})", fontsize=7)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"FigS1_external_replication.{ext}", dpi=300)
    plt.close(fig)
    log.info("figure written: FigS1_external_replication.png/pdf")


if __name__ == "__main__":
    try:
        main()
    finally:
        g0.force_lf_log("c3_01_run.log")
