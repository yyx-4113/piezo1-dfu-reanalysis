# ============================================================
# d1_geomx_spatial.py — Fig6：GSE166120 GeoMx 空间转录组探索性再分析
#
# 数据来源（同一 Theocharidis/Veves 研究的配套空间数据，与 AIM0 的 GSE165816 scRNA 配套）：
#   GSE166120 series matrix + GSE166120_Alpha_CTA_v2.0.pkc.txt.gz + GSE166120_RAW.tar (23 DCC)
#   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166120
#   PMID 35013299 (Theocharidis et al., Nat Commun 2022)
#
# 统计红线（本项目已定）：
#   * 生物学 n = 受试者（healer n=2, non-healer n=2）；同一受试者的多个 ROI 是技术/亚区域重复，
#     不得当作独立样本做 Wilcoxon/t 检验或把 ROI 级 p 值写成组间结论。
#   * 因此本脚本**不产出任何组间 p 值**：只给出每受试者均值、组间差（healer − non-healer）
#     及 2×2 设计的 leave-one-subject-out 差值范围，用于显示结论脆弱性。
#   * ROI 级 Spearman 共现仅为探索性/假设生成；同时给出每位受试者自己的 rho 与符号一致性。
#   * 面板只覆盖 CDKN2A/CDKN1A/SFRP1/MKI67/NTRK2/PDGFRA；PIEZO1/VGF/CALCA 不在面板，
#     脚本会显式核验并在产物中标注，禁止把本图解释为蛋白级共定位验证。
#
# 归一化（GeoMx DSP 常规流程的显式实现，不调用商业软件）：
#   1) Code_Summary 中每个 RTS_ID 的原始计数；只保留 Endogenous01 用于归一化；
#   2) 每 (ROI, 基因) 对该基因全部探针的 (count+1) 取几何均值再减 1（探针折叠）；
#   3) Q3 = 每个 ROI 全部内源基因折叠计数的 75 分位数；
#      normalized = count × geomean(all ROI Q3) / Q3_ROI；
#   4) 报告 log2(normalized + 1)。Negative01 探针只用于 QC，不参与归一化。
#
# 输入：bioinfo/data/GSE166120/**
# 输出：bioinfo/output/d1/d1_*.csv, d1_summary.txt, d1_run.log
#       bioinfo/output/figures/Fig6_geomx_spatial.png / .pdf
# 运行：python scripts/d1_geomx_spatial.py
# ============================================================

import os
import gzip
import json
import logging
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "data" / "GSE166120"
DCC = DATA / "dcc"
OUT = PROJ / "output" / "d1"
FIG = PROJ / "output" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

LOG = OUT / "d1_run.log"
logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.FileHandler(LOG, mode="w", encoding="utf-8"),
                              logging.StreamHandler()])
log = logging.getLogger("d1")

GENES = ["CDKN2A", "CDKN1A", "SFRP1", "MKI67", "NTRK2", "PDGFRA"]
GENE_LABEL = {"CDKN2A": "p16 / CDKN2A", "CDKN1A": "p21 / CDKN1A",
              "SFRP1": "SFRP1", "MKI67": "MKI67",
              "NTRK2": "NTRK2 / TrkB", "PDGFRA": "PDGFRA"}
ABSENT_CHECK = ["PIEZO1", "VGF", "CALCA"]
SEED = 12345

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 7.5,
    "axes.linewidth": 0.6, "legend.fontsize": 6.5,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})
MM = 1 / 25.4
GR_COLOR = {"Healer": "#009E73", "Non-Healer": "#D55E00"}


# ---------- 输入解析 ----------
def read_series_metadata():
    rows = []
    cols = None
    chars = []
    with gzip.open(DATA / "GSE166120_series_matrix.txt.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                cols = [v.strip().strip('"') for v in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsm = [v.strip().strip('"') for v in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([v.strip().strip('"') for v in line.split("\t")[1:]])
    assert cols and gsm and chars, "series matrix 缺少 Sample 元数据"
    def pick(prefix):
        hit = [c for c in chars if c[0].startswith(prefix)]
        assert len(hit) == 1, f"{prefix} 字段数={len(hit)}"
        return [v.split(":", 1)[1].strip() for v in hit[0]]
    subj = pick("subject id")
    roi = pick("roi location")
    grp = pick("healing status")
    sex = pick("Sex")
    for i, (g, c) in enumerate(zip(gsm, cols)):
        rows.append(dict(gsm=g, roi_id=c, subject=subj[i], roi_location=roi[i],
                         group="Healer" if grp[i].lower().startswith("heal") else "Non-Healer",
                         sex=sex[i]))
    return pd.DataFrame(rows)


def read_panel():
    with gzip.open(DATA / "GSE166120_Alpha_CTA_v2.0.pkc.txt.gz", "rt", encoding="utf-8") as fh:
        panel = json.load(fh)
    rts_gene, rts_class = {}, {}
    probes_per_gene = {}
    for t in panel["Targets"]:
        disp, cls = t["DisplayName"], t["CodeClass"]
        probes_per_gene[disp] = len(t["Probes"])
        for pr in t["Probes"]:
            rid = pr["RTS_ID"]
            assert rid not in rts_gene, f"RTS_ID 重复: {rid}"
            rts_gene[rid] = disp
            rts_class[rid] = cls
    present = {g for g in GENES + ABSENT_CHECK if g in probes_per_gene}
    absent = [g for g in GENES + ABSENT_CHECK if g not in present]
    log.info("panel targets=%d; 目标基因 present=%s absent=%s",
             len(panel["Targets"]), sorted(present), absent)
    return rts_gene, rts_class, probes_per_gene, present


def read_dcc(path, rts_gene, rts_class):
    txt = gzip.open(path, "rt", encoding="utf-8").read()
    q30 = {}
    for key in ("umiQ30", "rtsQ30"):
        m = re.search(rf"^{key},([0-9.]+)", txt, flags=re.M)
        q30[key] = float(m.group(1)) if m else np.nan
    sec = txt.split("<Code_Summary>")[1].split("</Code_Summary>")[0]
    counts = {}
    for line in sec.strip().splitlines():
        if "," not in line:
            continue
        rid, val = line.split(",", 1)
        counts[rid] = float(val)
    out = defaultdict(list)
    for rid, v in counts.items():
        if rid in rts_gene and rts_class[rid] == "Endogenous01":
            out[rts_gene[rid]].append(v)
        elif rid in rts_gene and rts_class[rid] == "Negative01":
            out["__NEG__"].append(v)
    geomean = lambda xs: float(np.exp(np.mean(np.log(np.asarray(xs, dtype=float) + 1.0))) - 1.0)
    collapsed = {g: geomean(v) for g, v in out.items() if g != "__NEG__"}
    neg_median = float(np.median(out["__NEG__"])) if "__NEG__" in out else np.nan
    return collapsed, neg_median, q30, sum(counts.values())


# ---------- 主流程 ----------
def main():
    meta = read_series_metadata()
    rts_gene, rts_class, probes_per_gene, present = read_panel()

    files = sorted(DCC.glob("*.dcc.gz"))
    assert len(files) == len(meta) == 23, f"DCC={len(files)}, metadata={len(meta)}"
    raw, neg, qc_rows = {}, {}, []
    for f in files:
        gsm = f.name.split("_")[0]
        assert gsm in set(meta["gsm"]), f"未知 GSM: {gsm}"
        collapsed, negmed, q30, total = read_dcc(f, rts_gene, rts_class)
        raw[gsm] = collapsed
        neg[gsm] = negmed
        qc_rows.append(dict(gsm=gsm, total_counts=total, neg_control_median=negmed,
                            umiQ30=q30["umiQ30"], rtsQ30=q30["rtsQ30"],
                            n_endogenous_genes=len(collapsed)))
    qc = meta.merge(pd.DataFrame(qc_rows), on="gsm")

    # Q3 归一化（内源基因，逐 ROI）
    q3 = {g: float(np.percentile(list(v.values()), 75)) for g, v in raw.items()}
    assert min(q3.values()) > 0
    gm_q3 = float(np.exp(np.mean(np.log(list(q3.values())))))
    expr = {}
    for g, v in raw.items():
        fac = gm_q3 / q3[g]
        expr[g] = {gene: np.log2(1.0 + val * fac) for gene, val in v.items()}
    qc["q3_raw"] = qc["gsm"].map(q3)
    qc["norm_factor"] = gm_q3 / qc["q3_raw"]
    qc.to_csv(OUT / "d1_qc_per_roi.csv", index=False, lineterminator="\n")

    # 逐 ROI 表达长表
    long = []
    for _, r in qc.iterrows():
        for gene in GENES:
            if gene in expr[r["gsm"]]:
                long.append(dict(gsm=r["gsm"], roi_id=r["roi_id"], subject=r["subject"],
                                 group=r["group"], roi_location=r["roi_location"], gene=gene,
                                 log2_norm=expr[r["gsm"]][gene]))
    roi_expr = pd.DataFrame(long)
    roi_expr.to_csv(OUT / "d1_roi_expression.csv", index=False, lineterminator="\n")

    # 组间差异：受试者 = 生物学重复；ROI 先在同一受试者内平均
    def group_diff(df):
        s = df.groupby(["subject", "group", "gene"], as_index=False)["log2_norm"].mean()
        rows = []
        for gene in GENES:
            h = s.loc[(s.gene == gene) & (s.group == "Healer"), "log2_norm"].values
            nh = s.loc[(s.gene == gene) & (s.group == "Non-Healer"), "log2_norm"].values
            diffs = [x - y for x in h for y in nh]  # 2×2 leave-one-subject-out 范围
            rows.append(dict(gene=gene, n_healer_subjects=len(h), n_nonhealer_subjects=len(nh),
                             mean_healer=float(h.mean()), mean_nonhealer=float(nh.mean()),
                             diff_H_minus_NH=float(h.mean() - nh.mean()),
                             diff_LOO_min=float(min(diffs)), diff_LOO_max=float(max(diffs))))
        out = pd.DataFrame(rows)
        out["abs_diff"] = out["diff_H_minus_NH"].abs()
        out["stable_sign_LOO"] = (np.sign(out["diff_LOO_min"]) ==
                                  np.sign(out["diff_LOO_max"]))
        return s, out

    subj, grpdiff = group_diff(roi_expr)
    subj.to_csv(OUT / "d1_subject_means.csv", index=False, lineterminator="\n")
    grpdiff.to_csv(OUT / "d1_group_difference.csv", index=False, lineterminator="\n")
    ulcer_only = roi_expr.loc[roi_expr.roi_location.str.lower() == "ulcer"].copy()
    _, grp_ulcer = group_diff(ulcer_only)
    grp_ulcer.to_csv(OUT / "d1_group_difference_ulcer_only.csv", index=False, lineterminator="\n")
    loc_tab = pd.crosstab(qc.group, qc.roi_location.str.lower())
    loc_tab.to_csv(OUT / "d1_roi_location_by_group.csv", lineterminator="\n")

    # 共现：ROI 级 pooled Spearman（探索性）+ 每位受试者 rho 与符号一致性
    wide = roi_expr.pivot(index="gsm", columns="gene", values="log2_norm")[GENES]
    subj_map = qc.set_index("gsm")["subject"]
    pairs, rho_subject = [], {}
    for i, a in enumerate(GENES):
        for b in GENES[i + 1:]:
            pooled = spearmanr(wide[a], wide[b]).statistic
            per = {}
            for s, idx in subj_map.groupby(subj_map).groups.items():
                sub = wide.loc[list(idx), [a, b]]
                per[s] = float(spearmanr(sub[a], sub[b]).statistic) if len(sub) >= 3 else np.nan
            rho_subject[(a, b)] = per
            signs = [np.sign(v) for v in per.values() if not np.isnan(v)]
            pairs.append(dict(gene_a=a, gene_b=b, pooled_spearman_ROI=float(pooled),
                              **{f"rho_{k.replace(' ', '_')}": v for k, v in per.items()},
                              all_subjects_same_sign=(len(signs) == 4 and len(set(signs)) == 1),
                              majority_sign=float(np.nanmedian(signs)) if signs else np.nan))
    pairs = pd.DataFrame(pairs)
    pairs.to_csv(OUT / "d1_cooccurrence.csv", index=False, lineterminator="\n")

    lines = []
    say = lines.append
    say("GSE166120 GeoMx exploratory re-analysis (d1)")
    say("=" * 60)
    say(f"ROI = {len(qc)}; subjects = {qc.subject.nunique()} "
        f"(Healer {qc.loc[qc.group=='Healer','subject'].nunique()}, "
        f"Non-Healer {qc.loc[qc.group=='Non-Healer','subject'].nunique()}); "
        "ROI location: " + ", ".join(f"{k}={v}" for k, v in
                                     qc.roi_location.value_counts().items()))
    say(f"panel targets = {len(probes_per_gene)}; target genes present = "
        f"{[g for g in GENES if g in present]}; absent = {[g for g in GENES if g not in present]}")
    say(f"absence check PIEZO1/VGF/CALCA = {[g for g in ABSENT_CHECK if g in present]} "
        "(empty = confirmed absent from panel)")
    say(f"Q3 raw range = {min(q3.values()):.1f}-{max(q3.values()):.1f}; "
        f"norm factor range = {qc.norm_factor.min():.3f}-{qc.norm_factor.max():.3f}")
    say(f"negative control median range = {qc.neg_control_median.min():.1f}-"
        f"{qc.neg_control_median.max():.1f}")
    say("")
    say("Group difference (healer minus non-healer, log2 normalized; subject means):")
    for _, r in grpdiff.sort_values("abs_diff", ascending=False).iterrows():
        say(f"  {r['gene']:<8} diff={r['diff_H_minus_NH']:+.3f} "
            f"(H {r['mean_healer']:.3f}, NH {r['mean_nonhealer']:.3f}; "
            f"LOO {r['diff_LOO_min']:+.3f}..{r['diff_LOO_max']:+.3f}; "
            f"stable={r['stable_sign_LOO']})")
    say("")
    say("ROI location by group (confounder): " + "; ".join(
        f"{g}: " + ", ".join(f"{c}={int(loc_tab.loc[g, c])}" for c in loc_tab.columns)
        for g in loc_tab.index))
    say("Ulcer-ROI-only sensitivity (subjects 2 vs 2; ROI still nested):")
    for _, r in grp_ulcer.sort_values("abs_diff", ascending=False).iterrows():
        say(f"  {r['gene']:<8} diff={r['diff_H_minus_NH']:+.3f} "
            f"(H {r['mean_healer']:.3f}, NH {r['mean_nonhealer']:.3f}; "
            f"stable={r['stable_sign_LOO']})")
    say("")
    say("ROI-level pooled Spearman pairs (|rho| >= 0.30):")
    sel = pairs.loc[pairs.pooled_spearman_ROI.abs() >= 0.30]
    if sel.empty:
        say("  none")
    for _, r in sel.iterrows():
        say(f"  {r.gene_a}-{r.gene_b}: rho={r.pooled_spearman_ROI:+.3f}, "
            f"all-subject-same-sign={r.all_subjects_same_sign}")
    say("")
    say("NO p values are reported: biological n = 2 vs 2 subjects; ROIs are nested technical replicates.")
    say("Interpretation is exploratory / hypothesis-generating only. "
        "PIEZO1, VGF and CALCA are not measurable in this panel; no protein-level colocalization claim.")
    (OUT / "d1_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log.info("\n".join(lines))

    # ---------- Fig6 ----------
    fig = plt.figure(figsize=(196 * MM, 118 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], hspace=0.52, wspace=0.38)

    ax = fig.add_subplot(gs[0, 0])
    order = qc.sort_values(["group", "subject", "roi_id"])["gsm"].tolist()
    mat = np.vstack([np.array([expr[s][g] for g in GENES]) for s in order])
    im = ax.imshow(mat.T, aspect="auto", cmap="viridis", interpolation="nearest")
    ax.set_yticks(range(len(GENES)))
    ax.set_yticklabels([GENE_LABEL[g] for g in GENES], fontsize=7)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([qc.set_index("gsm").loc[s, "roi_id"] for s in order],
                       rotation=90, fontsize=5.2)
    bounds = []
    labels = []
    start = 0
    for _, r in qc.sort_values(["group", "subject", "roi_id"]).groupby(
            ["group", "subject"], sort=False).agg({"gsm": "count"}).reset_index().iterrows():
        bounds.append(start + r["gsm"] / 2 - 0.5)
        labels.append(f"{'H' if r['group']=='Healer' else 'NH'}{r['subject'][-1]}")
        start += r["gsm"]
    ax.set_ylim(len(GENES) - 0.5, -1.5)
    for b, lab in zip(bounds, labels):
        ax.axvline(b, color="white", linewidth=1.2)
        ax.text(b, -1.12, lab, ha="center", va="center", fontsize=5.8,
                color=GR_COLOR["Healer"] if lab.startswith("H") else GR_COLOR["Non-Healer"])
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("log2 Q3-normalized counts", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    ax.set_title("A  Per-ROI transcript abundance (nested within subject)", loc="left")
    ax.tick_params(axis="x", length=0)

    ax = fig.add_subplot(gs[0, 1])
    ylo, yhi = np.inf, -np.inf
    for gene in GENES:
        v = subj.loc[subj.gene == gene, "log2_norm"]
        ylo, yhi = min(ylo, v.min()), max(yhi, v.max())
    span = yhi - ylo
    ax.set_ylim(ylo - 0.12 * span, yhi + 0.58 * span)
    ytop = yhi + 0.30 * span
    for gi, gene in enumerate(GENES):
        h = subj.loc[(subj.gene == gene) & (subj.group == "Healer"), "log2_norm"].values
        nh = subj.loc[(subj.gene == gene) & (subj.group == "Non-Healer"), "log2_norm"].values
        ax.scatter(np.full(len(nh), gi) - 0.14, nh, s=13, color=GR_COLOR["Non-Healer"],
                   edgecolor="white", linewidth=0.3, zorder=3)
        ax.scatter(np.full(len(h), gi) + 0.14, h, s=13, color=GR_COLOR["Healer"],
                   edgecolor="white", linewidth=0.3, zorder=3)
        ax.plot([gi - 0.14, gi + 0.14], [nh.mean(), h.mean()], color="0.35", linewidth=0.8, zorder=2)
        r = grpdiff.loc[grpdiff.gene == gene].iloc[0]
        ax.text(gi, ytop, f"{r['diff_H_minus_NH']:+.2f}", ha="center", va="bottom", fontsize=6,
                color="0.15" if r.stable_sign_LOO else "0.55")
    ax.set_xticks(range(len(GENES)))
    ax.set_xticklabels([GENE_LABEL[g].split(" / ")[0] for g in GENES], rotation=35, ha="right", fontsize=7)
    ax.set_ylabel("subject mean log2 expression")
    ax.set_title("B  Group difference (subject = biological n=2/group)", loc="left")
    ax.grid(axis="y", color="0.94", linewidth=0.4, zorder=0)
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=GR_COLOR[g],
                          markersize=5, label=l) for g, l in
               [("Healer", "healer"), ("Non-Healer", "non-healer")]]
    ax.legend(handles=handles, loc="lower left", frameon=False, fontsize=6)

    ax = fig.add_subplot(gs[1, 0])
    rmat = np.eye(len(GENES))
    for i, a in enumerate(GENES):
        for j, b in enumerate(GENES):
            if i == j:
                continue
            key = (a, b) if (a, b) in rho_subject else (b, a)
            rmat[i, j] = pairs.loc[(pairs.gene_a == key[0]) & (pairs.gene_b == key[1]),
                                   "pooled_spearman_ROI"].iloc[0]
    im2 = ax.imshow(rmat, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    for i, a in enumerate(GENES):
        for j, b in enumerate(GENES):
            if i == j:
                continue
            key = (a, b) if (a, b) in rho_subject else (b, a)
            row = pairs.loc[(pairs.gene_a == key[0]) & (pairs.gene_b == key[1])].iloc[0]
            mark = "*" if row.all_subjects_same_sign else ""
            ax.text(j, i, f"{rmat[i,j]:+.2f}{mark}", ha="center", va="center", fontsize=5.8,
                    color="white" if abs(rmat[i, j]) > 0.65 else "0.15")
    ax.set_xticks(range(len(GENES)))
    ax.set_xticklabels([GENE_LABEL[g].split(" / ")[0] for g in GENES], rotation=35, ha="right", fontsize=7)
    ax.set_yticks(range(len(GENES)))
    ax.set_yticklabels([GENE_LABEL[g].split(" / ")[0] for g in GENES], fontsize=7)
    cb2 = plt.colorbar(im2, ax=ax, fraction=0.046, pad=0.02)
    cb2.set_label("Spearman rho (23 ROI, exploratory)", fontsize=6.5)
    cb2.ax.tick_params(labelsize=6)
    ax.set_title("C  Transcript co-occurrence (ROI-level, exploratory)", loc="left")

    ax = fig.add_subplot(gs[1, 1])
    ax.axis("off")
    top = grpdiff.sort_values("abs_diff", ascending=False).head(3)
    txt = [
        "GSE166120 / GeoMx CTA v2.0 (1800-plex)",
        "Same study as GSE165816 scRNA (PMID 35013299).",
        f"{len(qc)} ROI / {qc.subject.nunique()} subjects; 500 um ROI;",
        "ROIs selected near CD45+ cells and vessels,",
        "NOT fibroblast-enriched.",
        "",
        "Largest subject-level differences (H - NH):",
    ] + [f"  {r['gene']}: {r['diff_H_minus_NH']:+.2f} log2" for _, r in top.iterrows()] + [
        "",
        f"Co-occurrence pairs with same-sign rho in all 4 subjects: {int(pairs.all_subjects_same_sign.sum())}/15.",
        "",
        f"ROI location imbalance: H {int(loc_tab.loc['Healer','ulcer'])}/{int(loc_tab.loc['Healer'].sum())} ulcer;",
        f"NH {int(loc_tab.loc['Non-Healer','ulcer'])}/{int(loc_tab.loc['Non-Healer'].sum())} ulcer.",
        f"Ulcer-only NTRK2 {grp_ulcer.loc[grp_ulcer.gene=='NTRK2','diff_H_minus_NH'].iloc[0]:+.2f};",
        f"CDKN1A {grp_ulcer.loc[grp_ulcer.gene=='CDKN1A','diff_H_minus_NH'].iloc[0]:+.2f}.",
        "",
        "PIEZO1, VGF, CALCA: NOT in panel.",
        "No protein-level colocalization claim;",
        "no p value (n=2 vs 2 subjects).",
        "Hypothesis-generating only; wet validation",
        "moved into the funded research plan.",
    ]
    ax.text(0.0, 0.98, "\n".join(txt), transform=ax.transAxes, va="top", ha="left",
            fontsize=7.0, linespacing=1.38, family="DejaVu Sans",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="0.97", edgecolor="0.8"))
    ax.set_title("D  Scope and limits", loc="left")

    fig.suptitle("GSE166120 spatial re-analysis: senescence / receptor programs in DFU ROIs",
                 fontsize=9.5, y=0.99)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"Fig6_geomx_spatial.{ext}")
    plt.close(fig)
    log.info("figure -> %s", FIG / "Fig6_geomx_spatial.png")


if __name__ == "__main__":
    main()
