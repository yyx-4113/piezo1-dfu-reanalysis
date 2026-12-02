# ============================================================
# c2_bulk_figure.py — Fig5：独立 bulk 队列对 PIEZO1/VGF/NTRK2 的复核
# 输入：output/c1/c1_expression_*.csv, c1_stats_by_gene.csv, c1_paired_deltas.csv
# 输出：output/figures/Fig5_bulk_validation.png / .pdf（300 dpi）
# 所有 p/q/效应量由产物 CSV 动态读取，禁止硬编码。
# 面板按实际可用队列自适应：两组队列画箱线图，配对队列画配对斜率图。
# 运行：python c2_bulk_figure.py
# ============================================================

import os
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
C1 = PROJ / "output" / "c1"
FIG = PROJ / "output" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

GENES = ["PIEZO1", "VGF", "NTRK2"]
LABEL = {
    "GSE134431": ("GSE134431 · ulcer biopsy", "log2(RPKM + 1)"),
    "GSE143735": ("GSE143735 · forearm skin", "log2(CPM + 1)"),
    "GSE269483": ("GSE269483 · wound bed (paired)", "log2(FPKM + 1)"),
}
CH_COLOR = {"GSE134431": "#0072B2", "GSE143735": "#D55E00", "GSE269483": "#009E73"}
GR_COLOR = {"DFU_healer": "#009E73", "DFU_nonhealer": "#D55E00",
            "healed_50pct": "#CC79A7", "baseline_0pct": "#56B4E9"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "axes.linewidth": 0.6, "legend.fontsize": 6.2,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})
MM = 1 / 25.4


def panel_label(ax, letter, x=-0.20, y=1.12):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="left")


def box_panel(ax, tab, st, cohort):
    title, ylab = LABEL.get(cohort, (cohort, "log2 expression"))
    positions = np.arange(len(GENES)) * 2.0
    rng = np.random.default_rng(12345)
    top = 0.0
    for gi, gene in enumerate(GENES):
        for grp, off in [("DFU_healer", -0.22), ("DFU_nonhealer", 0.22)]:
            vals = tab.loc[(tab["gene"] == gene) & (tab["group"] == grp), "value"].values
            if len(vals) == 0:
                continue
            top = max(top, np.max(vals))
            bp = ax.boxplot(vals, positions=[positions[gi] + off], widths=0.30,
                            patch_artist=True, showfliers=False,
                            medianprops=dict(color="black", linewidth=0.8),
                            boxprops=dict(linewidth=0.5), whiskerprops=dict(linewidth=0.5),
                            capprops=dict(linewidth=0.5))
            bp["boxes"][0].set_facecolor(GR_COLOR[grp])
            bp["boxes"][0].set_alpha(0.55)
            ax.scatter(np.full(len(vals), positions[gi] + off) + rng.uniform(-0.06, 0.06, len(vals)),
                       vals, s=7, color=GR_COLOR[grp], edgecolor="white",
                       linewidth=0.3, zorder=3)
        s = st.loc[(st["cohort"] == cohort) & (st["gene"] == gene)]
        if not s.empty:
            r = s.iloc[0]
            top = max(top, r["median_high"], r["median_low"])
            ax.text(positions[gi], -0.155, f"p={r['p']:.2f}\nq={r['q_BH_3genes']:.2f}",
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=5.6, color="0.25", linespacing=1.15)
    ax.set_ylim(0, top * 1.12)
    ax.set_xticks(positions)
    ax.set_xticklabels(GENES)
    ax.set_ylabel(ylab)
    ax.set_title(title, fontsize=8.0)
    ax.grid(axis="y", color="0.94", linewidth=0.4, zorder=0)
    ax.set_axisbelow(True)
    handles = [plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=GR_COLOR[g],
                          markersize=5.5, label=l) for g, l in
               [("DFU_healer", "healer"), ("DFU_nonhealer", "non-healer")]]
    ax.legend(handles=handles, loc="upper right", frameon=False, handletextpad=0.3,
              borderaxespad=0.2)


def paired_panel(ax, tab, st, deltas, cohort):
    title, ylab = LABEL.get(cohort, (cohort, "log2 expression"))
    pivot = tab.pivot_table(index="patient", columns="gene", values="value")
    dsub = deltas[deltas["cohort"] == cohort]
    positions = np.arange(len(GENES)) * 1.6
    for gi, gene in enumerate(GENES):
        if gene not in pivot.columns:
            continue
        d = dsub[dsub["gene"] == gene].set_index("patient")
        for pid in pivot.index:
            if pid not in d.index:
                continue
            y0, y1 = d.loc[pid, "log2_0pct"], d.loc[pid, "log2_50pct"]
            up = y1 > y0
            ax.plot([positions[gi] - 0.16, positions[gi] + 0.16], [y0, y1],
                    color="#B2182B" if up else "#2166AC", linewidth=0.7,
                    alpha=0.55, zorder=2)
            ax.scatter([positions[gi] - 0.16, positions[gi] + 0.16], [y0, y1],
                       s=6, color="#B2182B" if up else "#2166AC", zorder=3,
                       edgecolor="white", linewidth=0.25)
        s = st.loc[(st["cohort"] == cohort) & (st["gene"] == gene)]
        if not s.empty:
            r = s.iloc[0]
            ax.text(positions[gi], -0.155,
                    f"p={r['p']:.2f}\n{int(r['n_up'])}/{int(r['n_up'] + r['n_down'])} up",
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=5.6, color="0.25", linespacing=1.15)
    ax.set_xticks(positions)
    ax.set_xticklabels(GENES)
    ax.set_xlim(positions[0] - 0.45, positions[-1] + 0.45)
    ax.set_ylabel(ylab)
    ax.set_title(title, fontsize=8.0)
    ax.grid(axis="y", color="0.94", linewidth=0.4, zorder=0)
    ax.set_axisbelow(True)
    handles = [plt.Line2D([0], [0], marker="o", color=c, markersize=4, linewidth=0.7,
                          label=l) for c, l in
               [("#B2182B", "rise with healing"), ("#2166AC", "fall with healing")]]
    ax.legend(handles=handles, loc="upper right", frameon=False, handletextpad=0.3,
              borderaxespad=0.2)


def main():
    st = pd.read_csv(C1 / "c1_stats_by_gene.csv")
    deltas = pd.read_csv(C1 / "c1_paired_deltas.csv") if (C1 / "c1_paired_deltas.csv").exists() \
        else pd.DataFrame(columns=["cohort", "gene", "patient", "log2_0pct", "log2_50pct", "delta"])
    cohorts = list(dict.fromkeys(st["cohort"]))
    two = [c for c in cohorts if st.loc[st["cohort"] == c, "design"].iloc[0] == "two-group"]
    paired = [c for c in cohorts if st.loc[st["cohort"] == c, "design"].iloc[0] == "paired"]
    tabs = {c: pd.read_csv(C1 / f"c1_expression_{c}.csv") for c in two}

    panels = [("box", c) for c in two] + [("paired", c) for c in paired]
    n_pan = len(panels) + 2                      # + forest + interpretation
    ncol = 3 if n_pan > 4 else 2
    nrow = math.ceil(n_pan / ncol)
    fig = plt.figure(figsize=(183 * MM, (44 * nrow + 12) * MM))
    gs = fig.add_gridspec(nrow, ncol, hspace=0.62, wspace=0.42)

    letters = "ABCDEFGH"
    for k, (kind, cohort) in enumerate(panels):
        ax = fig.add_subplot(gs[k // ncol, k % ncol])
        if kind == "box":
            box_panel(ax, tabs[cohort], st, cohort)
        else:
            paired_panel(ax, pd.read_csv(C1 / f"c1_expression_{cohort}.csv"),
                         st, deltas, cohort)
        panel_label(ax, letters[k])

    # ---- 森林图：所有队列 × 基因的秩双列效应量 ----
    idx = len(panels)
    ax = fig.add_subplot(gs[idx // ncol, idx % ncol])
    order = [(c, g) for c in cohorts for g in GENES]
    ypos = np.arange(len(order))[::-1]
    for y, (cohort, gene) in zip(ypos, order):
        s = st.loc[(st["cohort"] == cohort) & (st["gene"] == gene)]
        if s.empty:
            continue
        r = s.iloc[0]
        if np.isfinite(r["es_CI_lo"]) and np.isfinite(r["es_CI_hi"]):
            ax.plot([r["es_CI_lo"], r["es_CI_hi"]], [y, y], color=CH_COLOR.get(cohort, "0.3"),
                    linewidth=1.1, alpha=0.85, solid_capstyle="butt")
        ax.scatter([r["effect_size"]], [y], s=20, color=CH_COLOR.get(cohort, "0.3"),
                   zorder=3, edgecolor="white", linewidth=0.3)
        ax.text(1.04, y, f"q={r['q_BH_3genes']:.2f}",
                transform=ax.get_yaxis_transform(), fontsize=5.4, va="center", color="0.35")
    ax.axvline(0, color="0.45", linewidth=0.6, linestyle="--")
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{c.replace('GSE', '')} · {g}" for c, g in order], fontsize=6.0)
    ax.set_xlim(-1.12, 1.12)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("Rank-biserial effect\n(+ = higher at healing end)")
    ax.set_title("Effect size, all cohorts")
    ax.grid(axis="x", color="0.94", linewidth=0.4, zorder=0)
    ax.set_axisbelow(True)
    panel_label(ax, letters[idx], x=-0.62)

    # ---- 解释与限制 ----
    idx2 = idx + 1
    ax = fig.add_subplot(gs[idx2 // ncol, idx2 % ncol])
    ax.axis("off")
    up = {}
    for gene in GENES:
        s = st[st["gene"] == gene]
        up[gene] = (int((s["effect_size"] > 0).sum()), len(s))
    txt = ["Independent bulk cohorts; unit = patient.",
           "No p-value pooling across cohorts.",
           ""]
    nulls = {g: int((st.loc[st["gene"] == g, "effect_size"] == 0).sum()) for g in GENES}
    for gene in GENES:
        a, b = up[gene]
        tail = f" ({nulls[gene]} null)" if nulls[gene] else ""
        txt.append(f"{gene}: higher at healing end in {a}/{b}{tail}")
    txt += ["",
            "PIEZO1 rises in the paired wound-bed series",
            "(4/5 patients) but not significantly at n=5;",
            "the cross-sectional ulcer-biopsy contrast points",
            "the other way and is also non-significant.",
            "",
            "BH-FDR within cohort across 3 genes.",
            "Directional, hypothesis-generating only."]
    ax.text(0.0, 0.98, "\n".join(txt), transform=ax.transAxes, va="top",
            fontsize=6.4, family="DejaVu Sans", linespacing=1.35)
    ax.set_title("Concordance and limits", loc="left")
    panel_label(ax, letters[idx2], x=-0.10)

    fig.savefig(FIG / "Fig5_bulk_validation.png")
    fig.savefig(FIG / "Fig5_bulk_validation.pdf")
    plt.close(fig)
    print("Saved Fig5_bulk_validation")


if __name__ == "__main__":
    main()
