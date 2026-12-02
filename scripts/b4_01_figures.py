# ============================================================
# b4_01_figures.py — 出版级主图 Fig1–Fig4（投稿前必办⑥）
# 输入：b1/hDRG_annotated.h5ad, b2/DFU_foot_integrated.h5ad,
#       b2/DFU_fibroblasts_annotated.h5ad, b2/D2s_per_sample_combined.csv,
#       b2/D2s_sensitivity_summary.csv, b3/D3_ligand_receptor_priority.csv
# 输出：output/figures/Fig1..Fig4 (.png 300dpi + .pdf 矢量)
# 风格：色盲安全配色、sans-serif、双栏 183 mm
# v0.2 (2026-12-02) 修正：
#   - Fig4 面板 C 原先画 mki67_pos，与图注"PIEZO1+ 内 arrest 评分"不符 → 改为
#     arrest_in_piezo1pos；新增 MKI67+ 独立面板，5 面板 + 敏感性摘要面板。
#   - Fig2 右面板标签与条形重叠 → 缩短标签、加大左边距。
#   - Fig3 去掉 UMAP 内与散点重叠的文字标签（保留图例）、补颜色标尺。
#   - 全部面板补 A/B/C 面板字母；分组样本量写入轴标签。
# 运行：python b4_01_figures.py
# ============================================================

import os
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUTB1 = PROJ / "output" / "b1"
OUTB2 = PROJ / "output" / "b2"
OUTB3 = PROJ / "output" / "b3"
FIG = PROJ / "output" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b4_fig")

COND_ORDER = ["Healthy", "Diabetic_noUlcer", "DFU_healer", "DFU_nonhealer"]
COND_LABEL = {"Healthy": "Healthy", "Diabetic_noUlcer": "Diabetic\nno ulcer",
              "DFU_healer": "DFU\nhealer", "DFU_nonhealer": "DFU\nnon-healer"}
COND_SHORT = {"Healthy": "Healthy", "Diabetic_noUlcer": "Diabetic",
              "DFU_healer": "DFU\nhealer", "DFU_nonhealer": "DFU\nnon-healer"}
COND_N = {"Healthy": 11, "Diabetic_noUlcer": 8, "DFU_healer": 9, "DFU_nonhealer": 5}
COMP_LABEL = {"Healthy": "Healthy", "Diabetic_noUlcer": "Diabetes, no ulcer",
              "DFU_healer": "DFU healer", "DFU_nonhealer": "DFU non-healer"}
COND_COLOR = {"Healthy": "#0072B2", "Diabetic_noUlcer": "#56B4E9",
              "DFU_healer": "#009E73", "DFU_nonhealer": "#D55E00"}

FIB_ANNOT = {
    "0": "Reticular-like",
    "1": "Inflammatory (TNFAIP6+)",
    "2": "CXCL12+ progenitor-like",
    "3": "Immune-mixed (PTPRC+)",
    "4": "Dermal papilla-like (APCDD1+)",
    "5": "Pericyte-like (NR2F2+)",
    "6": "Papillary ELN+",
    "7": "SFRP1+ senescence-like",
    "8": "MEOX2+ adventitial-like",
    "9": "Proliferating (MKI67+)",
}
FIB_COLOR = ["#999999", "#E69F00", "#56B4E9", "#CC79A7", "#0072B2",
             "#F0E442", "#009E73", "#D55E00", "#8C8C8C", "#EE3377"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "legend.fontsize": 7,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "figure.dpi": 300, "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

MM = 1 / 25.4


def save(fig, name):
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.pdf")
    plt.close(fig)
    log.info("Saved %s", name)


def panel_label(ax, letter, x=-0.16, y=1.18):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="top", ha="left")


def add_dot_colorbar(fig, ax, label="Scaled mean\nlog1p expression"):
    """保留接口但默认不调用：色标条会挤进相邻面板的刻度区，改用图注说明颜色。"""
    return None


def dot_legend(fig, ax, y0=-0.40):
    """点图图例：色阶条（scaled mean）+ 点径键（% cells）。坐标锚定父轴，随轴高自适应。"""
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    cax = ax.inset_axes([0.06, y0, 0.42, 0.030])
    cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap="YlGnBu"),
                      cax=cax, orientation="horizontal", ticks=[0, 0.5, 1])
    cb.ax.tick_params(labelsize=5.2, length=2, pad=1)
    cb.set_label("scaled mean", fontsize=5.4, labelpad=1.5)
    cb.outline.set_linewidth(0.4)
    sax = ax.inset_axes([0.52, y0 - 0.115, 0.46, 0.165])
    sax.set_xlim(0, 1); sax.set_ylim(0, 1); sax.axis("off")
    for x, ps, lab in [(0.12, 5, "0"), (0.45, 22, "50"), (0.80, 60, "100")]:
        sax.scatter([x], [0.55], s=ps, c="0.45", edgecolor="black", linewidth=0.25)
        sax.text(x, 0.08, lab, fontsize=4.6, ha="center", va="bottom")
    sax.text(-0.04, 1.0, "% cells", fontsize=4.6, ha="left", va="top")


def draw_dotplot(ax, adata, var_dict, group_order, group_labels=None):
    """手写 dotplot：点径 = 阳性率，颜色 = mean log1p（按基因 0-1 标准化）。"""
    groups = list(group_order)
    flat_genes, flat_glabels = [], []
    for gname, genes in var_dict.items():
        for g in genes:
            flat_genes.append(g)
            flat_glabels.append(gname)
    sub = adata[:, flat_genes]
    X = sub.X
    Xd = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    frac = np.zeros((len(groups), len(flat_genes)))
    meanx = np.zeros_like(frac)
    obs = adata.obs
    for i, g in enumerate(groups):
        m = (obs["fib_leiden"].astype(str) == g).values if "fib_leiden" in obs else (obs["annot"] == g).values
        frac[i] = (Xd[m] > 0).mean(axis=0)
        meanx[i] = Xd[m].mean(axis=0)
    rng = meanx.max(axis=0) - meanx.min(axis=0)
    scaled = np.where(rng > 0, (meanx - meanx.min(axis=0)) / np.maximum(rng, 1e-9), 0.5)
    for i in range(len(groups)):
        for j in range(len(flat_genes)):
            ax.scatter(j, i, s=frac[i, j] * 90, c=[plt.cm.YlGnBu(scaled[i, j])],
                       edgecolor="black", linewidth=0.3, zorder=3)
    ax.set_xticks(range(len(flat_genes)))
    ax.set_xticklabels(flat_genes, rotation=90, fontsize=6.5)
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([group_labels[g] if group_labels else g for g in groups], fontsize=6.5)
    ax.set_xlim(-0.6, len(flat_genes) - 0.4)
    ax.set_ylim(len(groups) - 0.5, -0.5)
    for gx in np.arange(len(flat_genes)):
        ax.axvline(gx, color="0.9", linewidth=0.3, zorder=0)
    for gy, gname in enumerate(flat_glabels):
        if gy == 0 or flat_glabels[gy - 1] != gname:
            ax.axvline(gy - 0.5, color="0.5", linewidth=0.5, zorder=1)
    ax.set_aspect("auto")


def box_by_condition(ax, df, col, ylabel, title="", show_n=False):
    data = [df.loc[df["condition"] == c, col].dropna() for c in COND_ORDER]
    positions = np.arange(len(COND_ORDER))
    bp = ax.boxplot(data, positions=positions, widths=0.5, patch_artist=True,
                    medianprops=dict(color="black", linewidth=0.8),
                    boxprops=dict(linewidth=0.6), whiskerprops=dict(linewidth=0.6),
                    capprops=dict(linewidth=0.6), showfliers=False)
    for patch, c in zip(bp["boxes"], COND_ORDER):
        patch.set_facecolor(COND_COLOR[c]); patch.set_alpha(0.5)
    rng = np.random.default_rng(12345)
    for i, (d, c) in enumerate(zip(data, COND_ORDER)):
        ax.scatter(np.full(len(d), i) + rng.uniform(-0.15, 0.15, len(d)), d,
                   s=7, color=COND_COLOR[c], edgecolor="white", linewidth=0.3, zorder=3)
    ax.set_xticks(positions)
    labels = [COND_SHORT[c] + (f"\nn={COND_N[c]}" if show_n else "") for c in COND_ORDER]
    ax.set_xticklabels(labels, fontsize=6.5)
    ax.set_ylabel(ylabel, fontsize=8)
    if title:
        ax.set_title(title)
    h = df.loc[df["condition"] == "DFU_healer", col].dropna()
    nh = df.loc[df["condition"] == "DFU_nonhealer", col].dropna()
    if len(h) and len(nh):
        _, p = mannwhitneyu(nh, h, alternative="two-sided")
        base = ax.get_title()
        ax.set_title(f"{base}\nMWU p = {p:.3f}" if base else f"MWU p = {p:.3f}", fontsize=7.5)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.grid(axis="y", color="0.94", linewidth=0.4, zorder=0)


def main() -> None:
    sc.settings.verbosity = 1

    # ============ Fig 1 数据集总览 ============
    ad = sc.read_h5ad(OUTB2 / "DFU_foot_integrated.h5ad")
    for name, genes in {
        "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"],
        "Keratinocyte": ["KRT14", "KRT5", "KRT10", "KRT1"],
        "Endothelial": ["PECAM1", "VWF", "CLDN5"],
        "Melanocyte": ["MLANA", "PMEL", "DCT"],
        "Myeloid": ["LYZ", "CD68", "S100A8", "S100A9"],
        "T_cell": ["CD3D", "CD3E", "TRAC"],
        "Smooth_muscle_Pericyte": ["RGS5", "ACTA2", "MYH11"],
        "Neuronal": ["UCHL1", "SCG2", "RBFOX3"],
    }.items():
        gi = [g for g in genes if g in ad.var_names]
        if len(gi) >= 2:
            sc.tl.score_genes(ad, gene_list=gi, score_name=f"l_{name}", use_raw=False)
    lcols = [c for c in ad.obs.columns if c.startswith("l_")]
    ad.obs["lineage"] = ad.obs[lcols].idxmax(axis=1).str.replace("l_", "", regex=False)
    ad.obs.loc[ad.obs[lcols].max(axis=1) < 0.5, "lineage"] = "Unclear"

    lin_order = ad.obs["lineage"].value_counts().index.tolist()
    lin_color = dict(zip(lin_order, plt.cm.tab20(np.linspace(0, 1, len(lin_order)))))

    fig = plt.figure(figsize=(183 * MM, 68 * MM))
    gs = fig.add_gridspec(1, 3, wspace=0.42)
    for k, (col, title) in enumerate([("lineage", "Cell lineages"),
                                      ("condition", "Condition")]):
        ax = fig.add_subplot(gs[0, k])
        cols = ([lin_color[v] for v in ad.obs["lineage"]] if col == "lineage"
                else [COND_COLOR[v] for v in ad.obs["condition"]])
        ax.scatter(ad.obsm["X_umap"][:, 0], ad.obsm["X_umap"][:, 1], s=1,
                   c=cols, rasterized=True, linewidths=0)
        ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlabel("UMAP-1"); ax.set_ylabel("UMAP-2")
        panel_label(ax, "AB"[k])
    ax3 = fig.add_subplot(gs[0, 2])
    comp = (ad.obs.groupby(["condition", "lineage"]).size().unstack(fill_value=0)
            .reindex(COND_ORDER)[lin_order])
    comp_pct = comp.div(comp.sum(axis=1), axis=0) * 100
    bottom = np.zeros(len(COND_ORDER))
    for lin in lin_order:
        vals = comp_pct[lin].values
        ax3.bar(range(len(COND_ORDER)), vals, bottom=bottom,
                color=lin_color[lin], width=0.65, label=lin, linewidth=0)
        bottom += vals
    ax3.set_xticks(range(len(COND_ORDER)))
    ax3.set_xticklabels([f"{COMP_LABEL[c]} (n={COND_N[c]})" for c in COND_ORDER],
                        fontsize=5.9, rotation=32, ha="right", rotation_mode="anchor")
    ax3.set_ylabel("Composition (%)")
    ax3.set_ylim(0, 105)
    ax3.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=6.5)
    ax3.set_title("Lineage composition")
    panel_label(ax3, "C")
    save(fig, "Fig1_dataset_overview")
    del ad

    # ============ Fig 2 DRG 神经侧 + 交互 ============
    drg = sc.read_h5ad(OUTB1 / "hDRG_annotated.h5ad")
    fig = plt.figure(figsize=(183 * MM, 74 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.95, 1.30, 1.22], wspace=1.08)
    ax1 = fig.add_subplot(gs[0, 0])
    annot_order = drg.obs["annot"].value_counts().index.tolist()
    dmap = dict(zip(annot_order, plt.cm.tab20(np.linspace(0, 1, len(annot_order)))))
    cols = [dmap[v] for v in drg.obs["annot"]]
    ax1.scatter(drg.obsm["X_umap"][:, 0], drg.obsm["X_umap"][:, 1], s=1.5,
                c=cols, rasterized=True, linewidths=0)
    ax1.set_xticks([]); ax1.set_yticks([])
    for s in ax1.spines.values():
        s.set_visible(False)
    ax1.set_title("Human DRG snRNA-seq"); ax1.set_xlabel("UMAP-1"); ax1.set_ylabel("UMAP-2")
    ax1.legend(handles=[plt.Line2D([0], [0], marker="o", color="w",
                                   markerfacecolor=dmap[c], markersize=4, label=c)
                        for c in annot_order],
               loc="upper center", bbox_to_anchor=(0.55, -0.12), frameon=False,
               ncol=2, fontsize=6, columnspacing=0.8, handletextpad=0.3)
    panel_label(ax1, "A")

    ax2 = fig.add_subplot(gs[0, 1])
    drg_markers = {
        "Mechanosensitive": ["PIEZO1", "PIEZO2"],
        "Peptidergic nociceptor": ["CALCA", "TAC1"],
        "Non-peptidergic": ["MRGPRD"],
        "Pruriceptor": ["NPPB", "SSTR2"],
        "Trophic receptors": ["NTRK1", "NTRK2", "RET"],
        "Myelinating/SAT": ["MPZ", "SOX10"],
    }
    dv = {k: [g for g in v if g in drg.var_names] for k, v in drg_markers.items()}
    dv = {k: v for k, v in dv.items() if v}
    DRG_SHORT = {"Ambiguous": "Ambiguous", "Nociceptor_peptidergic": "Nocicept. pept.",
                 "A_delta_LTMR": "Aδ-LTMR", "Proprioceptor": "Proprioceptor",
                 "Schwann_myelinating": "Schwann myel.", "Endothelial": "Endothelial",
                 "Nociceptor_pruritogen": "Nocicept. prur.",
                 "Nociceptor_nonpeptidergic": "Nonpeptidergic",
                 "LTMR_Abeta": "Aβ-LTMR", "Satellite_glia": "Satellite glia",
                 "Immune": "Immune"}
    draw_dotplot(ax2, drg, dv, annot_order,
                 group_labels={c: DRG_SHORT.get(c, c) for c in annot_order})
    ax2.set_title("Marker expression")
    panel_label(ax2, "B")
    dot_legend(fig, ax2)

    ax3 = fig.add_subplot(gs[0, 2])
    lr = pd.read_csv(OUTB3 / "D3_ligand_receptor_priority.csv")
    lr["label"] = lr["ligand"] + "–" + lr["receptor"]
    lr = lr.sort_values(["fib_receptor_pos_frac", "drn_piezo1_ligand_both_frac"],
                        ascending=True)
    ypos = np.arange(len(lr))
    ax3.barh(ypos, lr["drn_piezo1_ligand_both_frac"] * 100, height=0.55,
             color="#0072B2", alpha=0.85, label="Ligand+ in PIEZO1+ neurons (%)")
    ax3.barh(ypos, lr["fib_receptor_pos_frac"] * 100, height=0.25,
             color="#D55E00", alpha=0.9, label="Receptor+ in fibroblasts (%)")
    ax3.set_yticks(ypos)
    ax3.set_yticklabels(lr["label"], fontsize=6.5)
    ax3.tick_params(axis="y", pad=4, length=0)
    ax3.set_xlabel("Percent positive cells")
    ax3.set_xlim(0, max(65, lr[["drn_piezo1_ligand_both_frac", "fib_receptor_pos_frac"]].max().max() * 100 + 5))
    ax3.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2,
               frameon=False, fontsize=6.2, handlelength=1.4)
    ax3.set_title("Ligand–receptor priority")
    ax3.grid(axis="x", color="0.94", linewidth=0.4, zorder=0)
    panel_label(ax3, "C")
    save(fig, "Fig2_drg_neuropeptide_axes")
    del drg

    # ============ Fig 3 成纤维细胞亚簇 ============
    fib = sc.read_h5ad(OUTB2 / "DFU_fibroblasts_annotated.h5ad")
    fib.obs["fib_annot"] = pd.Categorical(
        fib.obs["fib_leiden"].astype(str).map(FIB_ANNOT),
        categories=[FIB_ANNOT[k] for k in sorted(FIB_ANNOT, key=int)])

    fig = plt.figure(figsize=(183 * MM, 86 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.35, 1.2], wspace=0.88)
    ax1 = fig.add_subplot(gs[0, 0])
    cats = list(fib.obs["fib_annot"].cat.categories)
    cmap = dict(zip(cats, FIB_COLOR))
    cols = [cmap[v] for v in fib.obs["fib_annot"]]
    ax1.scatter(fib.obsm["X_umap"][:, 0], fib.obsm["X_umap"][:, 1], s=1.5,
                c=cols, rasterized=True, linewidths=0)
    ax1.set_xticks([]); ax1.set_yticks([])
    for s in ax1.spines.values():
        s.set_visible(False)
    ax1.set_title("Fibroblast subclusters"); ax1.set_xlabel("UMAP-1"); ax1.set_ylabel("UMAP-2")
    ax1.legend(handles=[plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=cmap[c],
                                   markersize=4, label=c) for c in cats],
               loc="upper center", bbox_to_anchor=(0.55, -0.10), frameon=False,
               ncol=2, fontsize=6, columnspacing=0.8, handletextpad=0.3)
    panel_label(ax1, "A")

    ax2 = fig.add_subplot(gs[0, 1])
    marker_groups = {
        "Universal": ["DCN", "LUM", "COL1A2"],
        "Proliferating": ["MKI67", "BIRC5", "STMN1"],
        "Inflammatory": ["TNFAIP6", "SOD2"],
        "Senescence-like": ["SFRP1", "TIMP3", "IGFBP2"],
        "Papillary": ["ELN", "MFAP5", "APCDD1"],
        "CXCL12/immune": ["CXCL12", "PTPRC"],
        "Pericyte-like": ["TAGLN", "NR2F2"],
        "Mechanosensitive": ["PIEZO1"],
    }
    var_names = {k: [g for g in v if g in fib.var_names] for k, v in marker_groups.items()}
    var_names = {k: v for k, v in var_names.items() if v}
    cl_order = sorted(FIB_ANNOT, key=int)
    SHORT_ANNOT = {"0": "0 Reticular", "1": "1 Inflammatory", "2": "2 CXCL12+",
                   "3": "3 Immune-mixed", "4": "4 Dermal papilla",
                   "5": "5 Pericyte", "6": "6 Papillary", "7": "7 SFRP1+ senesc.",
                   "8": "8 MEOX2+", "9": "9 Proliferating"}
    draw_dotplot(ax2, fib, var_names, cl_order,
                 group_labels={c: SHORT_ANNOT[c] for c in cl_order})
    ax2.set_title("Marker expression")
    panel_label(ax2, "B")
    dot_legend(fig, ax2)

    ax3 = fig.add_subplot(gs[0, 2])
    comp = (fib.obs.groupby(["fib_leiden", "condition"]).size().unstack(fill_value=0)
            .reindex(index=sorted(FIB_ANNOT, key=int), columns=COND_ORDER))
    comp_pct = comp.div(comp.sum(axis=0), axis=1) * 100
    bottom = np.zeros(len(COND_ORDER))
    for i, cl in enumerate(comp.index):
        vals = comp_pct.loc[cl].values
        ax3.bar(range(len(COND_ORDER)), vals, bottom=bottom, color=FIB_COLOR[i],
                width=0.65, linewidth=0)
        bottom += vals
    ax3.set_xticks(range(len(COND_ORDER)))
    ax3.set_xticklabels([f"{COMP_LABEL[c]} (n={COND_N[c]})" for c in COND_ORDER],
                        fontsize=5.9, rotation=32, ha="right", rotation_mode="anchor")
    ax3.set_ylabel("Subcluster share (%)")
    ax3.set_ylim(0, 105)
    ax3.set_title("Subcluster composition\n(colours as in A)")
    panel_label(ax3, "C")
    save(fig, "Fig3_fibroblast_states")

    # ============ Fig 4 D2 主结果 + 敏感性（5 面板 + 摘要） ============
    ps = pd.read_csv(OUTB2 / "D2s_per_sample_combined.csv")
    sens = pd.read_csv(OUTB2 / "D2s_sensitivity_summary.csv").set_index("test")
    fig = plt.figure(figsize=(183 * MM, 92 * MM))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.62)
    specs = [
        (0, 0, "piezo1_frac_all", "PIEZO1+ fraction\n(all fibroblasts)", "A"),
        (0, 1, "piezo1_frac_nonprolif", "PIEZO1+ fraction\n(MKI67− cells)", "B"),
        (0, 2, "arrest_in_piezo1pos", "Arrest score in\nPIEZO1+ fibroblasts", "C"),
        (1, 0, "mki67_pos", "MKI67+ fraction", "D"),
        (1, 1, "sfrp1_pos", "SFRP1+ fraction\n(MKI67− cells)", "E"),
    ]
    for r, c, col, ylab, lab in specs:
        ax = fig.add_subplot(gs[r, c])
        box_by_condition(ax, ps, col, ylab, title="", show_n=True)
        panel_label(ax, lab)

    # 摘要面板：期望值来自 D2s_sensitivity_summary.csv，不硬编码
    axs = fig.add_subplot(gs[1, 2])
    axs.axis("off")
    axs.set_title("Sensitivity tests (S1–S8)", fontsize=8)
    rows = [
        ("S1  PIEZO1+ fraction", "S1b_piezo1_frac_all_nonhealer_vs_healer"),
        ("S3  Arrest (MKI67−)", "S3_arrest_nonprolif_nonhealer_vs_healer"),
        ("S5  SFRP1+ (MKI67−)", "S5_sfrp1_posfrac_nonprolif_nonhealer_vs_healer"),
        ("S6  MKI67+ fraction", "S6_mki67_posfrac_all_nonhealer_vs_healer"),
        ("S8  Arrest in PIEZO1+", "S8_arrest_in_piezo1pos_nonhealer_vs_healer"),
    ]
    txt = ["Sample unit = patient (n = 9 healer / 5 non-healer).",
           "Two-sided Mann–Whitney U; BH across 14 tests.", ""]
    for disp, key in rows:
        if key in sens.index:
            r = sens.loc[key]
            txt.append(f"{disp:<23} p={r['p']:.3f}  q={r['q_BH']:.3f}")
    txt += ["", "S3 and S8 are rank-equivalent (rho=0.87,",
            "identical p): one finding, not two."]
    axs.text(0.02, 0.95, "\n".join(txt), transform=axs.transAxes,
             fontsize=6.8, va="top", family="DejaVu Sans Mono")
    panel_label(axs, "F")
    save(fig, "Fig4_senescence_sensitivity")

    log.info("ALL FIGURES DONE -> %s", FIG)


if __name__ == "__main__":
    main()
