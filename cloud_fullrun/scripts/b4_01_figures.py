# ============================================================
# CLOUD FULL-RUN / b4_01_figures.py
# Source: bioinfo/scripts/b4_01_figures.py (paths via config).
# Produces publication-grade Fig1-Fig4 (PNG 300 dpi + PDF) from output_full/.
# Run: python scripts/b4_01_figures.py
# ============================================================

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b4_fig_cloud")

COND_ORDER = ["Healthy", "Diabetic_noUlcer", "DFU_healer", "DFU_nonhealer"]
COND_LABEL = {"Healthy": "Healthy", "Diabetic_noUlcer": "Diabetic\nno ulcer",
              "DFU_healer": "DFU\nhealer", "DFU_nonhealer": "DFU\nnon-healer"}
COND_COLOR = {"Healthy": "#0072B2", "Diabetic_noUlcer": "#56B4E9",
              "DFU_healer": "#009E73", "DFU_nonhealer": "#D55E00"}
# ------------------------------------------------------------
# FULL-RUN fibroblast annotation (11 subclusters, ids 0-10).
# Cluster IDs are run-specific: the full-cohort run resolves one extra subcluster
# and renumbers relative to the downsampled manuscript run, so this map was rebuilt
# from Wilcoxon rank-sum top markers of THIS object (see run_full.log) rather than
# copied from the published 10-cluster map. Any unmapped cluster raises an error
# below instead of silently producing NaN.
FIB_ANNOT = {
    "0": "MFAP5+ reticular (ELN+)", "1": "CXCL12+ adventitial-like",
    "2": "Pericyte-like (TAGLN+)", "3": "Dermal papilla-like (APCDD1+)",
    "4": "Inflammatory/hypoxic (TNFAIP6+)", "5": "Papillary ELN+",
    "6": "Immune-mixed (PTPRC+)", "7": "Mural (NR2F2+/NOTCH3+)",
    "8": "SFRP1+ senescence-like", "9": "MEOX2+ adventitial-like",
    "10": "Proliferating (MKI67+)",
}
FIB_COLOR = ["#999999", "#E69F00", "#56B4E9", "#CC79A7", "#0072B2",
             "#F0E442", "#009E73", "#D55E00", "#8C8C8C", "#EE3377", "#7F3C8D"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 7.5,
    "axes.titlesize": 8, "axes.labelsize": 7.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "legend.fontsize": 6.5,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})
MM = 1 / 25.4


def save(fig, name):
    fig.savefig(config.FIG / f"{name}.png")
    fig.savefig(config.FIG / f"{name}.pdf")
    plt.close(fig)
    log.info("Saved %s", name)


def draw_dotplot(ax, adata, var_dict, group_order, group_labels=None):
    groups = list(group_order)
    flat_genes, flat_glabels = [], []
    for gname, genes in var_dict.items():
        for g in genes:
            flat_genes.append(g)
            flat_glabels.append(gname)
    sub = adata[:, flat_genes]
    Xd = np.asarray(sub.X.todense()) if hasattr(sub.X, "todense") else np.asarray(sub.X)
    frac = np.zeros((len(groups), len(flat_genes)))
    meanx = np.zeros_like(frac)
    obs = adata.obs
    for i, g in enumerate(groups):
        m = ((obs["fib_leiden"].astype(str) == g).values if "fib_leiden" in obs
             else (obs["annot"] == g).values)
        frac[i] = (Xd[m] > 0).mean(axis=0)
        meanx[i] = Xd[m].mean(axis=0)
    rng = meanx.max(axis=0) - meanx.min(axis=0)
    scaled = np.where(rng > 0, (meanx - meanx.min(axis=0)) / np.maximum(rng, 1e-9), 0.5)
    for i in range(len(groups)):
        for j in range(len(flat_genes)):
            ax.scatter(j, i, s=frac[i, j] * 90,
                       c=[[plt.cm.YlGnBu(scaled[i, j])]],
                       edgecolor="black", linewidth=0.3, zorder=3)
    ax.set_xticks(range(len(flat_genes)))
    ax.set_xticklabels(flat_genes, rotation=90, fontsize=6)
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels([group_labels[g] if group_labels else g for g in groups], fontsize=6)
    ax.set_xlim(-0.6, len(flat_genes) - 0.4)
    ax.set_ylim(len(groups) - 0.5, -0.5)
    for gx in np.arange(len(flat_genes)):
        ax.axvline(gx, color="0.9", linewidth=0.3, zorder=0)
    for gy, gname in enumerate(flat_glabels):
        if gy == 0 or flat_glabels[gy - 1] != gname:
            ax.axvline(gy - 0.5, color="0.5", linewidth=0.5, zorder=1)
    ax.set_aspect("auto")


def box_by_condition(ax, df, col, ylabel, title=""):
    data = [df.loc[df["condition"] == c, col].dropna() for c in COND_ORDER]
    positions = np.arange(len(COND_ORDER))
    bp = ax.boxplot(data, positions=positions, widths=0.5, patch_artist=True,
                    medianprops=dict(color="black", linewidth=0.8),
                    boxprops=dict(linewidth=0.6), whiskerprops=dict(linewidth=0.6),
                    capprops=dict(linewidth=0.6), showfliers=False)
    for patch, c in zip(bp["boxes"], COND_ORDER):
        patch.set_facecolor(COND_COLOR[c]); patch.set_alpha(0.5)
    rng = np.random.default_rng(config.SEED)
    for i, (d, c) in enumerate(zip(data, COND_ORDER)):
        ax.scatter(np.full(len(d), i) + rng.uniform(-0.15, 0.15, len(d)), d,
                   s=6, color=COND_COLOR[c], edgecolor="white", linewidth=0.3, zorder=3)
    ax.set_xticks(positions)
    ax.set_xticklabels(["Healthy", "Diabetic", "DFU\nhealer", "DFU\nnon-healer"],
                       fontsize=5.6, rotation=30, ha="right", rotation_mode="anchor")
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=7)
    h = df.loc[df["condition"] == "DFU_healer", col].dropna()
    nh = df.loc[df["condition"] == "DFU_nonhealer", col].dropna()
    if len(h) and len(nh):
        _, p = mannwhitneyu(nh, h, alternative="two-sided")
        # p-value inside the axes: appending it to the title overflows the narrow panel
        ax.text(0.03, 0.97, f"MWU p = {p:.3f}", transform=ax.transAxes,
                fontsize=6.0, va="top", ha="left")


def main() -> None:
    sc.settings.verbosity = 1

    # Fig1 dataset overview
    ad = sc.read_h5ad(config.B2 / "DFU_foot_integrated.h5ad")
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

    fig = plt.figure(figsize=(183 * MM, 62 * MM))
    gs = fig.add_gridspec(1, 3, wspace=0.35)
    for k, col in enumerate(["lineage", "condition"]):
        ax = fig.add_subplot(gs[0, k])
        cols = ([lin_color[v] for v in ad.obs["lineage"]] if col == "lineage"
                else [COND_COLOR[v] for v in ad.obs["condition"]])
        ax.scatter(ad.obsm["X_umap"][:, 0], ad.obsm["X_umap"][:, 1], s=1,
                   c=cols, rasterized=True, linewidths=0)
        ax.set_title("Cell lineages" if col == "lineage" else "Condition")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlabel("UMAP-1"); ax.set_ylabel("UMAP-2")
    ax3 = fig.add_subplot(gs[0, 2])
    comp = (ad.obs.groupby(["condition", "lineage"]).size().unstack(fill_value=0)
            .reindex(COND_ORDER)[lin_order])
    comp_pct = comp.div(comp.sum(axis=1), axis=0) * 100
    bottom = np.zeros(len(COND_ORDER))
    for lin in lin_order:
        vals = comp_pct[lin].values
        ax3.bar(range(len(COND_ORDER)), vals, bottom=bottom, color=lin_color[lin],
                width=0.65, label=lin, linewidth=0)
        bottom += vals
    ax3.set_xticks(range(len(COND_ORDER)))
    ax3.set_xticklabels([COND_LABEL[c] for c in COND_ORDER], fontsize=6.0,
                        rotation=22, ha="right", rotation_mode="anchor")
    ax3.set_ylabel("Composition (%)")
    ax3.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    ax3.set_title("Lineage composition")
    save(fig, "Fig1_dataset_overview")
    del ad

    # Fig3 fibroblast states
    fib = sc.read_h5ad(config.B2 / "DFU_fibroblasts_annotated.h5ad")
    _unmapped = sorted(set(fib.obs["fib_leiden"].astype(str)) - set(FIB_ANNOT), key=int)
    if _unmapped:
        raise SystemExit(
            f"Unmapped fibroblast subclusters {_unmapped} — extend FIB_ANNOT from marker "
            "profiles before plotting (do NOT let them fall through as NaN).")
    fib.obs["fib_annot"] = pd.Categorical(
        fib.obs["fib_leiden"].astype(str).map(FIB_ANNOT),
        categories=[FIB_ANNOT[k] for k in sorted(FIB_ANNOT, key=int)])
    fig = plt.figure(figsize=(183 * MM, 72 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.35, 1.25], wspace=0.5)
    ax1 = fig.add_subplot(gs[0, 0])
    cats = list(fib.obs["fib_annot"].cat.categories)
    cmap = dict(zip(cats, FIB_COLOR))
    ax1.scatter(fib.obsm["X_umap"][:, 0], fib.obsm["X_umap"][:, 1], s=1.5,
                c=[cmap[v] for v in fib.obs["fib_annot"]], rasterized=True, linewidths=0)
    ax1.set_xticks([]); ax1.set_yticks([])
    for s in ax1.spines.values():
        s.set_visible(False)
    ax1.set_title("Fibroblast subclusters"); ax1.set_xlabel("UMAP-1"); ax1.set_ylabel("UMAP-2")
    ax1.legend(handles=[plt.Line2D([0], [0], marker="o", color="w",
                                   markerfacecolor=cmap[c], markersize=4, label=c)
                        for c in cats],
               loc="upper center", bbox_to_anchor=(0.55, -0.12), frameon=False,
               ncol=2, fontsize=5.5, columnspacing=0.8, handletextpad=0.3)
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
    draw_dotplot(ax2, fib, var_names, cl_order,
                 group_labels={c: f"{c} {FIB_ANNOT[c]}" for c in cl_order})
    ax2.set_title("Marker expression")
    ax3 = fig.add_subplot(gs[0, 2])
    comp = (fib.obs.groupby(["fib_leiden", "condition"]).size().unstack(fill_value=0)
            .reindex(index=sorted(FIB_ANNOT, key=int), columns=COND_ORDER))
    comp_pct = comp.div(comp.sum(axis=0), axis=1) * 100
    bottom = np.zeros(len(COND_ORDER))
    for i, cl in enumerate(comp.index):
        vals = comp_pct.loc[cl].values
        ax3.bar(range(len(COND_ORDER)), vals, bottom=bottom, color=FIB_COLOR[i],
                width=0.65, linewidth=0, label=f"{cl} {FIB_ANNOT[cl]}")
        bottom += vals
    ax3.set_xticks(range(len(COND_ORDER)))
    ax3.set_xticklabels([COND_LABEL[c] for c in COND_ORDER], fontsize=6.0,
                        rotation=22, ha="right", rotation_mode="anchor")
    ax3.set_ylabel("Subcluster share (%)")
    ax3.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=5.5)
    ax3.set_title("Subcluster composition")
    save(fig, "Fig3_fibroblast_states")

    # Fig4 sensitivity
    ps = pd.read_csv(config.B2 / "D2s_per_sample_combined.csv")
    fig, axes = plt.subplots(1, 4, figsize=(183 * MM, 55 * MM))
    plt.subplots_adjust(wspace=0.62)
    box_by_condition(axes[0], ps, "piezo1_frac_all", "PIEZO1+ fraction\n(all fibroblasts)", "All cells")
    box_by_condition(axes[1], ps, "piezo1_frac_nonprolif", "PIEZO1+ fraction\n(MKI67− cells)", "Proliferating excluded")
    box_by_condition(axes[2], ps, "mki67_pos", "MKI67+ fraction", "MKI67+ compartment")
    box_by_condition(axes[3], ps, "sfrp1_pos", "SFRP1+ fraction\n(MKI67− cells)", "SFRP1+ compartment")
    for k, lab in enumerate("ABCD"):
        axes[k].text(-0.18, 1.06, lab, transform=axes[k].transAxes,
                     fontsize=9, fontweight="bold", va="top")
    save(fig, "Fig4_senescence_sensitivity")

    # Fig2 DRG + LR
    drg = sc.read_h5ad(config.B1 / "hDRG_annotated.h5ad")
    fig = plt.figure(figsize=(183 * MM, 62 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.3, 1.3], wspace=0.55)
    ax1 = fig.add_subplot(gs[0, 0])
    annot_order = drg.obs["annot"].value_counts().index.tolist()
    dmap = dict(zip(annot_order, plt.cm.tab20(np.linspace(0, 1, len(annot_order)))))
    ax1.scatter(drg.obsm["X_umap"][:, 0], drg.obsm["X_umap"][:, 1], s=1.5,
                c=[dmap[v] for v in drg.obs["annot"]], rasterized=True, linewidths=0)
    ax1.set_xticks([]); ax1.set_yticks([])
    for s in ax1.spines.values():
        s.set_visible(False)
    ax1.set_title("Human DRG snRNA-seq"); ax1.set_xlabel("UMAP-1"); ax1.set_ylabel("UMAP-2")
    ax1.legend(handles=[plt.Line2D([0], [0], marker="o", color="w",
                                   markerfacecolor=dmap[c], markersize=4, label=c)
                        for c in annot_order],
               loc="upper center", bbox_to_anchor=(0.55, -0.12), frameon=False,
               ncol=2, fontsize=5.5, columnspacing=0.8, handletextpad=0.3)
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
    draw_dotplot(ax2, drg, dv, annot_order)
    ax2.set_title("Marker expression")
    ax3 = fig.add_subplot(gs[0, 2])
    lr = pd.read_csv(config.B3 / "D3_ligand_receptor_priority.csv")
    lr["label"] = lr["ligand"] + "–" + lr["receptor"] + " (" + lr["pathway"] + ")"
    lr = lr.sort_values(["fib_receptor_pos_frac", "drn_piezo1_ligand_both_frac"], ascending=True)
    ypos = np.arange(len(lr))
    ax3.barh(ypos, lr["drn_piezo1_ligand_both_frac"] * 100, height=0.55,
             color="#0072B2", alpha=0.85, label="Ligand+ in PIEZO1+ neurons (%)")
    ax3.barh(ypos, lr["fib_receptor_pos_frac"] * 100, height=0.25,
             color="#D55E00", alpha=0.9, label="Receptor+ in fibroblasts (%)")
    ax3.set_yticks(ypos); ax3.set_yticklabels(lr["label"], fontsize=6)
    ax3.set_xlabel("Percent positive cells")
    ax3.legend(loc="lower right", frameon=False)
    ax3.set_title("Ligand–receptor priority")
    save(fig, "Fig2_drg_neuropeptide_axes")

    log.info("ALL FIGURES DONE -> %s", config.FIG)


if __name__ == "__main__":
    main()
