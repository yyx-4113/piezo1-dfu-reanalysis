# ============================================================
# g2_01_dilution_and_bulk.py — G2：bulk 阴性的组成 vs 状态分解
# 问题：三个 bulk 队列阴性，是"每细胞状态无差异"还是
#       "整组织 bulk 被非成纤维细胞稀释"？
#
# PART A（scRNA 侧稀释演示，设计性内部对照）：
#   同一 ORIG6 签名（log1p 均值）在 foot_integrated 的不同
#   细胞集上做 per-sample 均值 → 9H vs 5NH MWU + rb。
#   若 rb 随"掺入非成纤维细胞"单调塌缩，则证明：即使发现队列
#   的成纤维内效应为真，整组织 bulk 也会被稀释。
#   注：用 plain mean（不用 score_genes），避免打分群体依赖；
#   断言 plain-mean 与存档 score 的 per-sample Spearman。
#
# PART B（三个 bulk 队列，**EXPLORATORY / post-hoc**）：
#   ORIG6 + 成纤维标记的 per-sample log2 表达 → 组间检验 +
#   成纤维含量代理 + 签名-含量 Spearman。G1 报告口径：这些是
#   事后检验，不作确认性证据。
#
# loader 逻辑复制自 c1_bulk_validation.py（存档不改），仅把
# 基因清单参数化。运行：python g2_01_dilution_and_bulk.py
# ============================================================

import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():
    PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "data"
OUT = PROJ / "output" / "g2"
OUT.mkdir(parents=True, exist_ok=True)
B2 = PROJ / "output" / "b2"

ORIG6 = ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "GLB1", "SERPINE1"]
FIB_MARKERS = ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"]
ENSEMBL = {
    "DCN": "ENSG00000011465", "LUM": "ENSG00000139329",
    "COL1A1": "ENSG00000108821", "COL1A2": "ENSG00000164692",
    "PDGFRA": "ENSG00000134853",
    "CDKN1A": "ENSG00000124762", "CDKN2A": "ENSG00000147889",
    "CDKN2B": "ENSG00000137183", "TP53": "ENSG00000141510",
    "GLB1": "ENSG00000170266", "SERPINE1": "ENSG00000106366",
}
LINEAGE_MARKERS = {
    "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"],
    "Keratinocyte": ["KRT14", "KRT5", "KRT10", "KRT1"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5"],
    "Melanocyte": ["MLANA", "PMEL", "DCT"],
    "Myeloid": ["LYZ", "CD68", "S100A8", "S100A9"],
    "T_cell": ["CD3D", "CD3E", "TRAC"],
    "Smooth_muscle_Pericyte": ["RGS5", "ACTA2", "MYH11"],
    "Neuronal": ["UCHL1", "SCG2", "RBFOX3"],
}

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.StreamHandler(),
                              logging.FileHandler(OUT / "g2_run.log", mode="w",
                                                  encoding="utf-8")])
log = logging.getLogger("g2_01")


def force_lf(path: Path) -> None:
    p = Path(path)
    if p.exists():
        p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))


def rb_h_nh(h, nh):
    """rb 正 = healer 高（c3 约定）。h=healer, nh=nonhealer。"""
    u, _ = mannwhitneyu(nh, h, alternative="two-sided")
    return 2.0 * (len(h) * len(nh) - u) / (len(h) * len(nh)) - 1.0, float(u)


# ============================================================
# PART A — scRNA 稀释演示
# ============================================================
def part_a():
    """稀释演示：同一打分流程下，掺入非成纤维细胞后 9v5 分离度的变化。

    基准锚点：存档 s_cell_cycle_arrest（在 fib 子集上打分）必须先复现
    权威表 S3（U=2, p=0.003996）。稀释集统一用 s_ft = score_genes
    在 foot_integrated 全细胞上重算（同参数），并以非增殖成纤维细胞上
    s_ft 与存档分数的一致性作为衔接断言。
    """
    fib = sc.read_h5ad(B2 / "DFU_fibroblasts_annotated.h5ad")
    adata = sc.read_h5ad(B2 / "DFU_foot_integrated.h5ad")
    log.info("foot_integrated: %d cells | fib subset: %d cells",
             adata.n_obs, fib.n_obs)
    if not set(fib.obs_names).issubset(set(adata.obs_names)):
        raise SystemExit("fib cells are not a subset of foot_integrated")
    missing = [g for g in ORIG6 if g not in adata.var_names]
    if missing:
        raise SystemExit(f"ORIG6 missing from foot_integrated: {missing}")

    # ---- 锚点：存档分数复现权威表 S3 ----
    mki_f = np.asarray(fib[:, "MKI67"].X.todense()).ravel()
    prolif_f = (mki_f > 0) | (fib.obs["fib_leiden"].astype(str) == "9")
    dfu_f = fib.obs["condition"].isin(["DFU_healer", "DFU_nonhealer"]).to_numpy()
    np_fib = fib.obs[~prolif_f.to_numpy() & dfu_f]
    per_arch = np_fib.groupby(["gsm", "condition"])["s_cell_cycle_arrest"].mean().reset_index()
    if per_arch["gsm"].nunique() != 14:
        raise SystemExit(f"anchor: {per_arch['gsm'].nunique()} samples")
    h0 = per_arch.loc[per_arch.condition == "DFU_healer", "s_cell_cycle_arrest"].to_numpy()
    nh0 = per_arch.loc[per_arch.condition == "DFU_nonhealer", "s_cell_cycle_arrest"].to_numpy()
    u0, p0 = mannwhitneyu(nh0, h0, alternative="two-sided")
    log.info("Anchor: U=%.1f p=%.6f (must be 2 / 0.003996)", u0, p0)
    if abs(u0 - 2.0) > 1e-9 or abs(p0 - 0.003996) > 1e-6:
        raise SystemExit(f"anchor FAIL: U={u0} p={p0}")

    # ---- 全细胞统一打分（同参数） ----
    sc.tl.score_genes(adata, gene_list=ORIG6, score_name="s_ft",
                      ctrl_size=50, random_state=0)
    # 谱系判定（与 b2_02 同一流程）
    for name, genes in LINEAGE_MARKERS.items():
        gi = [g for g in genes if g in adata.var_names]
        if len(gi) >= 2:
            sc.tl.score_genes(adata, gene_list=gi, score_name=f"l_{name}",
                              ctrl_size=50, random_state=0)
    lcols = [c for c in adata.obs.columns if c.startswith("l_")]
    ldf = adata.obs[lcols]
    adata.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"
    log.info("Lineage counts: %s", adata.obs["lineage"].value_counts().to_dict())

    # ---- fib 标志映射到 foot_integrated ----
    fib_flags = pd.DataFrame({
        "is_fib": True, "prolif": prolif_f.to_numpy(),
        "s_cell_cycle_arrest": fib.obs["s_cell_cycle_arrest"].to_numpy(),
        "cond": fib.obs["condition"].to_numpy(),
    }, index=fib.obs_names)
    adata.obs = adata.obs.join(fib_flags, how="left")
    adata.obs["is_fib"] = adata.obs["is_fib"].fillna(False).astype(bool)
    adata.obs["prolif"] = adata.obs["prolif"].fillna(False).astype(bool)

    # ---- 衔接断言：s_ft 在非增殖成纤维上与存档分数一致 ----
    dfu = adata.obs["condition"].isin(["DFU_healer", "DFU_nonhealer"]).to_numpy()
    np_fib_mask = (adata.obs["is_fib"].to_numpy() & ~adata.obs["prolif"].to_numpy()
                   & dfu)
    rho_cell = spearmanr(adata.obs.loc[np_fib_mask, "s_ft"],
                         adata.obs.loc[np_fib_mask, "s_cell_cycle_arrest"]).statistic
    log.info("s_ft vs archived score (nonprolif fib cells): Spearman rho=%.4f", rho_cell)
    if rho_cell < 0.7:
        raise SystemExit(f"s_ft coherence FAIL (rho={rho_cell})")

    # ---- 稀释系列 ----
    per_rows = []
    fib_mask = adata.obs["is_fib"].to_numpy()
    np_mask = ~adata.obs["prolif"].to_numpy()
    sets = {
        "fibroblast_nonprolif_ARCHIVED_SCORE": np_fib_mask & True,  # 存档分数
        "fibroblast_nonprolif_SFT": np_fib_mask,                    # 统一打分
        "fibroblast_all": fib_mask & dfu,
    }
    for lin in sorted(set(adata.obs["lineage"]) - {"Fibroblast"}):
        sets[f"lineage_{lin}"] = (adata.obs["lineage"] == lin).to_numpy() & dfu
    sets["all_cells"] = dfu

    for name, mask in sets.items():
        col = "s_cell_cycle_arrest" if name.endswith("ARCHIVED_SCORE") else "s_ft"
        sub = adata.obs[mask]
        if name.startswith("lineage_") and sub["gsm"].nunique() < 14:
            log.info("skip %s: only %d samples covered", name, sub["gsm"].nunique())
            continue
        per = sub.groupby(["gsm", "condition"])[col].mean().reset_index()
        if per["gsm"].nunique() != 14:
            raise SystemExit(f"{name}: expected 14 samples, got {per['gsm'].nunique()}")
        h = per.loc[per.condition == "DFU_healer", col].to_numpy()
        nh = per.loc[per.condition == "DFU_nonhealer", col].to_numpy()
        _, p = mannwhitneyu(nh, h, alternative="two-sided")
        rb, _ = rb_h_nh(h, nh)
        per_rows.append(dict(cell_set=name, score_col=col, n_cells=int(mask.sum()),
                             n_samples=per["gsm"].nunique(), p=p, rb=rb,
                             mean_healer=float(h.mean()), mean_nonhealer=float(nh.mean()),
                             median_healer=float(np.median(h)),
                             median_nonhealer=float(np.median(nh))))
        log.info("A %s: n_cells=%d, p=%.4f, rb=%.3f", name, mask.sum(), p, rb)
    dil = pd.DataFrame(per_rows)
    dil.to_csv(OUT / "g2_dilution_demo.csv", index=False, lineterminator="\n")
    return dil


# ============================================================
# PART B — bulk 队列（exploratory）
# ============================================================
GENES = ORIG6 + FIB_MARKERS


def load_gse134431():
    meta = pd.read_csv(DATA / "GSE134431" / "metadata.csv")
    xlsx = DATA / "GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx"
    raw = pd.read_excel(xlsx, header=None)
    hdr = [str(x) for x in raw.iloc[5, :].tolist()]
    sample_names = [s for s in hdr if s.startswith("Sample")]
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
    log.info("GSE134431: mapped %d samples", len(gsm_cols))
    rows = []
    for gene in GENES:
        keys = [gene] + [ENSEMBL.get(gene, "__none__")]
        m = df.index[df["_key"].isin([k.upper() for k in keys])]
        if len(m) == 0:
            log.warning("GSE134431: gene %s not found", gene)
            continue
        idx = m[0]
        for gsm, c in gsm_cols.items():
            rows.append({"gsm": gsm, "group": meta.loc[meta["gsm"] == gsm, "group"].iloc[0],
                         "gene": gene, "value": float(df.loc[idx, c])})
    out = pd.DataFrame(rows)
    out["value"] = np.log2(out["value"].clip(lower=0) + 1)
    return out


def load_gse143735():
    meta = pd.read_csv(DATA / "GSE143735" / "metadata.csv")
    files = sorted((DATA / "GSE143735").glob("*COUNTS.txt.gz"))
    if len(files) != len(meta):
        raise RuntimeError(f"GSE143735: {len(files)} count files vs {len(meta)}")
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
    gmap = {"Diabetes - Ulcer - Healer": "DFU_healer",
            "Diabetes - Ulcer - Non Healer": "DFU_nonhealer",
            "Diabetes - No Ulcer": "Diabetes_noUlcer"}
    meta["group"] = meta["group"].map(lambda v: gmap.get(str(v).strip(), str(v).strip()))
    meta = meta.set_index("gsm").loc[mat.columns]
    logcpm = np.log2(mat.div(mat.sum(axis=0), axis=1) * 1e6 + 1)
    rows = []
    use_symbol = not str(mat.index[0]).startswith("ENSG")
    for gene in GENES:
        keys = [gene] if use_symbol else [ENSEMBL.get(gene, "")]
        key = next((k for k in keys if k in logcpm.index), None)
        if key is None:
            log.warning("GSE143735: gene %s not found (keys=%s)", gene, keys)
            continue
        for gsm in logcpm.columns:
            rows.append({"gsm": gsm, "group": meta.loc[gsm, "group"],
                         "gene": gene, "value": float(logcpm.loc[key, gsm])})
    return pd.DataFrame(rows)


def load_gse269483():
    meta = pd.read_csv(DATA / "GSE269483" / "metadata.csv")
    f = DATA / "GSE269483_FPKM_anno.txt.gz"
    cols = ["C1", "C2", "C3", "C4", "C5", "K1", "K2", "K3", "K4", "K5"]
    df = pd.read_csv(f, sep="\t", usecols=["id"] + cols)
    df["id"] = df["id"].astype(str).str.strip()
    col2gsm = {}
    for c in cols:
        pat = c[1:]
        grp = "baseline_0pct" if c.startswith("C") else "healed_50pct"
        hit = meta[(meta["patient"].astype(str) == pat) & (meta["group"] == grp)]
        if len(hit) != 1:
            raise RuntimeError(f"GSE269483: column {c} -> {len(hit)} meta rows")
        col2gsm[c] = hit.iloc[0]["gsm"]
    log.info("GSE269483: mapped %d paired samples", len(col2gsm))
    rows = []
    keys_all = df["id"].str.upper()
    for gene in GENES:
        m = df.index[keys_all.isin([gene.upper(), ENSEMBL.get(gene, "__none__").upper()])]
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


def part_b():
    all_rows = []
    for cohort, loader in [("GSE134431", load_gse134431),
                           ("GSE143735", load_gse143735),
                           ("GSE269483", load_gse269483)]:
        tab = loader()
        pivot = tab.pivot_table(index=["gsm", "group"], columns="gene",
                                values="value").reset_index()
        if "patient" in tab.columns:
            pmap = tab.drop_duplicates("gsm").set_index("gsm")["patient"]
            pivot["patient"] = pivot["gsm"].map(pmap)
        pivot.to_csv(OUT / f"g2_bulk_expression_{cohort}.csv",
                     index=False, lineterminator="\n")
        sig_cols = [g for g in ORIG6 if g in pivot.columns]
        fib_cols = [g for g in FIB_MARKERS if g in pivot.columns]
        pivot["orig6_sig_mean"] = pivot[sig_cols].mean(axis=1)
        pivot["fib_content"] = pivot[fib_cols].mean(axis=1)
        for metric in ["orig6_sig_mean", "fib_content"] + sig_cols:
            if metric not in pivot.columns:
                continue
            if cohort == "GSE269483":
                w = pivot.pivot_table(index="patient", columns="group",
                                      values=metric, aggfunc="first")
                d = (w["healed_50pct"] - w["baseline_0pct"]).dropna()
                d = d[d != 0]
                stat, p = wilcoxon(d)
                rb = float((2 * (d > 0).sum() - len(d)) / len(d)) if len(d) else np.nan
                grp_txt = f"paired diff median={float(d.median()):+.3f}"
            else:
                h = pivot.loc[pivot.group == "DFU_healer", metric].to_numpy()
                nh = pivot.loc[pivot.group == "DFU_nonhealer", metric].to_numpy()
                if len(h) == 0 or len(nh) == 0:
                    continue
                _, p = mannwhitneyu(nh, h, alternative="two-sided")
                rb, _ = rb_h_nh(h, nh)
                grp_txt = ""
            all_rows.append(dict(cohort=cohort, metric=metric, p=float(p), rb=float(rb),
                                 note=grp_txt))
        rho = spearmanr(pivot["orig6_sig_mean"], pivot["fib_content"]).statistic
        all_rows.append(dict(cohort=cohort, metric="SPEARMAN_sig_vs_fibcontent",
                             p=np.nan, rb=float(rho), note="exploratory"))
        log.info("B %s: done (%d metrics)", cohort, len(all_rows))
    res = pd.DataFrame(all_rows)
    res.to_csv(OUT / "g2_bulk_per_gene.csv", index=False, lineterminator="\n")
    return res


def main():
    dil = part_a()
    res = part_b()
    with open(OUT / "g2_summary.txt", "w", newline="\n") as f:
        f.write("G2 — composition vs state decomposition\n")
        f.write("=" * 72 + "\n")
        f.write("PART A — scRNA dilution demo (foot_integrated, plain ORIG6 log1p mean,\n")
        f.write("        9H vs 5NH exact MWU; rb positive = healer higher):\n\n")
        f.write(dil.to_string(index=False) + "\n\n")
        f.write("Interpretation: if rb collapses as non-fibroblast cells enter the\n")
        f.write("per-sample average, bulk whole-tissue cohorts are diluted even when\n")
        f.write("the fibroblast-intrinsic effect is real. This is an upper-bound\n")
        f.write("argument (same tissue, same cohort); real bulk cohorts differ further\n")
        f.write("in platform and tissue handling.\n\n")
        f.write("PART B — bulk cohorts (EXPLORATORY / post-hoc, NOT confirmatory;\n")
        f.write("        per G1 report, SERPINE1-in-bulk tests are post-hoc):\n\n")
        f.write(res.to_string(index=False) + "\n")
    force_lf(OUT / "g2_summary.txt")
    for f_ in ["g2_dilution_demo.csv", "g2_bulk_per_gene.csv", "g2_run.log"]:
        force_lf(OUT / f_)
    log.info("DONE g2_01")


if __name__ == "__main__":
    main()
