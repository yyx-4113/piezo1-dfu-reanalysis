# ============================================================
# c3_00_gate.py — GSE231643 外部单细胞复核：可行性闸门（G0）
#
# 目的：在**任何愈合结局比较之前**回答三个问题，任一不通过即终止
#   G0-1 矩阵物种：series 的 data_processing 把 Assembly 写成 mm10（人类样本），
#        必须实证矩阵本身是人还是鼠。判据按硬度排序：
#          (a) Ensembl ID 前缀 ENSG(人) / ENSMUSG(鼠)
#          (b) 线粒体基因命名 MT-ND1(人) / mt-Nd1(鼠)
#          (c) 面板与管家基因的大小写（CDKN1A vs Cdkn1a）
#          (d) 全大写 symbol 比例
#   G0-2 数据可及性：QC 后每样本 MKI67- 成纤维细胞数 >= 50（不足则该样本无判别力）
#   G0-3 面板可及性：6 个 arrest 面板基因在 MKI67- 成纤维细胞中至少 4/6 可检出
#
# 明确不做：不按愈合结局分组、不输出任何 p 值。闸门只回答"能不能做"。
#
# QC / 归一化 / 打分口径与发现队列 b2_01 + b2_02 逐项一致：
#   200 < n_genes_by_counts < 6000；pct_counts_mt < 15；total_counts > 1000
#   concat 后 normalize_total(1e4) + log1p，再打分（score_genes 默认 ctrl_size=50）
#
# 与发现队列唯一的**有意偏离**：不做每样本 1200 细胞降采样。
#   b2_01 的上限是为 8 GB RAM + dense CSV 加的内存约束，不是设计选择；
#   本队列每样本仅 1.7-7.0k 细胞，内存无压力，降采样只会无谓损失检验力。
#   为透明起见，同时报告"若照抄 1200 上限"的 MKI67- 成纤维细胞数作为敏感性参考。
#
# 运行：python scripts/c3_00_gate.py
# 输出：output/c3/c3_gate_species_check.csv
#       output/c3/c3_gate_per_sample.csv
#       output/c3/c3_gate_report.txt
#       output/c3/c3_run.log
# ============================================================

import gzip
import logging
import os
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

np.random.seed(12345)

PROJ = Path(os.environ.get("PIEZO1_DFU_PROJ", "")) if os.environ.get("PIEZO1_DFU_PROJ") else \
    Path(__file__).resolve().parents[1]
DATA = PROJ / "data" / "GSE231643"
EXTRACT = DATA / "extracted"
OUT = PROJ / "output" / "c3"
OUT.mkdir(parents=True, exist_ok=True)

# ---- 与 b2_01 完全一致的 QC 阈值 ----
MIN_CELLS = 200
MAX_CELLS = 6000
MAX_MT = 15.0
MIN_COUNTS = 1000
DOWNSAMPLE_CAP = 1200    # 仅用于报告"照抄发现队列上限"的敏感性数字，不实际执行
SEED = 12345

# ---- 与 b2_02 完全一致的面板与谱系 marker ----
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
ARREST_PANEL = ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "GLB1", "SERPINE1"]

GATE_MIN_FIB = 50          # G0-2 阈值
GATE_MIN_PANEL = 4         # G0-3 阈值：6 基因中至少 4 个可检出

log = logging.getLogger("c3_00")


def setup_logging(log_name: str = "c3_run.log") -> None:
    """日志初始化放在函数里，使本模块可被 c3_01 安全 import（否则 import 即截断日志）。"""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler(OUT / log_name, mode="w", encoding="utf-8")])


def untar_if_needed() -> None:
    tar = DATA / "GSE231643_RAW.tar"
    if not tar.exists():
        raise SystemExit(f"missing {tar}")
    EXTRACT.mkdir(parents=True, exist_ok=True)
    if any(EXTRACT.iterdir()):
        log.info("extracted dir already populated: %s", EXTRACT)
        return
    log.info("extracting %s (%.1f MB)", tar.name, tar.stat().st_size / 1e6)
    with tarfile.open(tar, "r") as tf:
        tf.extractall(EXTRACT)
    log.info("extracted %d entries", len(list(EXTRACT.iterdir())))


def find_triplets() -> pd.DataFrame:
    """每个 GSM 的 barcodes / features / matrix 三件套。解压后可能是平铺或子目录。"""
    files = [p for p in EXTRACT.rglob("*") if p.is_file()]
    rows = []
    pat = re.compile(r"(GSM\d+)_([A-Za-z0-9\-]+)_(barcodes|features|matrix)\.(tsv|mtx)(\.gz)?$")
    for p in files:
        m = pat.search(p.name)
        if not m:
            continue
        rows.append({"gsm": m.group(1), "tag": m.group(2), "kind": m.group(3), "path": str(p)})
    if not rows:
        raise SystemExit("no 10x triplets recognised under " + str(EXTRACT))
    df = pd.DataFrame(rows)
    wide = df.pivot_table(index=["gsm", "tag"], columns="kind", values="path", aggfunc="first").reset_index()
    for k in ("barcodes", "features", "matrix"):
        if k not in wide.columns:
            raise SystemExit(f"missing {k} files for some samples")
    wide = wide.sort_values("gsm").reset_index(drop=True)
    log.info("recognised %d sample triplets", wide.shape[0])
    return wide


def read_features(path: str) -> pd.DataFrame:
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", header=None, dtype=str)
    if df.shape[1] >= 3:
        df = df.iloc[:, :3]
        df.columns = ["gene_id", "symbol", "feature_type"]
    else:
        df.columns = ["gene_id", "symbol"]
        df["feature_type"] = "Gene Expression"
    df["symbol"] = df["symbol"].fillna("").astype(str)
    df["gene_id"] = df["gene_id"].astype(str)
    return df


def species_check(feat: pd.DataFrame, gsm: str) -> dict:
    """矩阵物种实证。返回逐项判据 + 最终判定。"""
    sym = feat["symbol"].tolist()
    symset = set(sym)
    ids = feat["gene_id"].astype(str).tolist()

    n_ensg = sum(1 for i in ids if i.startswith("ENSG"))
    n_ensmusg = sum(1 for i in ids if i.startswith("ENSMUSG"))

    human_mt = [s for s in sym if s.startswith("MT-")]
    mouse_mt = [s for s in sym if s.startswith("mt-")]

    human_upper = [s for s in sym if re.fullmatch(r"[A-Z0-9\-\.]+", s) and any(c.isalpha() for c in s)]
    frac_upper = len(human_upper) / max(1, len(sym))

    key_genes = {
        "CDKN1A_human": "CDKN1A" in symset,
        "Cdkn1a_mouse": "Cdkn1a" in symset,
        "ACTB_human": "ACTB" in symset,
        "Actb_mouse": "Actb" in symset,
        "PIEZO1_human": "PIEZO1" in symset,
        "Piezo1_mouse": "Piezo1" in symset,
        "GAPDH_human": "GAPDH" in symset,
        "Gapdh_mouse": "Gapdh" in symset,
    }

    # 判定逻辑：ID 前缀优先，其次线粒体命名，再次基因大小写
    if n_ensg > n_ensmusg and n_ensg > 1000:
        verdict = "human"
        basis = f"Ensembl ENSG={n_ensg} vs ENSMUSG={n_ensmusg}"
    elif n_ensmusg > n_ensg and n_ensmusg > 1000:
        verdict = "mouse"
        basis = f"Ensembl ENSMUSG={n_ensmusg} vs ENSG={n_ensg}"
    elif len(human_mt) > len(mouse_mt) and len(human_mt) > 5:
        verdict = "human"
        basis = f"MT- genes={len(human_mt)} vs mt-={len(mouse_mt)}"
    elif len(mouse_mt) > len(human_mt) and len(mouse_mt) > 5:
        verdict = "mouse"
        basis = f"mt- genes={len(mouse_mt)} vs MT-={len(human_mt)}"
    elif key_genes["CDKN1A_human"] and not key_genes["Cdkn1a_mouse"]:
        verdict = "human"
        basis = "CDKN1A present, Cdkn1a absent"
    elif key_genes["Cdkn1a_mouse"] and not key_genes["CDKN1A_human"]:
        verdict = "mouse"
        basis = "Cdkn1a present, CDKN1A absent"
    else:
        verdict = "ambiguous"
        basis = "no decisive criterion"

    return {"gsm": gsm, "verdict": verdict, "basis": basis,
            "n_features": len(sym), "ensg": n_ensg, "ensmusg": n_ensmusg,
            "mt_human_prefix": len(human_mt), "mt_mouse_prefix": len(mouse_mt),
            "frac_upper_symbols": round(frac_upper, 4), **key_genes}


def load_counts(triplet) -> tuple:
    """返回 (cells x genes CSR, var_names)，以及 barcode 数一致性。"""
    from scipy.io import mmread
    op_m = gzip.open if str(triplet["matrix"]).endswith(".gz") else open
    with op_m(triplet["matrix"], "rb") as fh:
        X = mmread(fh)          # genes x cells
    X = sp.csr_matrix(X.T)      # cells x genes
    feat = read_features(triplet["features"])
    op_b = gzip.open if str(triplet["barcodes"]).endswith(".gz") else open
    with op_b(triplet["barcodes"], "rt") as fh:
        bcs = [ln.strip() for ln in fh if ln.strip()]
    ok = (X.shape[0] == len(bcs)) and (X.shape[1] == feat.shape[0])
    return X, feat, bcs, ok


def qc_and_downsample(X, feat, gsm, mt_prefix):
    """与 b2_01 Pass2 同口径 QC；不降采样（见文件头说明）。"""
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
    total = np.asarray(X.sum(axis=1)).ravel()
    mt_mask = feat["symbol"].str.startswith(mt_prefix).values
    mt_counts = np.asarray(X[:, mt_mask].sum(axis=1)).ravel() if mt_mask.any() else np.zeros(X.shape[0])
    pct_mt = np.where(total > 0, 100.0 * mt_counts / np.maximum(total, 1e-9), 0.0)

    keep = (n_genes > MIN_CELLS) & (n_genes < MAX_CELLS) & (pct_mt < MAX_MT) & (total > MIN_COUNTS)
    n_pre = int(keep.sum())
    Xk = X[keep]
    return Xk, feat, {"gsm": gsm, "cells_raw": int(X.shape[0]), "cells_qc": n_pre,
                      "cells_used": int(Xk.shape[0]),
                      "median_genes_qc": float(np.median(n_genes[keep])) if keep.any() else np.nan,
                      "median_pct_mt_qc": float(np.median(pct_mt[keep])) if keep.any() else np.nan}


def main() -> None:
    setup_logging("c3_run.log")
    import scanpy as sc
    import anndata as ad

    untar_if_needed()
    trip = find_triplets()

    # ---------- G0-1 物种 ----------
    spp_rows, mats, metas = [], [], []
    for _, t in trip.iterrows():
        X, feat, bcs, ok = load_counts(t)
        sc_row = species_check(feat, t["gsm"])
        sc_row["triplet_consistent"] = bool(ok)
        spp_rows.append(sc_row)
        mt_prefix = "MT-" if sc_row["mt_human_prefix"] >= sc_row["mt_mouse_prefix"] else "mt-"
        Xk, fk, meta = qc_and_downsample(X, feat, t["gsm"], mt_prefix)
        meta["tag"] = t["tag"]
        meta["mt_prefix_used"] = mt_prefix
        metas.append(meta)
        mats.append((t["gsm"], Xk, fk))
        log.info("%s (%s): raw=%d qc=%d used=%d species=%s",
                 t["gsm"], t["tag"], meta["cells_raw"], meta["cells_qc"],
                 meta["cells_used"], sc_row["verdict"])
        del X, Xk
    spp = pd.DataFrame(spp_rows)
    spp.to_csv(OUT / "c3_gate_species_check.csv", index=False, lineterminator="\n")
    pm = pd.DataFrame(metas)
    pm.to_csv(OUT / "c3_gate_qc_per_sample.csv", index=False, lineterminator="\n")

    verdicts = set(spp["verdict"])
    if verdicts == {"mouse"}:
        species_overall = "MOUSE"
    elif verdicts <= {"human"}:
        species_overall = "HUMAN"
    else:
        species_overall = "MIXED/AMBIGUOUS:" + ",".join(sorted(verdicts))

    # ---------- 若物种为鼠，直接终止 ----------
    if species_overall != "HUMAN":
        report = [f"GATE_FAIL  species={species_overall}",
                  "matrix is not demonstrably human; aborting before any expression work"]
        (OUT / "c3_gate_report.txt").write_text("\n".join(report) + "\n", encoding="utf-8", newline="\n")
        log.error("GATE_FAIL species=%s", species_overall)
        print("\n".join(report))
        return

    # ---------- 组装（8 样本都不大，直接 concat） ----------
    adatas = []
    for gsm, Xk, fk in mats:
        a = ad.AnnData(X=Xk,
                       obs=pd.DataFrame(index=[f"{gsm}-{i}" for i in range(Xk.shape[0])]),
                       var=pd.DataFrame(index=fk["symbol"].values))
        a.obs["gsm"] = gsm
        a = a[:, ~a.var_names.duplicated()].copy()
        adatas.append(a)
    adata = ad.concat(adatas, join="outer", fill_value=0, merge="same")
    log.info("concatenated: %d cells x %d genes", adata.n_obs, adata.n_vars)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # ---------- 谱系（与 b2_02 T1 同口径） ----------
    for name, genes in LINEAGE_MARKERS.items():
        gin = [g for g in genes if g in adata.var_names]
        if len(gin) >= 2:
            sc.tl.score_genes(adata, gene_list=gin, score_name=f"l_{name}")
    lcols = [c for c in adata.obs.columns if c.startswith("l_")]
    ldf = adata.obs[lcols]
    adata.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"

    fib = adata[adata.obs["lineage"] == "Fibroblast"].copy()
    log.info("fibroblasts: %d across %d samples", fib.n_obs, fib.obs["gsm"].nunique())

    # ---------- MKI67 阳性（log1p X>0，与 b2_03 同口径） ----------
    mki = fib[:, "MKI67"].X
    mki_vec = np.asarray(mki.todense()).ravel() if hasattr(mki, "todense") else np.asarray(mki).ravel()
    fib.obs["mki67_pos"] = mki_vec > 0

    # 供"照抄 1200 上限"敏感性计算：全细胞层面的 lineage 与 MKI67
    mki_all_x = adata[:, "MKI67"].X
    mki_all = np.asarray(mki_all_x.todense()).ravel() if hasattr(mki_all_x, "todense") else np.asarray(mki_all_x).ravel()
    lineage_all = adata.obs["lineage"].values
    gsm_all = adata.obs["gsm"].values
    rng = np.random.default_rng(SEED)

    def at_cap(gsm):
        idx = np.where(gsm_all == gsm)[0]
        if idx.size > DOWNSAMPLE_CAP:
            idx = rng.choice(idx, size=DOWNSAMPLE_CAP, replace=False)
        is_fib = lineage_all[idx] == "Fibroblast"
        return int(np.sum(is_fib & (mki_all[idx] <= 0)))

    # ---------- G0-2 / G0-3 逐样本 ----------
    rows = []
    for gsm, g in fib.obs.groupby("gsm"):
        nonp = g[~g["mki67_pos"]]
        idx = nonp.index
        det = {}
        for gene in ARREST_PANEL:
            if gene in fib.var_names:
                v = fib[idx, gene].X
                v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
                det[gene] = int((v > 0).sum())
            else:
                det[gene] = 0
        n_det = sum(1 for v in det.values() if v > 0)
        all_cells = int(g.shape[0])
        n_nonp = int(nonp.shape[0])
        n_cap = at_cap(gsm)
        rows.append({"gsm": gsm,
                     "fib_total": all_cells,
                     "mki67_neg_fib": n_nonp,
                     "mki67_neg_fib_at_1200cap": n_cap,
                     "mki67_pos_frac": round(float(g["mki67_pos"].mean()), 4),
                     "panel_genes_detected": n_det,
                     **{f"det_{k}": v for k, v in det.items()},
                     "gate_cells": "PASS" if n_nonp >= GATE_MIN_FIB else "FAIL",
                     "gate_panel": "PASS" if n_det >= GATE_MIN_PANEL else "FAIL"})
    per = pd.DataFrame(rows).sort_values("gsm").reset_index(drop=True)
    # NH 标签来自 GEO 样本标题（NH1/NH2/NH4）；此处仅用于闸门配额，不做表达比较
    nh_gsm = {"GSM7295148", "GSM7295149", "GSM8278603"}
    per["arm"] = per["gsm"].apply(lambda x: "nonhealer" if x in nh_gsm else "healer")
    per = per[["gsm", "arm", "fib_total", "mki67_neg_fib", "mki67_neg_fib_at_1200cap",
               "mki67_pos_frac", "panel_genes_detected",
               "det_CDKN1A", "det_CDKN2A", "det_CDKN2B", "det_TP53", "det_GLB1", "det_SERPINE1",
               "gate_cells", "gate_panel"]]
    per.to_csv(OUT / "c3_gate_per_sample.csv", index=False, lineterminator="\n")

    lineage_counts = adata.obs.groupby(["gsm", "lineage"]).size().unstack(fill_value=0)
    lineage_counts.to_csv(OUT / "c3_gate_lineage_by_sample.csv", lineterminator="\n")

    # ---------- 判定 ----------
    n_cells_pass = int((per["gate_cells"] == "PASS").sum())
    n_panel_pass = int((per["gate_panel"] == "PASS").sum())
    nh_ok = int(((per["arm"] == "nonhealer") & (per["gate_cells"] == "PASS")).sum())
    h_ok = int(((per["arm"] == "healer") & (per["gate_cells"] == "PASS")).sum())

    gate = "PASS" if (n_cells_pass == per.shape[0] and n_panel_pass == per.shape[0]) else "FAIL"
    if n_cells_pass < per.shape[0]:
        gate = "FAIL_CELLS"
    elif n_panel_pass < per.shape[0]:
        gate = "FAIL_PANEL"

    # 有效样本数决定最小可达 p：完全分离时双侧精确 MWU 的最小 p = 2 / C(n1+n2, n1)
    import math
    def min_p(n1, n2):
        if n1 < 1 or n2 < 1:
            return float("nan")
        return 2.0 / math.comb(n1 + n2, n1) if math.comb(n1 + n2, n1) else float("nan")

    p_min_full = min_p(h_ok, nh_ok)
    if nh_ok < 2 or h_ok < 2:
        gate = "FAIL_INSUFFICIENT"
    elif n_cells_pass < per.shape[0] or n_panel_pass < per.shape[0]:
        gate = "PARTIAL"
    elif p_min_full > 0.05:
        gate = "PARTIAL_NO_SIGNIFICANCE_POSSIBLE"

    lines = []
    lines.append("=" * 84)
    lines.append("GSE231643 feasibility gate (G0) — NO outcome comparison performed")
    lines.append("=" * 84)
    lines.append(f"species overall           : {species_overall}")
    for _, r in spp.iterrows():
        lines.append(f"  {r['gsm']}: {r['verdict']:<10} basis={r['basis']}")
        lines.append(f"      ENSG={r['ensg']} ENSMUSG={r['ensmusg']} MT-={r['mt_human_prefix']} mt-={r['mt_mouse_prefix']}"
                     f" CDKN1A={r['CDKN1A_human']} Cdkn1a={r['Cdkn1a_mouse']}"
                     f" frac_upper={r['frac_upper_symbols']} triplet_consistent={r['triplet_consistent']}")
    lines.append("")
    lines.append(f"samples recognised        : {per.shape[0]}")
    lines.append(f"cells after QC (total)    : {int(pm['cells_used'].sum())}")
    lines.append(f"fibroblasts (total)       : {fib.n_obs}")
    lines.append("")
    lines.append("per-sample gate  (at_1200cap = MKI67- fibroblasts if the discovery cohort's")
    lines.append("                  1,200-cell cap were copied; shown for transparency only)")
    lines.append(f"  {'GSM':<12}{'arm':<11}{'fib':>7}{'MKI67-':>8}{'cap':>7}{'MKI67+%':>9}{'panel':>7}  {'cells':<6}{'panel':<6}")
    for _, r in per.iterrows():
        lines.append(f"  {r['gsm']:<12}{r['arm']:<11}{r['fib_total']:>7}{r['mki67_neg_fib']:>8}"
                     f"{r['mki67_neg_fib_at_1200cap']:>7}{r['mki67_pos_frac']:>9.3f}"
                     f"{r['panel_genes_detected']:>7}  {r['gate_cells']:<6}{r['gate_panel']:<6}")
    lines.append("")
    lines.append(f"thresholds: MKI67- fibroblasts >= {GATE_MIN_FIB}; panel genes detected >= {GATE_MIN_PANEL}/6")
    lines.append(f"samples passing cell gate : {n_cells_pass}/{per.shape[0]}  (healer {h_ok}, nonhealer {nh_ok})")
    lines.append(f"samples passing panel gate: {n_panel_pass}/{per.shape[0]}")
    lines.append(f"effective design          : {h_ok} vs {nh_ok}   min achievable two-sided exact p = {p_min_full:.4f}")
    lines.append("")
    lines.append(f"GATE VERDICT: {gate}")
    if gate == "PASS":
        lines.append("  -> feasible: proceed to C3 outcome comparison with the prespecified endpoint")
    elif gate.startswith("PARTIAL"):
        lines.append("  -> partially feasible: fewer usable samples than planned; interpret only as")
        lines.append("     direction/consistency, and state the minimum achievable p explicitly")
    else:
        lines.append("  -> do not proceed to the outcome comparison; report as infeasible instead")

    txt = "\n".join(lines) + "\n"
    (OUT / "c3_gate_report.txt").write_text(txt, encoding="utf-8", newline="\n")
    print(txt)
    log.info("gate verdict: %s", gate)


def force_lf_log(log_name: str = "c3_run.log") -> None:
    """Windows 下 logging.FileHandler 写 CRLF；项目纪律要求 LF，收尾统一。"""
    lp = OUT / log_name
    if lp.exists():
        txt = lp.read_text(encoding="utf-8").replace("\r\n", "\n")
        lp.write_text(txt, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    try:
        main()
    finally:
        force_lf_log()
