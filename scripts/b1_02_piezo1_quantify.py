# ============================================================
# b1_02_piezo1_quantify.py — B1 核心读出：PIEZO1 亚群表达定量
# 前置：b1_01_load_qc.py 已产出 hDRG_qc_clustered.h5ad
# 任务：
#   T1. 神经亚簇注释（canonical markers，参照 Nguyen 2021 /
#       harmonized atlas 命名）
#   T2. PIEZO1 vs PIEZO2 各亚簇阳性率与表达量（决策点 D1）
#   T3. PIEZO1⁺ × 神经肽（CALCA/TAC1/NPPB）× 受体（RAMP1/TACR1）
#       共表达比例
# 统计红线：跨亚簇比较以供体（prep/donor）为单位聚合，
#           严禁把细胞当独立重复。
# 运行：python b1_02_piezo1_quantify.py
# ============================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "b1"

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b1_02")

# DRG 神经元亚类 canonical markers（执行时与 harmonized atlas 对齐后修订）
SUBTYPE_MARKERS = {
    "Nociceptor_peptidergic": ["CALCA", "TRPV1", "SCN10A", "TAC1"],
    "Nociceptor_nonpeptidergic": ["MRGPRD", "P2RX3", "TRPV1", "SCN10A"],
    "Nociceptor_pruritogen": ["NPPB", "SSTR2", "IL31RA"],
    "LTMR_Abeta": ["NEFH", "NTRK2", "PVALB"],
    "Proprioceptor": ["NTRK3", "PVALB", "NEFH"],
    "A_delta_LTMR": ["NEFL", "RET"],
    "Satellite_glia": ["SCRG1", "SOX2", "AQP1"],
    "Schwann_myelinating": ["MPZ", "PLP1", "SOX10"],
    "Immune": ["PTPRC", "LYZ"],
    "Endothelial": ["PECAM1", "VWF"],
}

NEUROPEPTIDES = ["CALCA", "TAC1", "NPPB"]
RECEPTORS = ["RAMP1", "CALCRL", "TACR1", "NTRK1"]


def main() -> None:
    import scanpy as sc

    adata = sc.read_h5ad(OUT / "hDRG_qc_clustered.h5ad")
    log.info("Loaded %d cells, %d genes", adata.n_obs, adata.n_vars)

    # ---------- T1 亚簇注释 ----------
    scores = {}
    for name, genes in SUBTYPE_MARKERS.items():
        genes_in = [g for g in genes if g in adata.var_names]
        if len(genes_in) >= 2:
            sc.tl.score_genes(adata, gene_list=genes_in, score_name=f"score_{name}")
            scores[name] = f"score_{name}"

    score_cols = list(scores.values())
    adata.obs["annot"] = (
        adata.obs[score_cols].idxmax(axis=1).str.replace("score_", "", regex=False)
    )
    # 均一化置信度：最高分与次高分差 < 0.2 视为 ambiguous
    s = adata.obs[score_cols]
    top2 = s.apply(lambda r: r.nlargest(2).diff().abs().iloc[1], axis=1)
    adata.obs.loc[top2 < 0.2, "annot"] = "Ambiguous"
    adata.obs["annot"].value_counts().to_csv(OUT / "annotation_counts.csv", lineterminator="\n")
    log.info("Annotation summary:\n%s", adata.obs["annot"].value_counts().to_string())

    # ---------- T2 PIEZO1 vs PIEZO2 定量（决策点 D1） ----------
    sc.pl.dotplot(adata, var_names=["PIEZO1", "PIEZO2"] + NEUROPEPTIDES + RECEPTORS,
                  groupby="annot", save="_b1_piezo_dotplot.png", show=False)

    q = []
    for m in ["PIEZO1", "PIEZO2"]:
        if m not in adata.raw.var_names:
            continue
        expr = adata.raw[:, m].X
        vec = np.asarray(expr.todense()).ravel() if hasattr(expr, "todense") else np.asarray(expr).ravel()
        pos = pd.Series((vec > 0).astype(float), index=adata.obs_names)
        tmp = pd.DataFrame({"gene": m, "annot": adata.obs["annot"].values,
                            "prep": adata.obs["prep_id"].values,
                            "positive": pos.values})
        q.append(tmp)
    qdf = pd.concat(q)
    # 统计单位 = prep（供体×制备），细胞取均值后再汇总
    per_prep = (qdf.groupby(["gene", "annot", "prep"])["positive"].mean()
                .reset_index())
    per_prep.to_csv(OUT / "D1_piezo_positive_per_prep.csv", index=False, lineterminator="\n")
    final = (per_prep.groupby(["gene", "annot"])["positive"]
             .agg(["mean", "std", "count"]).round(4))
    final.to_csv(OUT / "D1_piezo_positive_summary.csv", lineterminator="\n")
    log.info("D1 summary:\n%s", final.to_string())

    # ---------- T3 共表达（决策点 D1 辅助） ----------
    raw = adata.raw
    def gene_pos(g: str) -> np.ndarray | None:
        if g not in raw.var_names:
            return None
        X = raw[:, g].X
        v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
        return v > 0

    co = []
    for npg in NEUROPEPTIDES:
        v1 = gene_pos("PIEZO1"); v2 = gene_pos(npg)
        if v1 is None or v2 is None:
            continue
        both = (v1 & v2)
        denom = v1.sum()
        if denom > 0:
            for rec in RECEPTORS:
                vr = gene_pos(rec)
                co.append({"peptide": npg, "receptor": rec,
                           "piezo1_pos_n": int(denom),
                           "piezo1_peptide_both_n": int(both.sum()),
                           "piezo1_peptide_receptor_all3_n":
                               int((both & (vr > 0)).sum()) if vr is not None else np.nan})
    if co:
        pd.DataFrame(co).to_csv(OUT / "D1_coexpression_piezo1_neuropeptides.csv", index=False, lineterminator="\n")
        log.info("Co-expression table written.")

    adata.write_h5ad(OUT / "hDRG_annotated.h5ad")
    log.info("DONE b1_02")


if __name__ == "__main__":
    main()
