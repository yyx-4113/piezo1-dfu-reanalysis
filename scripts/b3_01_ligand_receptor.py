# ============================================================
# b3_01_ligand_receptor.py — B3：神经肽-成纤维细胞配体-受体推断
# 设计（诚实声明）：跨数据集（DRG 胞体 × DFU 皮肤成纤维细胞）
#   只做配体-受体共表达匹配（CellPhoneDB 风格简化版），
#   结果为优先级排序假设，非细胞间通讯的直接证明。
# 输入：output/b1/hDRG_annotated.h5ad（神经侧）
#       output/b2/DFU_fibroblasts_annotated.h5ad（靶细胞侧）
# 输出：D3 交互优先级表 + 受体在 Piezo1± 成纤维细胞的分布
# 运行：python b3_01_ligand_receptor.py
# ============================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "b3"
OUT.mkdir(parents=True, exist_ok=True)
B1 = PROJ / "output" / "b1"
B2 = PROJ / "output" / "b2"

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b3_01")

# 简化 LR 对（神经肽/神经营养因子轴；来源：Curated，CellPhoneDB 对齐待核）
LR_PAIRS = [
    ("CALCA", ["RAMP1", "CALCRL"], "CGRP"),
    ("TAC1", ["TACR1"], "Substance P"),
    ("NPPB", ["NPR3"], "NPPB"),
    ("NGF", ["NTRK1"], "NGF"),
    ("BDNF", ["NTRK2"], "BDNF"),
    ("GDNF", ["GFRA1", "RET"], "GDNF"),
    ("VGF", ["NTRK2", "NTRK1"], "VGF"),
]


def pos_vec(adata, gene):
    if gene not in adata.var_names:
        return None
    X = adata[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v > 0


def mean_vec(adata, gene):
    if gene not in adata.var_names:
        return None
    X = adata[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v


def main() -> None:
    drg = sc.read_h5ad(B1 / "hDRG_annotated.h5ad")
    fib = sc.read_h5ad(B2 / "DFU_fibroblasts_annotated.h5ad")
    log.info("DRG cells: %d | fibroblasts: %d", drg.n_obs, fib.n_obs)

    # 神经侧：PIEZO1+ 神经元亚群中各配体的阳性率（仅神经元 annot）
    neuron_mask = drg.obs["annot"].str.contains("Nociceptor|LTMR|A_delta|Proprioceptor")
    pz = pos_vec(drg, "PIEZO1")
    neurons = drg[neuron_mask].copy()
    pz_n = pz[neuron_mask]

    rows = []
    for lig, recs, name in LR_PAIRS:
        lv = pos_vec(neurons, lig)
        if lv is None:
            log.warning("ligand %s absent in DRG", lig)
            continue
        piezo1_pos_n = int(pz_n.sum())
        both = int((lv & pz_n).sum())
        for r in recs:
            rv_f = mean_vec(fib, r)
            rv_f = rv_f if rv_f is not None else np.full(fib.n_obs, np.nan)
            rec_pos = rv_f > 0
            rows.append({
                "ligand": lig, "pathway": name, "receptor": r,
                "drn_piezo1_pos_n": piezo1_pos_n,
                "drn_piezo1_ligand_both_n": both,
                "drn_piezo1_ligand_both_frac": round(both / max(piezo1_pos_n, 1), 3),
                "fib_receptor_pos_frac": round(float(rec_pos.mean()), 3),
                "fib_receptor_mean_log1p": round(float(np.nanmean(rv_f)), 3),
            })
    lr = pd.DataFrame(rows)
    lr.to_csv(OUT / "D3_ligand_receptor_priority.csv", index=False, lineterminator="\n")
    log.info("D3 table:\n%s", lr.to_string(index=False))

    # 受体在 Piezo1± 成纤维细胞中的表达（按亚簇）
    pz_f = pos_vec(fib, "PIEZO1")
    fib.obs["piezo1_pos"] = pz_f
    recs_all = sorted({r for _, recs, _ in LR_PAIRS for r in recs})
    recs_in = [r for r in recs_all if r in fib.var_names]
    per = (fib.obs[["fib_leiden", "condition", "piezo1_pos", "gsm"]]
           .join(pd.DataFrame(
               {r: mean_vec(fib, r) for r in recs_in}, index=fib.obs_names)))
    rec_sub = per.groupby(["fib_leiden", "piezo1_pos"])[recs_in].mean().round(3)
    rec_sub.to_csv(OUT / "D3_receptor_by_subcluster_piezo1.csv", lineterminator="\n")
    log.info("Receptor expression by subcluster x piezo1:\n%s", rec_sub.to_string())

    # 样本级配对：Piezo1+ vs Piezo1- 成纤维细胞受体表达（RAMP1 为 CGRP 受体核心）
    for r in recs_in:
        per[f"{r}_pos"] = per[r] > 0
    paired = per.groupby(["gsm", "piezo1_pos"])[recs_in].mean().reset_index()
    piv = paired.pivot(index="gsm", columns="piezo1_pos", values=recs_in)
    piv.columns = [f"{a}_{'pos' if b else 'neg'}" for a, b in piv.columns]
    piv = piv.dropna()
    piv.to_csv(OUT / "D3_receptor_paired_per_sample.csv", lineterminator="\n")
    from scipy.stats import wilcoxon
    for r in recs_in:
        c = f"{r}_pos" if f"{r}_pos" in piv.columns else None
        if c and f"{r}_neg" in piv.columns:
            w = wilcoxon(piv[f"{r}_pos"], piv[f"{r}_neg"])
            log.info("%s expression Piezo1+ vs Piezo1- (paired, per sample): stat=%.1f p=%.4f",
                     r, w.statistic, w.pvalue)

    log.info("DONE b3_01")


if __name__ == "__main__":
    main()
