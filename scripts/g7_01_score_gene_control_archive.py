# ============================================================
# g7_01_score_gene_control_archive.py — 存档 score_genes 的对照基因清单
#
# 审计背景（R1-BIO-01 遗留）：稿件用 sc.tl.score_genes 计算衰老/arrest 打分，
# 该函数把每个基因按表达量分箱后，从同箱里随机抽 ctrl_size 个"对照基因"，
# 打分 = 基因集均值 − 对照均值。打分依赖这批对照基因，但 scanpy 只把它们
# 用在计算里、不落盘，因此此前只能说明"代码 pinned 可复现"，无法给出清单。
#
# 本脚本不重新实现抽样（重实现 = 换一种方式猜测），而是把 scanpy 内部的
# _score_genes_bins 就地包一层，在 score_genes 正常跑的过程中把每次实际
# yield 出来的对照基因记录下来 —— 记录的就是算分时真正用的那批基因。
#
# 覆盖范围（全部是进入稿件数字的基因集）：
#   b2 面板 4 个：cell_cycle_arrest(6) / SASP(14) / YAP_targets(5) / piezo(1)
#   g1 变体 10 个：orig6、SenMayo v2023.2(125)、GOBP、REACTOME、6 个 leave-one-out
#   （g1 的 200 次随机零分布签名由 seed 12345 + g1_random_null.csv 决定，
#    其对照基因可按同一规则用本脚本的 spy 复现，不单独存档，见 README）
#
# 验证门（任一不过即终止）：
#   V1  b2 四个面板：用本次对照基因重算的分 vs h5ad 里存档的 s_* 逐细胞 maxabsdiff == 0
#   V2  g1 十个变体：per-sample 均值（MKI67−、非簇 9、14 个 DFU 样本）与
#       g1_variant_summary.csv 的 mean_healer / mean_nonhealer 逐位一致
#   V3  每个基因集的对照基因与基因集本身不相交（ctrl_as_ref=True 的语义）
#
# 输出（bioinfo/output/g7/）：
#   g7_control_genes.csv        长表：gene_set, bin, ctrl_rank, control_gene
#   g7_control_gene_sets.txt    每个基因集一行，空格分隔（可直接 grep 单个基因）
#   g7_summary.csv              每个基因集的基因数、对照基因数、分箱数、V1/V2 结果
#   g7_provenance.json          scanpy/numpy 版本、h5ad 与输入文件的 sha256、seed 约定
#
# 运行：python g7_01_score_gene_control_archive.py
# 说明：所有打分为预测性转录组读数，蛋白层面结论需湿实验（PAI-1/SERPINE1 共染）验证。
# ============================================================

import hashlib
import importlib.metadata
import json
import logging
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.tools._score_genes as sgmod
from scipy.stats import mannwhitneyu

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "g7"
OUT.mkdir(parents=True, exist_ok=True)

B2 = PROJ / "output" / "b2"
G1 = PROJ / "output" / "g1"
GS = G1 / "gene_sets"

CTRL_SIZE = 50          # b2 的 score() 与 g1 各变体实际使用的值（V0 门已证明默认值同此）
RANDOM_STATE = 0
N_BINS = 25             # scanpy 默认
N_HEAL, N_NH = 9, 5

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
    handlers=[logging.StreamHandler(),
              logging.FileHandler(OUT / "g7_run.log", mode="w", encoding="utf-8")])
log = logging.getLogger("g7_01")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------- 对照基因捕获
CAPTURED: list[list[pd.Index]] = []
_orig_bins = sgmod._score_genes_bins


def _spy(*args, **kwargs):
    """转调 scanpy 的 _score_genes_bins，只把实际 yield 的 bins 记下来。"""
    bins = list(_orig_bins(*args, **kwargs))
    CAPTURED.append(bins)
    yield from bins


def b2_panels() -> dict[str, list[str]]:
    """b2_02 里面板定义的唯一来源，直接读该脚本的常量，不在此复制一份。"""
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "b2_02_mod", PROJ / "scripts" / "b2_02_fibroblast_senescence.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return {k: [g for g in v] for k, v in mod.SENESCENCE_PANEL.items()}


def g1_variants() -> dict[str, list[str]]:
    """g1 的 10 个变体：三套已发表基因集 + orig6 + 6 个 leave-one-out。"""
    with open(GS / "SAUL_SEN_MAYO.v2023.2.Hs.gmt") as f:
        sets = {"senmayo_125": f.readline().rstrip("\n").split("\t")[2:]}
    msig = pd.read_csv(GS / "gene_sets_from_msigdbr.csv")
    symcol = "gene_symbol" if "gene_symbol" in msig.columns else "human_gene_symbol"
    for name in ["GOBP_CELLULAR_SENESCENCE", "REACTOME_CELLULAR_SENESCENCE"]:
        sets[name.lower()] = sorted(msig.loc[msig.gs_name == name, symcol].unique())
    return sets


def per_sample_means(fib, col: str):
    """g1 的 test_score 同一口径：MKI67−（且非簇 9）成纤维细胞 → 14 个 DFU 样本均值。"""
    mki = fib[:, "MKI67"].X
    mki_v = np.asarray(mki.todense()).ravel() if hasattr(mki, "todense") else np.asarray(mki).ravel()
    prolif = (mki_v > 0) | (fib.obs["fib_leiden"].astype(str) == "9").to_numpy()
    dfu = fib.obs["condition"].isin(["DFU_healer", "DFU_nonhealer"]).to_numpy()
    sel = fib[~prolif & dfu]
    per = sel.obs.groupby(["gsm", "condition"])[col].mean().reset_index()
    h = per.loc[per.condition == "DFU_healer", col].to_numpy()
    nh = per.loc[per.condition == "DFU_nonhealer", col].to_numpy()
    U, p = mannwhitneyu(nh, h, alternative="two-sided")
    return dict(n_samples=int(per["gsm"].nunique()), mean_healer=float(h.mean()),
                mean_nonhealer=float(nh.mean()), U_nh=float(U), p=float(p))


def main() -> None:
    fib = sc.read_h5ad(B2 / "DFU_fibroblasts_annotated.h5ad")
    log.info("fibroblasts: %d cells, %d genes, %d samples",
             fib.n_obs, fib.n_vars, fib.obs["gsm"].nunique())

    panels = b2_panels()
    orig6 = panels["cell_cycle_arrest"]
    variants = g1_variants()

    jobs: list[tuple[str, str, list[str]]] = []          # (group, name, genes)
    for name, genes in panels.items():
        jobs.append(("b2", name, genes))
    jobs.append(("g1", "orig6", orig6))
    for name, genes in variants.items():
        jobs.append(("g1", name, genes))
    for drop in orig6:
        jobs.append(("g1", f"loo_{drop}", [g for g in orig6 if g != drop]))

    g1ref = pd.read_csv(G1 / "g1_variant_summary.csv").set_index("variant")

    long_rows, summary, txt_lines = [], [], []
    sgmod._score_genes_bins = _spy
    try:
        for group, name, genes in jobs:
            present = [g for g in genes if g in fib.var_names]
            if len(present) < 1:
                raise SystemExit(f"{name}: no genes present")
            col = f"s_g7_{name}"
            CAPTURED.clear()
            sc.tl.score_genes(fib, gene_list=present, score_name=col,
                              ctrl_size=CTRL_SIZE, random_state=RANDOM_STATE)
            if len(CAPTURED) != 1:
                raise SystemExit(f"{name}: expected exactly one score_genes call, got {len(CAPTURED)}")
            bins = CAPTURED[0]
            ctrl = [g for b in bins for g in b]
            if len(set(ctrl)) != len(ctrl):
                raise SystemExit(f"{name}: duplicate control gene across bins")
            if set(ctrl) & set(present):
                raise SystemExit(f"{name}: control genes overlap the gene set")

            for bi, b in enumerate(bins):
                for rank, g in enumerate(b, start=1):
                    long_rows.append(dict(gene_set=name, group=group, bin=bi,
                                          ctrl_rank=rank, control_gene=g))
            txt_lines.append(f"{name}\t{len(present)}\t{len(ctrl)}\t" + " ".join(ctrl))

            row = dict(gene_set=name, group=group, n_genes_requested=len(genes),
                       n_genes_in_data=len(present), n_bins_used=len(bins),
                       n_control_genes=len(ctrl), ctrl_size=CTRL_SIZE,
                       random_state=RANDOM_STATE, n_bins_param=N_BINS)

            # ---- V1: b2 面板必须逐细胞复现存档打分
            if group == "b2":
                stored = fib.obs[f"s_{name}"].to_numpy(dtype=float)
                got = fib.obs[col].to_numpy(dtype=float)
                maxdiff = float(np.max(np.abs(stored - got)))
                row["v1_maxabsdiff_vs_stored"] = maxdiff
                if maxdiff > 1e-12:
                    raise SystemExit(f"V1 FAIL {name}: maxabsdiff={maxdiff:.3e}")
                log.info("V1 %-18s maxabsdiff=%.1e  controls=%d/%d bins",
                         name, maxdiff, len(ctrl), len(bins))

            # ---- V2: g1 变体必须复现 g1_variant_summary 的 per-sample 均值
            if group == "g1":
                stats = per_sample_means(fib, col)
                ref = g1ref.loc[name]
                dh = abs(stats["mean_healer"] - float(ref["mean_healer"]))
                dn = abs(stats["mean_nonhealer"] - float(ref["mean_nonhealer"]))
                d_max = max(dh, dn)
                row.update(v2_n_samples=stats["n_samples"],
                           v2_mean_healer=stats["mean_healer"],
                           v2_mean_nonhealer=stats["mean_nonhealer"],
                           v2_maxabsdiff_vs_g1=d_max,
                           v2_U_nh=stats["U_nh"], v2_p=stats["p"],
                           g1_mean_healer=float(ref["mean_healer"]),
                           g1_mean_nonhealer=float(ref["mean_nonhealer"]),
                           g1_U_nh=float(ref["U_nh"]), g1_p=float(ref["p"]))
                if d_max > 1e-9:
                    raise SystemExit(f"V2 FAIL {name}: mean diff {d_max:.3e}")
                if abs(stats["U_nh"] - float(ref["U_nh"])) > 1e-9 or abs(stats["p"] - float(ref["p"])) > 1e-12:
                    raise SystemExit(f"V2 FAIL {name}: test stats differ from g1 output")
                log.info("V2 %-18s dmax=%.1e  U=%.1f p=%.6f  controls=%d/%d bins",
                         name, d_max, stats["U_nh"], stats["p"], len(ctrl), len(bins))

            summary.append(row)
    finally:
        sgmod._score_genes_bins = _orig_bins

    pd.DataFrame(long_rows).to_csv(OUT / "g7_control_genes.csv", index=False, lineterminator="\n")
    (OUT / "g7_control_gene_sets.txt").write_text("\n".join(txt_lines) + "\n",
                                                  encoding="utf-8", newline="\n")
    pd.DataFrame(summary).to_csv(OUT / "g7_summary.csv", index=False, lineterminator="\n")

    prov = dict(
        script="g7_01_score_gene_control_archive.py",
        scanpy_version=importlib.metadata.version("scanpy"),
        numpy_version=np.__version__,
        adata="bioinfo/output/b2/DFU_fibroblasts_annotated.h5ad",
        adata_sha256=sha256(B2 / "DFU_fibroblasts_annotated.h5ad"),
        convention=dict(function="scanpy.tl.score_genes", ctrl_size=CTRL_SIZE,
                        random_state=RANDOM_STATE, n_bins=N_BINS, ctrl_as_ref=True,
                        gene_pool="adata.var_names", layer="X (log1p)"),
        captured_by="in-place wrapper around scanpy.tools._score_genes._score_genes_bins",
        gates=dict(V1="b2 panels reproduce archived s_* exactly (maxabsdiff == 0)",
                   V2="g1 variants reproduce g1_variant_summary per-sample means",
                   V3="control genes disjoint from the gene set"),
        null_draws="not archived; reproducible from seed 12345 + g1_random_null.csv via this script",
    )
    (OUT / "g7_provenance.json").write_text(
        json.dumps(prov, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")

    log.info("DONE: %d gene sets, %d control-gene rows", len(summary), len(long_rows))


if __name__ == "__main__":
    main()
