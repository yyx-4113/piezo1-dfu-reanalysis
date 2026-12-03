# ============================================================
# g1_01_gene_set_robustness.py — G1 打分语义审计（主分析）
# 问题：发现队列 S3（arrest 程序在 nonhealer 降低，q=0.028）
#       是否依赖 6 基因集的选择？
# 设计（预注册，见 g1_report.md）：
#   V0  原 6 基因集重算 — 必须逐位复现存档 s_cell_cycle_arrest
#       （maxabsdiff == 0）与存档 S3 检验（U/p 与
#       D2s_sensitivity_summary.csv 断言一致），否则终止。
#   V1-V3 三套独立衰老基因集（msigdbr 7.5.1 官方数据 +
#       SenMayo v2023.2 官方 125 基因）：SenMayo / GOBP /
#       REACTOME。
#   V4-V9 原 6 基因 leave-one-out（6 变体）。
#   N1  size-matched 随机零分布：200 个 6 基因随机签名
#       （检出率 ≥1% 池，排除原 6 基因），同一流程。
# 检验：每变体 per-sample 均值（MKI67−/簇9 以外成纤维细胞，
#   14 个 DFU 样本），精确双侧 MWU（9H vs 5NH），
#   rb = 2*U_healer/(9*5) - 1（正 = healer 高）。
# 判定门（GO1 方向 / GO2 显著性 / GO3 非零效应证据）见报告。
# 运行：python g1_01_gene_set_robustness.py
# ============================================================

import hashlib
import json
import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import false_discovery_control, mannwhitneyu

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():  # 可移植回退：仓库根目录（scripts/ 的上一级）
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "g1"
GS = OUT / "gene_sets"
OUT.mkdir(parents=True, exist_ok=True)

B2 = PROJ / "output" / "b2"
D2S = B2 / "D2s_sensitivity_summary.csv"

N_HEAL, N_NH = 9, 5
ORIG6 = ["CDKN1A", "CDKN2A", "CDKN2B", "TP53", "GLB1", "SERPINE1"]
N_NULL = 200

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    handlers=[logging.StreamHandler(),
              logging.FileHandler(OUT / "g1_run.log", mode="w", encoding="utf-8")])
log = logging.getLogger("g1_01")


def force_lf(path: Path) -> None:
    """Windows 下强制 LF（项目纪律）。"""
    p = Path(path)
    if p.exists():
        data = p.read_bytes().replace(b"\r\n", b"\n")
        p.write_bytes(data)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rb_from(U_nh: float) -> float:
    """c3 同一约定：rb = 2*U_healer/(n_h*n_nh) - 1；正 = healer 高。"""
    return 2.0 * (N_HEAL * N_NH - U_nh) / (N_HEAL * N_NH) - 1.0


def test_score(fib: sc.AnnData, col: str) -> dict:
    """MKI67−（且非簇9）成纤维细胞 per-sample 均值 → 9H vs 5NH 精确双侧 MWU。"""
    mki = fib[:, "MKI67"].X
    mki_v = np.asarray(mki.todense()).ravel() if hasattr(mki, "todense") else np.asarray(mki).ravel()
    prolif = (mki_v > 0) | (fib.obs["fib_leiden"].astype(str) == "9")
    np_mask = ~prolif.to_numpy() if hasattr(prolif, "to_numpy") else np.asarray(prolif)
    dfu_mask = fib.obs["condition"].isin(["DFU_healer", "DFU_nonhealer"]).to_numpy()
    sel = fib[np_mask & dfu_mask].copy()
    per = sel.obs.groupby(["gsm", "condition"])[col].mean().reset_index()
    if per["gsm"].nunique() != N_HEAL + N_NH:
        raise SystemExit(f"expected 14 DFU samples, got {per['gsm'].nunique()}")
    h = per.loc[per.condition == "DFU_healer", col].to_numpy()
    nh = per.loc[per.condition == "DFU_nonhealer", col].to_numpy()
    U, p = mannwhitneyu(nh, h, alternative="two-sided")
    return dict(U_nh=float(U), p=float(p), rb=rb_from(float(U)),
                mean_healer=float(h.mean()), mean_nonhealer=float(nh.mean()),
                median_healer=float(np.median(h)), median_nonhealer=float(np.median(nh)))


def main() -> None:
    # ---------- 0. 存档断言：q 只能取自权威表 ----------
    arch = pd.read_csv(D2S)
    s3 = arch.loc[arch.test == "S3_arrest_nonprolif_nonhealer_vs_healer"]
    if len(s3) != 1:
        raise SystemExit("S3 row not found in D2s_sensitivity_summary.csv")
    s3 = s3.iloc[0]
    archived = dict(U=float(s3["statistic"]), p=float(s3["p"]),
                    q=float(s3["q_BH"]), med_h=float(s3["median_healer"]),
                    med_nh=float(s3["median_nonhealer"]))
    log.info("Archived S3: U=%.1f p=%.6f q=%.4f medH=%.4f medNH=%.4f",
             archived["U"], archived["p"], archived["q"], archived["med_h"], archived["med_nh"])

    # ---------- 1. 载入 ----------
    fib = sc.read_h5ad(B2 / "DFU_fibroblasts_annotated.h5ad")
    log.info("Fibroblasts: %d cells, %d genes, %d samples",
             fib.n_obs, fib.n_vars, fib.obs["gsm"].nunique())
    if fib.obs["condition"].isin(["DFU_healer", "DFU_nonhealer"]).sum() == 0:
        raise SystemExit("no DFU condition labels in h5ad")

    # ---------- 2. V0 复现门：原 6 基因打分必须逐位一致 ----------
    genes_in = [g for g in ORIG6 if g in fib.var_names]
    if len(genes_in) != len(ORIG6):
        raise SystemExit(f"ORIG6 missing from var_names: {set(ORIG6) - set(fib.var_names)}")
    sc.tl.score_genes(fib, gene_list=genes_in, score_name="s_g1_orig6",
                      ctrl_size=50, random_state=0)
    stored = fib.obs["s_cell_cycle_arrest"].to_numpy(dtype=float)
    recomputed = fib.obs["s_g1_orig6"].to_numpy(dtype=float)
    maxdiff = float(np.max(np.abs(stored - recomputed)))
    rho = float(np.corrcoef(stored, recomputed)[0, 1])
    log.info("V0 reproduction: maxabsdiff=%.3e, rho=%.6f", maxdiff, rho)
    if maxdiff > 1e-12:
        raise SystemExit(f"V0 gate FAIL: recomputed score differs (maxabsdiff={maxdiff})")
    v0 = test_score(fib, "s_g1_orig6")
    log.info("V0 test: U=%.1f p=%.6f rb=%.3f", v0["U_nh"], v0["p"], v0["rb"])
    if abs(v0["U_nh"] - archived["U"]) > 1e-9 or abs(v0["p"] - archived["p"]) > 1e-12:
        raise SystemExit(f"V0 gate FAIL: test stats differ from archive "
                         f"(U {v0['U_nh']} vs {archived['U']}, p {v0['p']} vs {archived['p']})")
    log.info("V0 gate PASS: archived S3 reproduced exactly")

    # ---------- 3. 变体基因集 ----------
    sets = {}
    # 3a. SenMayo v2023.2（官方 125 基因，含 CCL3L1；v2025.1 缺失已核实）
    with open(GS / "SAUL_SEN_MAYO.v2023.2.Hs.gmt") as f:
        parts = f.readline().rstrip("\n").split("\t")
        sets["senmayo_125"] = parts[2:]
    # 3b. msigdbr 官方导出
    msig = pd.read_csv(GS / "gene_sets_from_msigdbr.csv")
    symcol = "gene_symbol" if "gene_symbol" in msig.columns else "human_gene_symbol"
    for name in ["GOBP_CELLULAR_SENESCENCE", "REACTOME_CELLULAR_SENESCENCE"]:
        sets[name.lower()] = sorted(msig.loc[msig.gs_name == name, symcol].unique())
    sets["orig6"] = list(ORIG6)

    # ---------- 4. 变体检验 ----------
    rows = []
    for name, genes in sets.items():
        gi = [g for g in genes if g in fib.var_names]
        if len(gi) < 3:
            raise SystemExit(f"{name}: only {len(gi)} genes in data")
        col = f"s_g1_{name}"
        sc.tl.score_genes(fib, gene_list=gi, score_name=col, ctrl_size=50, random_state=0)
        r = test_score(fib, col)
        rows.append(dict(variant=name, source=("orig" if name == "orig6" else "published"),
                         n_genes_requested=len(genes), n_genes_in_data=len(gi),
                         U_nh=r["U_nh"], p=r["p"], rb=r["rb"],
                         mean_healer=r["mean_healer"], mean_nonhealer=r["mean_nonhealer"],
                         median_healer=r["median_healer"], median_nonhealer=r["median_nonhealer"],
                         direction=("healer_higher" if r["rb"] > 0 else "nonhealer_higher")))
        log.info("V %s: %d/%d genes, U=%.1f p=%.6f rb=%.3f (H %.4f vs NH %.4f)",
                 name, len(gi), len(genes), r["U_nh"], r["p"], r["rb"],
                 r["mean_healer"], r["mean_nonhealer"])

    # 4b. leave-one-out
    for drop in ORIG6:
        loo = [g for g in ORIG6 if g != drop]
        col = f"s_g1_loo_{drop}"
        sc.tl.score_genes(fib, gene_list=loo, score_name=col, ctrl_size=50, random_state=0)
        r = test_score(fib, col)
        rows.append(dict(variant=f"loo_{drop}", source="loo",
                         n_genes_requested=5, n_genes_in_data=5,
                         U_nh=r["U_nh"], p=r["p"], rb=r["rb"],
                         mean_healer=r["mean_healer"], mean_nonhealer=r["mean_nonhealer"],
                         median_healer=r["median_healer"], median_nonhealer=r["median_nonhealer"],
                         direction=("healer_higher" if r["rb"] > 0 else "nonhealer_higher")))
        log.info("LOO -%s: p=%.6f rb=%.3f", drop, r["p"], r["rb"])

    summ = pd.DataFrame(rows)
    fam = summ[summ["source"].isin(["published", "orig"])]["p"].to_numpy()
    qmap = dict(zip(summ[summ["source"].isin(["published", "orig"])]["variant"],
                    false_discovery_control(fam, method="bh")))
    summ["q_BH_variant_family"] = summ["variant"].map(qmap)
    summ.to_csv(OUT / "g1_variant_summary.csv", index=False, lineterminator="\n")

    # ---------- 5. 随机零分布 ----------
    X = fib.X
    detect = np.asarray((X > 0).sum(axis=0)).ravel() / fib.n_obs
    pool = np.where(detect >= 0.01)[0]
    pool = np.array([g for g in pool if fib.var_names[g] not in ORIG6])
    log.info("Null pool: %d genes (detected in >=1%% of fibroblasts, excl. ORIG6)", len(pool))
    rng = np.random.default_rng(12345)
    null_rows = []
    for i in range(N_NULL):
        pick = rng.choice(pool, size=6, replace=False)
        gl = [fib.var_names[g] for g in pick]
        sc.tl.score_genes(fib, gene_list=gl, score_name="s_g1_null", ctrl_size=50,
                          random_state=0)
        r = test_score(fib, "s_g1_null")
        null_rows.append(dict(draw=i, p=r["p"], rb=r["rb"]))
        if (i + 1) % 50 == 0:
            log.info("null draws %d/%d done", i + 1, N_NULL)
    nul = pd.DataFrame(null_rows)
    nul.to_csv(OUT / "g1_random_null.csv", index=False, lineterminator="\n")
    rb0 = float(summ.loc[summ.variant == "orig6", "rb"].iloc[0])
    emp_two = float((nul["rb"].abs() >= abs(rb0)).mean())
    emp_same = float((nul["rb"] >= rb0).mean())
    with open(OUT / "g1_null_summary.txt", "w", newline="\n") as f:
        f.write("G1 random null (200 draws, 6-gene signatures, same pipeline)\n")
        f.write("pool: genes detected in >=1% fibroblasts, ORIG6 excluded, seed 12345\n")
        f.write(f"orig6 rb = {rb0:.4f}\n")
        f.write(f"null |rb| >= |rb_orig| (two-sided empirical p) = {emp_two:.4f}\n")
        f.write(f"null rb >= rb_orig (one-sided, same direction) = {emp_same:.4f}\n")
        f.write(f"null rb quantiles: 5%={nul.rb.quantile(.05):.4f} "
                f"50%={nul.rb.quantile(.5):.4f} 95%={nul.rb.quantile(.95):.4f}\n")
    log.info("Null: two-sided empirical p=%.4f, one-sided=%.4f", emp_two, emp_same)

    # ---------- 6. provenance ----------
    prov = dict(
        script="g1_01_gene_set_robustness.py",
        archived_primary=dict(source="bioinfo/output/b2/D2s_sensitivity_summary.csv:S3",
                              **archived),
        v0_reproduction=dict(maxabsdiff=maxdiff, rho=rho, gate="PASS"),
        gene_sets={
            "senmayo_125": dict(file="SAUL_SEN_MAYO.v2023.2.Hs.gmt",
                                sha256=sha256(GS / "SAUL_SEN_MAYO.v2023.2.Hs.gmt"),
                                origin="MSigDB v2023.2 mirror (125 genes incl. CCL3L1; "
                                       "v2025.1 drops CCL3L1; published set = 125, "
                                       "Saul D et al. Nat Commun 2022, PMID 35974106, "
                                       "DOI 10.1038/s41467-022-32552-1)"),
            "gobp_cellular_senescence": dict(source="msigdbr 7.5.1 (MSigDB official, offline)"),
            "reactome_cellular_senescence": dict(source="msigdbr 7.5.1 (MSigDB official, offline)"),
            "orig6": dict(source="bioinfo/scripts/b2_02_fibroblast_senescence.py:SENESCENCE_PANEL"),
        },
        test=dict(unit="per-sample mean over MKI67- (non-cluster-9) fibroblasts",
                  samples=f"9 healer vs 5 nonhealer (GSE165816, downsampled main analysis)",
                  test="exact two-sided Mann-Whitney; rb = 2*U_healer/45 - 1"),
        null=dict(n_draws=N_NULL, seed=12345, two_sided_emp_p=emp_two, one_sided_emp_p=emp_same),
    )
    with open(OUT / "g1_provenance.json", "w", newline="\n") as f:
        json.dump(prov, f, indent=2, ensure_ascii=False)
    force_lf(OUT / "g1_provenance.json")

    for f_ in ["g1_variant_summary.csv", "g1_random_null.csv", "g1_null_summary.txt",
               "g1_run.log"]:
        force_lf(OUT / f_)
    log.info("DONE g1_01")


if __name__ == "__main__":
    main()
