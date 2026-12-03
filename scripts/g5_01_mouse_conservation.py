# ============================================================
# g5_01_mouse_conservation.py — G5：跨物种保守性（GSE326622 小鼠创面 scRNA）
# 数据：GSE326622（Berryman KS et al., J Invest Dermatol 2026 Oct;
#       PMID 41997300；Gurtner 组）。C57BL/6 小鼠全层切除创面，
#       3 组 × POD0/2/7/30：N-DB（WT 非糖尿病）/ P-DB（高脂饮食）
#       / G-DB（leptin 受体缺陷）。12 样本 MTX/TSV（RAW.tar ~1.1 GB）。
# 注意：原 c3 计划把 GSE280992 标为 "mouse scRNA" 是错的（实为
#       大鼠 bulk RNA-seq，PRP 模型）；本分析改用本数据集。
# 目标（保守性检验，无愈合结局 → 全部为描述性 + 样本内配对检验）：
#   A. 物种/QC 闸门（mm10 符号、mt- 前缀、成纤维细胞数）
#   B. 小鼠成纤维细胞中 Piezo1+ 比例按 组×POD
#   C. Piezo1 × Cdkn2a/Serpine1/Cdkn1a 逐样本 per-cell Spearman
#      （非增殖成纤维，Mki67-），与人类发现队列同口径对拍
#   D. 样本内配对：Piezo1+ vs Piezo1- 的 Serpine1 均值
#      （Wilcoxon signed-rank，12 样本）
#   E. 人类对照：同一套 per-cell Spearman 在发现队列成纤维上重算
# 运行：python g5_01_mouse_conservation.py
# ============================================================

import logging
import os
import tarfile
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
OUT = PROJ / "output" / "g5"
OUT.mkdir(parents=True, exist_ok=True)
B2 = PROJ / "output" / "b2"
TAR = DATA / "GSE326622_RAW.tar"
EX = DATA / "GSE326622_extracted"

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.StreamHandler(),
                              logging.FileHandler(OUT / "g5_run.log", mode="w",
                                                  encoding="utf-8")])
log = logging.getLogger("g5_01")

MOUSE_FIB = ["Dcn", "Col1a1", "Col1a2", "Lum", "Pdgfra"]
MOUSE_LINEAGE = {
    "Fibroblast": MOUSE_FIB,
    "Keratinocyte": ["Krt14", "Krt5", "Krt10", "Krt1"],
    "Endothelial": ["Pecam1", "Vwf", "Cldn5"],
    "Myeloid": ["Lyz2", "Cd68", "S100a8", "S100a9"],
    "T_cell": ["Cd3d", "Cd3e", "Trac"],
    "Smooth_muscle_Pericyte": ["Rgs5", "Acta2", "Myh11"],
}
PAIR_GENES = ["Cdkn2a", "Serpine1", "Cdkn1a", "Mki67"]
HUMAN_PAIR = {"Cdkn2a": "CDKN2A", "Serpine1": "SERPINE1",
              "Cdkn1a": "CDKN1A", "Mki67": "MKI67"}


def force_lf(path: Path) -> None:
    p = Path(path)
    if p.exists():
        p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))


def extract():
    ex_flag = EX / ".extracted_ok"
    if ex_flag.exists():
        log.info("already extracted")
        return
    EX.mkdir(parents=True, exist_ok=True)
    with tarfile.open(TAR) as t:
        t.extractall(EX)
    # GEO RAW.tar 为平铺命名（GSM*_LABEL_{barcodes,features,matrix}.tsv.gz /
    # .mtx.gz）：按 GSM 前缀归组成每样本子目录，便于按样本读取
    import re
    for f in EX.iterdir():
        if f.is_file():
            m = re.match(r"^(GSM\d+_.+?)_(barcodes|features|matrix)\.", f.name)
            if m:
                d = EX / m.group(1)
                d.mkdir(exist_ok=True)
                f.rename(d / f.name)
    ex_flag.write_text("ok\n", encoding="ascii", newline="\n")
    log.info("extracted to %s", EX)


def parse_sample_name(dirname: str) -> str:
    import re
    return re.sub(r"^GSM\d+_", "", dirname)


def load_sample(sdir: Path, label: str) -> sc.AnnData:
    a = sc.read_mtx(next(sdir.glob("*matrix.mtx*"))).T
    feats = pd.read_csv(next(sdir.glob("*features.tsv*")), sep="\t", header=None)
    bar = pd.read_csv(next(sdir.glob("*barcodes.tsv*")), sep="\t", header=None)
    # GEO features.tsv: col0=Ensembl, col1=gene symbol（实测）
    sym = feats.iloc[:, 1].astype(str) if feats.shape[1] >= 2 else feats.iloc[:, 0]
    a.var_names = sym.values
    a.obs_names = bar.iloc[:, 0].astype(str).values
    a.obs["sample"] = label
    a.var_names_make_unique()
    return a


def main() -> None:
    extract()
    sample_dirs = sorted([d for d in EX.iterdir() if d.is_dir()
                          and any(d.glob("*matrix.mtx*"))])
    labels = [parse_sample_name(d.name) for d in sample_dirs]
    log.info("samples: %s", labels)
    if len(sample_dirs) != 12:
        raise SystemExit(f"expected 12 samples, found {len(sample_dirs)}")

    species_rows, qc_rows, fib_rows, rho_rows, pair_rows = [], [], [], [], []
    per_sample_anndatas = []

    # ---------- A. 逐样本 QC + 成纤维鉴定 ----------
    for sdir, lab in zip(sample_dirs, labels):
        a = load_sample(sdir, lab)
        a.var["mt"] = a.var_names.str.startswith("mt-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                                   log1p=False, inplace=True)
        raw_n = a.n_obs
        a = a[(a.obs["n_genes_by_counts"] > 200) &
              (a.obs["n_genes_by_counts"] < 6000) &
              (a.obs["pct_counts_mt"] < 15)].copy()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        missing = [g for g in MOUSE_FIB + PAIR_GENES + ["Piezo1"]
                   if g not in a.var_names]
        if any(g in missing for g in ["Piezo1", "Serpine1", "Cdkn2a"]):
            raise SystemExit(f"{lab}: essential gene missing {missing}")
        species_rows.append(dict(sample=lab, has_Cdkn2a="Cdkn2a" in a.var_names,
                                 has_CDKN2A="CDKN2A" in a.var_names,
                                 has_mt_prefix=bool(a.var["mt"].any()),
                                 n_cells_raw=raw_n, n_cells_qc=a.n_obs))
        qc_rows.append(dict(sample=lab, n_cells_raw=raw_n, n_cells_qc=a.n_obs,
                            median_genes=float(a.obs["n_genes_by_counts"].median())))
        # 谱系
        for name, genes in MOUSE_LINEAGE.items():
            gi = [g for g in genes if g in a.var_names]
            if len(gi) >= 2:
                sc.tl.score_genes(a, gene_list=gi, score_name=f"l_{name}",
                                  ctrl_size=50, random_state=0)
        lcols = [c for c in a.obs.columns if c.startswith("l_")]
        ldf = a.obs[lcols]
        a.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
        a.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"
        fib = a[a.obs["lineage"] == "Fibroblast"].copy()
        mki = np.asarray(fib[:, "Mki67"].X.todense()).ravel() \
            if "Mki67" in fib.var_names else np.zeros(fib.n_obs)
        pz = np.asarray(fib[:, "Piezo1"].X.todense()).ravel()
        fib.obs["piezo1_pos"] = pz > 0
        fib.obs["prolif"] = mki > 0
        fib_rows.append(dict(sample=lab, n_fib=fib.n_obs, n_fib_nonprolif=int((~fib.obs['prolif']).sum()),
                             piezo1_frac_all=float(fib.obs["piezo1_pos"].mean()),
                             piezo1_frac_nonprolif=float(fib.obs.loc[~fib.obs['prolif'], "piezo1_pos"].mean())
                             if (~fib.obs["prolif"]).sum() > 0 else np.nan))
        # C/D: 非增殖成纤维 per-cell Spearman
        npfib = fib[~fib.obs["prolif"]].copy()
        pzc = np.asarray(npfib[:, "Piezo1"].X.todense()).ravel()
        for mgene in ["Cdkn2a", "Serpine1", "Cdkn1a"]:
            if mgene not in npfib.var_names:
                log.warning("%s: %s absent from panel", lab, mgene)
                continue
            gv = np.asarray(npfib[:, mgene].X.todense()).ravel()
            r, p = spearmanr(pzc, gv)
            rho_rows.append(dict(sample=lab, gene=mgene, n_cells=npfib.n_obs,
                                 spearman_r=float(r), p=float(p)))
        # D: Piezo1+ vs - Serpine1（全 fib，配对在样本间做）
        if npfib.n_obs >= 50 and "Serpine1" in npfib.var_names:
            sv = np.asarray(npfib[:, "Serpine1"].X.todense()).ravel()
            pair_rows.append(dict(sample=lab, n_cells=npfib.n_obs,
                                  mean_serpine1_piezo1pos=float(sv[npfib.obs["piezo1_pos"].to_numpy()].mean()),
                                  mean_serpine1_piezo1neg=float(sv[~npfib.obs["piezo1_pos"].to_numpy()].mean())))
        else:
            log.warning("%s: only %d nonprolif fibroblasts (<50), skip paired test",
                        lab, npfib.n_obs)
        per_sample_anndatas.append(fib)

    species = pd.DataFrame(species_rows)
    if not species["has_Cdkn2a"].all() or species["has_CDKN2A"].any() \
            or not species["has_mt_prefix"].all():
        raise SystemExit("SPECIES GATE FAIL: not consistently mouse (mm10 symbols)")
    log.info("Species gate PASS: mm10 symbols + mt- in all samples")
    sp_df = pd.DataFrame(species_rows)
    sp_df.to_csv(OUT / "g5_species_gate.csv", index=False, lineterminator="\n")
    pd.DataFrame(qc_rows).to_csv(OUT / "g5_qc_per_sample.csv", index=False,
                                 lineterminator="\n")
    fib_df = pd.DataFrame(fib_rows)
    fib_df.to_csv(OUT / "g5_fibroblast_per_sample.csv", index=False,
                  lineterminator="\n")
    rho_df = pd.DataFrame(rho_rows)
    rho_df.to_csv(OUT / "g5_piezo1_gene_spearman.csv", index=False,
                  lineterminator="\n")

    # ---------- D. 配对 Wilcoxon ----------
    pr = pd.DataFrame(pair_rows)
    if len(pr) >= 8:
        stat, p = wilcoxon(pr["mean_serpine1_piezo1pos"],
                           pr["mean_serpine1_piezo1neg"])
        log.info("D paired Wilcoxon Piezo1+ vs - Serpine1 (n=%d samples): "
                 "stat=%.1f p=%.4f", len(pr), stat, p)
        pr_out = dict(n_samples=len(pr), wilcoxon_stat=float(stat), p=float(p))
    else:
        pr_out = dict(n_samples=len(pr), note="too few samples")
    pr.to_csv(OUT / "g5_paired_serpine1_by_piezo1.csv", index=False,
              lineterminator="\n")

    # ---------- E. 人类对照（发现队列，同口径） ----------
    fibh = sc.read_h5ad(B2 / "DFU_fibroblasts_annotated.h5ad")
    mki_h = np.asarray(fibh[:, "MKI67"].X.todense()).ravel()
    np_h = fibh[~((mki_h > 0) | (fibh.obs["fib_leiden"].astype(str) == "9"))].copy()
    pz_h = np.asarray(np_h[:, "PIEZO1"].X.todense()).ravel()
    h_rows = []
    for hg in ["SERPINE1", "CDKN2A", "CDKN1A"]:
        gv = np.asarray(np_h[:, hg].X.todense()).ravel()
        r, p = spearmanr(pz_h, gv)
        h_rows.append(dict(gene=hg, n_cells=int(np_h.n_obs), spearman_r=float(r),
                           p=float(p),
                           pooled_note="pooled over all nonprolif fibroblasts, "
                                       "all 33 samples"))
    h_df = pd.DataFrame(h_rows)
    h_df.to_csv(OUT / "g5_human_pooled_spearman.csv", index=False,
                lineterminator="\n")
    # 人类逐样本（同 G5 口径）
    h_ps = []
    for gsm, sub in np_h.obs.groupby("gsm"):
        idx = sub.index
        if len(idx) < 50:
            continue
        cells = np_h[idx]
        pzc = np.asarray(cells[:, "PIEZO1"].X.todense()).ravel()
        for hg in ["SERPINE1", "CDKN2A"]:
            gv = np.asarray(cells[:, hg].X.todense()).ravel()
            r, p = spearmanr(pzc, gv)
            h_ps.append(dict(gsm=gsm, gene=hg, n_cells=len(idx),
                             spearman_r=float(r)))
    pd.DataFrame(h_ps).to_csv(OUT / "g5_human_per_sample_spearman.csv",
                              index=False, lineterminator="\n")

    # ---------- 摘要 ----------
    with open(OUT / "g5_summary.txt", "w", newline="\n") as f:
        f.write("G5 — cross-species conservation (GSE326622, mouse wound scRNA)\n")
        f.write("=" * 72 + "\n")
        f.write(f"samples: {labels}\n\n")
        f.write("Fibroblasts per sample (group x POD):\n")
        f.write(fib_df.to_string(index=False) + "\n\n")
        f.write("Per-cell Spearman(Piezo1, gene) in nonprolif fibroblasts:\n")
        f.write(rho_df.to_string(index=False) + "\n\n")
        f.write(f"Paired Serpine1 (Piezo1+ vs -): {pr_out}\n\n")
        f.write("Human discovery-cohort counterparts (pooled, nonprolif fibroblasts):\n")
        f.write(h_df.to_string(index=False) + "\n")
    force_lf(OUT / "g5_summary.txt")
    for f_ in OUT.glob("*.csv"):
        force_lf(f_)
    force_lf(OUT / "g5_run.log")
    log.info("DONE g5_01")


if __name__ == "__main__":
    main()
