# ============================================================
# g4_01_effect_size_power.py — G4 效应量与湿实验样本量
# 输入：bioinfo/output/b2/D2s_per_sample_combined.csv（14 个 DFU 样本
#       的 arrest/SASP per-sample 均值，主分析=降采样版）
# 产出：
#   g4_effect_size.csv      — 发现队列效应量（d/g/rb + 精确秩分布事实）
#   g4_power_table.csv      — 模拟功效表（MWU 与 t，n ∈ 5..30/组）
#   g4_binary_table.csv     — 二分类终点（两比例比较）所需 n
#   g4_summary.txt          — 决策摘要（含 MDE 与诚实性警示）
# 纪律：所有效应量从 CSV 派生，不硬编码；rb 断言与
#       D2s_sensitivity_summary.csv 的 S3 一致。
# 运行：python g4_01_effect_size_power.py
# ============================================================

import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

np.random.seed(12345)

PROJ = Path(os.environ.get(
    "PIEZO1_DFU_PROJ", r"D:/2026.11/机械应力下神经成纤维细胞，伤口难愈合/bioinfo"))
if not PROJ.exists():
    PROJ = Path(__file__).resolve().parents[1]
OUT = PROJ / "output" / "g4"
OUT.mkdir(parents=True, exist_ok=True)

B2 = PROJ / "output" / "b2"

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s %(levelname)s %(message)s",
                    handlers=[logging.StreamHandler(),
                              logging.FileHandler(OUT / "g4_run.log", mode="w",
                                                  encoding="utf-8")])
log = logging.getLogger("g4_01")

ALPHA = 0.05
POWER_TARGET = 0.8
N_SIM = 10000


def force_lf(path: Path) -> None:
    p = Path(path)
    if p.exists():
        p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))


def hedges_g(a, b):
    n1, n2 = len(a), len(b)
    s = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2))
    d = (a.mean() - b.mean()) / s
    corr = 1 - 3 / (4 * (n1 + n2) - 9)
    return d, d * corr


def t_power_exact(n1, n2, d):
    """两样本 t 检验精确功效（非中心 t）。"""
    df = n1 + n2 - 2
    ncp = d * np.sqrt(n1 * n2 / (n1 + n2))
    crit = stats.t.ppf(1 - ALPHA / 2, df)
    return float(stats.nct.sf(crit, df, ncp) + stats.nct.cdf(-crit, df, ncp))


def mwu_power_sim(n1, n2, d, n_sim=N_SIM, seed=12345):
    """MWU 模拟功效：两正态组（等方差，均值差 = d*sd）。"""
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_sim):
        a = rng.normal(0, 1, n1)
        b = rng.normal(d, 1, n2)
        _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        hits += p < ALPHA
    return hits / n_sim


def main() -> None:
    df = pd.read_csv(B2 / "D2s_per_sample_combined.csv")
    d14 = df[df.condition.isin(["DFU_healer", "DFU_nonhealer"])].copy()
    if len(d14) != 14:
        raise SystemExit(f"expected 14 DFU samples, got {len(d14)}")

    # ---------- 存档断言：rb 必须与 S3 权威表一致 ----------
    s3 = pd.read_csv(B2 / "D2s_sensitivity_summary.csv")
    s3 = s3.loc[s3.test == "S3_arrest_nonprolif_nonhealer_vs_healer"].iloc[0]
    U_nh_arch = float(s3["statistic"])
    rb_arch = 2 * (45 - U_nh_arch) / 45 - 1
    p_arch = float(s3["p"])

    eff_rows = []
    for col in ["arrest_nonprolif", "SASP_nonprolif"]:
        a = d14.loc[d14.condition == "DFU_healer", col].to_numpy()
        b = d14.loc[d14.condition == "DFU_nonhealer", col].to_numpy()
        U, p = stats.mannwhitneyu(b, a, alternative="two-sided")
        if col == "arrest_nonprolif":
            if abs(U - U_nh_arch) > 1e-9 or abs(p - p_arch) > 1e-12:
                raise SystemExit(f"S3 assertion FAIL: U={U} p={p} vs archived "
                                 f"U={U_nh_arch} p={p_arch}")
            log.info("S3 assertion PASS (U=%.1f p=%.6f)", U, p)
        d_, g_ = hedges_g(a, b)
        rb = 2 * (len(a) * len(b) - U) / (len(a) * len(b)) - 1
        eff_rows.append(dict(
            endpoint=col, mean_healer=float(a.mean()), mean_nonhealer=float(b.mean()),
            sd_healer=float(a.std(ddof=1)), sd_nonhealer=float(b.std(ddof=1)),
            cohen_d=float(d_), hedges_g=float(g_), rb=float(rb),
            U_nh=float(U), p_exact=float(p),
            min_p_possible=float(stats.mannwhitneyu(
                np.arange(len(b)), np.arange(len(b), len(b) + len(a)),
                alternative="two-sided").pvalue)))
    eff = pd.DataFrame(eff_rows)
    eff.to_csv(OUT / "g4_effect_size.csv", index=False, lineterminator="\n")
    log.info("Effect sizes:\n%s", eff.to_string(index=False))

    d_obs = float(eff.loc[eff.endpoint == "arrest_nonprolif", "hedges_g"].iloc[0])
    rb_obs = float(eff.loc[eff.endpoint == "arrest_nonprolif", "rb"].iloc[0])

    # ---------- 功效表（MWU 模拟 + t 精确），每行派生自观测 d ----------
    rows = []
    for n1 in [5, 8, 10, 12, 15, 20, 25, 30]:
        n2 = n1  # 平衡设计
        pw_t = t_power_exact(n1, n2, d_obs)
        pw_mwu = mwu_power_sim(n1, n2, d_obs)
        rows.append(dict(n_per_group=n1, design="balanced",
                         power_t_exact=pw_t, power_mwu_sim=pw_mwu,
                         meets_power80=bool(min(pw_t, pw_mwu) >= POWER_TARGET)))
    # 非平衡（如 2:1 取材受限）
    for n1, n2 in [(15, 8), (20, 10), (30, 15)]:
        pw_t = t_power_exact(n1, n2, d_obs)
        pw_mwu = mwu_power_sim(n1, n2, d_obs)
        rows.append(dict(n_per_group=n1, design=f"{n1}:{n2} (healer:nonhealer)",
                         power_t_exact=pw_t, power_mwu_sim=pw_mwu,
                         meets_power80=bool(min(pw_t, pw_mwu) >= POWER_TARGET)))
    ptab = pd.DataFrame(rows)
    ptab.to_csv(OUT / "g4_power_table.csv", index=False, lineterminator="\n")

    # ---------- MDE：现有 9v5 设计下 0.8 功效所需最小 d ----------
    mde_grid = np.arange(0.5, 4.0, 0.05)
    mde = None
    for dd in mde_grid:
        if t_power_exact(9, 5, dd) >= POWER_TARGET:
            mde = dd
            break
    # ---------- 二分类终点（两比例） ----------
    # 观测：CDKN2A+ / GLB1+ 阳性率（MKI67-，per-sample 均值）
    bin_rows = []
    z_a, z_b = stats.norm.ppf(1 - ALPHA / 2), stats.norm.ppf(POWER_TARGET)
    for col in ["CDKN2A_pos", "GLB1_pos"]:
        a = d14.loc[d14.condition == "DFU_healer", col].mean()
        b = d14.loc[d14.condition == "DFU_nonhealer", col].mean()
        pbar = (a + b) / 2
        n = ((z_a * np.sqrt(2 * pbar * (1 - pbar)) +
              z_b * np.sqrt(a * (1 - a) + b * (1 - b))) ** 2) / (a - b) ** 2
        bin_rows.append(dict(endpoint=col, prop_healer=float(a), prop_nonhealer=float(b),
                             n_per_group_normal_approx=float(np.ceil(n))))
    btab = pd.DataFrame(bin_rows)
    btab.to_csv(OUT / "g4_binary_table.csv", index=False, lineterminator="\n")

    # ---------- 摘要 ----------
    with open(OUT / "g4_summary.txt", "w", newline="\n") as f:
        f.write("G4 effect size & sample size (discovery cohort GSE165816, main/downsampled)\n")
        f.write("=" * 72 + "\n")
        f.write(f"arrest_nonprolif: Hedges g = {d_obs:.3f}, rb = {rb_obs:.3f}, "
                f"exact p = {p_arch:.4f}\n")
        f.write(f"rb assertion vs D2s_sensitivity_summary.csv S3: PASS\n\n")
        f.write("IMPORTANT honesty note:\n")
        f.write("  - effect size is estimated from ONE cohort (n=14) whose external\n")
        f.write("    replication attempts were negative (C1 bulk x3, C3 scRNA p=1.0);\n")
        f.write("  - sample sizes below are therefore OPTIMISTIC lower bounds assuming\n")
        f.write("    the discovery effect is real;\n")
        f.write("  - a replication attempt powered at these n would have ~50% chance\n")
        f.write("    of non-replication even under the optimistic assumption (winner's\n")
        f.write("    curse: observed d overestimates true d in small studies).\n\n")
        f.write(f"MDE: existing 9H vs 5NH design has power 0.8 only for d >= {mde:.2f}\n")
        f.write("     (observed d = %.3f -> design is adequate ONLY if the true effect\n" % d_obs)
        f.write("      equals the point estimate; any shrinkage breaks it)\n\n")
        f.write("Power table (alpha=0.05 two-sided, target 0.8):\n")
        f.write(ptab.to_string(index=False) + "\n\n")
        f.write("Binary endpoints (two-proportion, normal approx, n per group):\n")
        f.write(btab.to_string(index=False) + "\n")
    force_lf(OUT / "g4_summary.txt")
    for f_ in ["g4_effect_size.csv", "g4_power_table.csv", "g4_binary_table.csv",
               "g4_run.log"]:
        force_lf(OUT / f_)
    log.info("DONE g4_01")


if __name__ == "__main__":
    main()
