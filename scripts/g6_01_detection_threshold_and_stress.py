# ============================================================
# g6_01_detection_threshold_and_stress.py
# R1 review follow-ups (R1-BIO-04, R1-BIO-11), both exploratory.
# Runs on the RAW GSE165816 counts so that UMI thresholds are exact:
#   Part A  PIEZO1-positive fraction at >=1 (original), >=2, >=3 UMI,
#           per sample, all fibroblasts and MKI67-negative fibroblasts,
#           9H vs 5NH exact MWU + rank-biserial.
#   Part B  dissociation-stress score (8-gene IEG/HS panel) per sample
#           in MKI67-negative fibroblasts, H vs NH.
#   External cohort (GSE231643): deferred — requires a full c3 re-run;
#   not load-bearing (exploratory follow-up of a null replication).
# Pipeline mirrors c3_00_gate / c3_01: QC thresholds, normalize_total(1e4)
# + log1p, LINEAGE_MARKERS score_genes, lineage = argmax (>0.5).
# Output: bioinfo/output/g6/
# ============================================================
import sys
import gzip
import io
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import tarfile
from scipy import stats
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
BIO = SCRIPTS.parent
sys.path.insert(0, str(SCRIPTS))
import c3_00_gate as g0  # noqa: E402

OUT = BIO / "output" / "g6"
OUT.mkdir(parents=True, exist_ok=True)
RAW = BIO / "data" / "GSE165816_RAW.tar"
PER_SAMPLE = BIO / "output" / "b2" / "D2s_per_sample_combined.csv"

STRESS = ["FOS", "JUN", "JUNB", "EGR1", "ATF3", "DUSP1", "HSPA1A", "HSPA1B"]

LOG = []


def log(s):
    print(s)
    LOG.append(s)


def read_member_counts(tf, gsm):
    member = [n for n in tf.getnames() if n.startswith(gsm + "_")]
    assert len(member) == 1, (gsm, member)
    raw = tf.extractfile(member[0]).read()
    txt = gzip.decompress(raw).decode("utf-8")
    df = pd.read_csv(io.StringIO(txt), header=0, index_col=0)  # rows = genes, cols = barcodes
    return df  # genes x cells, columns = barcodes


def main():
    # ---- sample map (14 DFU samples) ----
    ps = pd.read_csv(PER_SAMPLE)
    dfu_tab = ps[ps["condition"].isin(["DFU_healer", "DFU_nonhealer"])][["gsm", "condition"]]
    gsm2cond = dict(zip(dfu_tab["gsm"], dfu_tab["condition"]))
    log(f"DFU samples from archived per-sample table: {len(gsm2cond)} "
        f"({sum(v == 'DFU_healer' for v in gsm2cond.values())}H/"
        f"{sum(v == 'DFU_nonhealer' for v in gsm2cond.values())}NH)")

    # ---- single tar pass: full-matrix QC, keep raw needed genes ----
    need_genes = ["PIEZO1", "MKI67"] + STRESS
    raw_cache = {}   # gsm -> DataFrame genes x cells (raw, QC-passing cells)
    adatas = []
    with tarfile.open(RAW) as tf:
        for gsm, cond in gsm2cond.items():
            df = read_member_counts(tf, gsm)          # genes x cells (full)
            counts = df.T                              # cells x genes (full)
            counts.index = [f"{gsm}|{bc}" for bc in counts.index]
            a = ad.AnnData(X=counts.to_numpy(dtype=np.float32),
                           obs=pd.DataFrame(index=counts.index),
                           var=pd.DataFrame(index=counts.columns))
            a.var_names_make_unique()
            a.var["mt"] = a.var_names.str.startswith("MT-")
            sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None,
                                       log1p=False, inplace=True)
            keep = ((a.obs["n_genes_by_counts"] > 200) &
                    (a.obs["n_genes_by_counts"] < 6000) &
                    (a.obs["pct_counts_mt"] < 15) &
                    (a.obs["total_counts"] > 1000)).to_numpy()
            present = [g for g in need_genes if g in a.var_names]
            missing = [g for g in need_genes if g not in a.var_names]
            if missing:
                log(f"   note: {gsm} missing genes {missing}")
            bcs = [i.split("|", 1)[1] for i in a.obs_names[keep]]
            raw_cache[gsm] = df.loc[present, bcs]
            from scipy.sparse import csr_matrix
            sub = a[keep].copy()
            sub.X = csr_matrix(sub.X)
            sub.obs["gsm"] = gsm
            sub.obs["condition"] = cond
            adatas.append(sub)
            del df, counts, a
    adata = ad.concat(adatas, join="outer", fill_value=0, merge="same")
    adata.var_names_make_unique()
    log(f"loaded+QC: {adata.n_obs} cells across {adata.obs['gsm'].nunique()} samples")
    del adatas

    # ---- lineage scoring, c3 rule ----
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    for name, genes in g0.LINEAGE_MARKERS.items():
        gin = [g for g in genes if g in adata.var_names]
        if len(gin) >= 2:
            sc.tl.score_genes(adata, gene_list=gin, score_name=f"l_{name}")
    lcols = [c for c in adata.obs.columns if c.startswith("l_")]
    ldf = adata.obs[lcols].fillna(-1e9)  # score_genes returns NaN when no marker is detected
    adata.obs["lineage"] = ldf.idxmax(axis=1).str.replace("l_", "", regex=False)
    adata.obs.loc[ldf.max(axis=1) < 0.5, "lineage"] = "Unclear"
    fib = adata[adata.obs["lineage"] == "Fibroblast"].copy()
    log(f"fibroblasts (c3 lineage rule): {fib.n_obs} cells")

    # ---- raw UMI table aligned with fibroblast obs order ----
    obs = fib.obs
    umi_rows = []
    for gsm, grp in obs.groupby("gsm"):
        tab = raw_cache[gsm]
        bcs = [o.split("|", 1)[1] for o in grp.index]
        missing_bc = [b for b in bcs if b not in tab.columns]
        assert not missing_bc, f"barcode mismatch in {gsm}: {len(missing_bc)}"
        mat = tab[bcs].T
        mat.index = grp.index
        for g in need_genes:
            if g not in mat.columns:
                mat[g] = 0
        umi_rows.append(mat[need_genes])
    umi = pd.concat(umi_rows).loc[obs.index]
    log(f"aligned raw UMI table: {umi.shape} (fibroblasts x genes)")

    piezo = umi["PIEZO1"].to_numpy()
    mki67 = umi["MKI67"].to_numpy() >= 1
    cond = obs["condition"].to_numpy()
    gsmv = obs["gsm"].to_numpy()
    assert (piezo % 1 == 0).all(), "PIEZO1 raw counts must be integers"

    dfu_mask = np.isin(cond, ["DFU_healer", "DFU_nonhealer"])
    mkd_mask = dfu_mask & (~mki67)
    gsm_h = sorted(set(gsmv[cond == "DFU_healer"]))
    gsm_nh = sorted(set(gsmv[cond == "DFU_nonhealer"]))
    log(f"A1 healers {len(gsm_h)}, non-healers {len(gsm_nh)}")

    def per_sample_frac(thr, mask):
        pos = (piezo >= thr) & mask
        df = pd.DataFrame({"gsm": gsmv, "pos": pos})
        return df.groupby("gsm")["pos"].mean()

    rows = []
    for thr in (1, 2, 3):
        for tag, mask in (("all_fibroblasts", dfu_mask), ("mki67_negative", mkd_mask)):
            fr = per_sample_frac(thr, mask)
            vh = [float(fr[g]) for g in gsm_h]
            vnh = [float(fr[g]) for g in gsm_nh]
            u, p = stats.mannwhitneyu(vnh, vh, alternative="two-sided")
            rb = 2.0 * u / (len(vnh) * len(vh)) - 1.0
            rows.append({
                "threshold_umis": thr, "denominator": tag,
                "n_healer": len(vh), "n_nonhealer": len(vnh),
                "mean_frac_healer": round(float(np.mean(vh)), 4),
                "mean_frac_nonhealer": round(float(np.mean(vnh)), 4),
                "u": int(u), "p": round(float(p), 6),
                "rb_nonhealer_minus_healer": round(rb, 4),
            })
    pa = pd.DataFrame(rows)
    pa.to_csv(OUT / "g6_piezo1_threshold_sensitivity_discovery.csv",
              index=False, lineterminator="\n")
    log("\nA. PIEZO1+ fraction threshold sensitivity (discovery, 9H vs 5NH, exact MWU):")
    log(pa.to_string(index=False))
    log("   rb convention: positive = non-healer higher; original analysis used >=1 UMI.")

    # ---------------- Part B: dissociation stress ----------------
    stress_genes = [g for g in STRESS if g in umi.columns]
    missing = [g for g in STRESS if g not in umi.columns]
    if missing:
        log(f"B0 stress genes absent from raw cache: {missing}")
    # per-cell mean of log-normalised expression over the stress panel,
    # restricted to MKI67-negative fibroblasts
    Xs = adata[obs.index, stress_genes].X
    Xs = Xs.toarray() if hasattr(Xs, "toarray") else np.asarray(Xs)
    cell_stress = Xs.mean(axis=1)
    sdf = pd.DataFrame({"gsm": gsmv, "stress": cell_stress, "cond": cond},
                       index=obs.index)
    sdf = sdf[~mki67]
    per = sdf.groupby(["gsm", "cond"])["stress"].mean().reset_index()
    per.to_csv(OUT / "g6_stress_per_sample_discovery.csv", index=False,
               lineterminator="\n")
    med_h = per[per.cond == "DFU_healer"]["stress"].median()
    med_nh = per[per.cond == "DFU_nonhealer"]["stress"].median()
    vh = per[per.cond == "DFU_healer"]["stress"].to_numpy()
    vnh = per[per.cond == "DFU_nonhealer"]["stress"].to_numpy()
    u, p = stats.mannwhitneyu(vnh, vh, alternative="two-sided")
    rb = 2.0 * u / (len(vnh) * len(vh)) - 1.0
    log("\nB. dissociation-stress score (8-gene IEG/HS panel, MKI67-negative fibroblasts, per-sample mean log1p):")
    log(f"   median healer {med_h:.4f} vs non-healer {med_nh:.4f}; "
        f"exact MWU p = {p:.4f}, rb(NH-H) = {rb:+.2f}")
    log("   external-cohort counterpart deferred (requires c3 pipeline re-run); "
        "exploratory, not load-bearing.")

    (OUT / "g6_summary.txt").write_text("\n".join(LOG), encoding="utf-8",
                                        newline="\n")
    print("\nwritten:", OUT / "g6_summary.txt")


if __name__ == "__main__":
    main()
