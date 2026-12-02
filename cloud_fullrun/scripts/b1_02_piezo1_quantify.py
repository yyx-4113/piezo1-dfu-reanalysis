# ============================================================
# CLOUD FULL-RUN / b1_02_piezo1_quantify.py
# Source: bioinfo/scripts/b1_02_piezo1_quantify.py (paths via config).
# Read: output_full/b1/hDRG_qc_clustered.h5ad
# Write: annotation_counts.csv, D1_* decision tables, hDRG_annotated.h5ad
# Statistics: prep/donor is the unit; never cell-level pseudoreplication.
# Run: python scripts/b1_02_piezo1_quantify.py
# ============================================================

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

import numpy as np
import pandas as pd

np.random.seed(config.SEED)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("b1_02_cloud")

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


def gene_pos(adata, raw, gene: str):
    if gene not in raw.var_names:
        return None
    X = raw[:, gene].X
    v = np.asarray(X.todense()).ravel() if hasattr(X, "todense") else np.asarray(X).ravel()
    return v > 0


def main() -> None:
    import scanpy as sc

    sc.settings.verbosity = 1
    sc.settings.figdir = config.B1
    adata = sc.read_h5ad(config.B1 / "hDRG_qc_clustered.h5ad")
    log.info("Loaded %d nuclei, %d genes", adata.n_obs, adata.n_vars)

    scores = {}
    for name, genes in SUBTYPE_MARKERS.items():
        genes_in = [g for g in genes if g in adata.var_names]
        if len(genes_in) >= 2:
            sc.tl.score_genes(adata, gene_list=genes_in, score_name=f"score_{name}")
            scores[name] = f"score_{name}"
    score_cols = list(scores.values())
    adata.obs["annot"] = (adata.obs[score_cols].idxmax(axis=1)
                          .str.replace("score_", "", regex=False))
    top2 = adata.obs[score_cols].apply(
        lambda r: r.nlargest(2).diff().abs().iloc[1], axis=1)
    adata.obs.loc[top2 < 0.2, "annot"] = "Ambiguous"
    adata.obs["annot"].value_counts().to_csv(
        config.B1 / "annotation_counts.csv", lineterminator="\n")

    sc.pl.dotplot(adata,
                  var_names=["PIEZO1", "PIEZO2"] + NEUROPEPTIDES + RECEPTORS,
                  groupby="annot", save="_b1_piezo_dotplot.png", show=False)

    raw = adata.raw
    q = []
    for m in ["PIEZO1", "PIEZO2"]:
        if m not in raw.var_names:
            continue
        expr = raw[:, m].X
        vec = np.asarray(expr.todense()).ravel() if hasattr(expr, "todense") else np.asarray(expr).ravel()
        q.append(pd.DataFrame({
            "gene": m,
            "annot": adata.obs["annot"].values,
            "prep": adata.obs["prep_id"].values,
            "positive": (vec > 0).astype(float),
        }))
    qdf = pd.concat(q)
    per_prep = (qdf.groupby(["gene", "annot", "prep"])["positive"].mean()
                .reset_index())
    per_prep.to_csv(config.B1 / "D1_piezo_positive_per_prep.csv",
                    index=False, lineterminator="\n")
    final = (per_prep.groupby(["gene", "annot"])["positive"]
             .agg(["mean", "std", "count"]).round(4))
    final.to_csv(config.B1 / "D1_piezo_positive_summary.csv", lineterminator="\n")

    co = []
    v1 = gene_pos(adata, raw, "PIEZO1")
    if v1 is not None:
        for npg in NEUROPEPTIDES:
            v2 = gene_pos(adata, raw, npg)
            if v2 is None:
                continue
            both = v1 & v2
            denom = int(v1.sum())
            if denom == 0:
                continue
            for rec in RECEPTORS:
                vr = gene_pos(adata, raw, rec)
                co.append({
                    "peptide": npg,
                    "receptor": rec,
                    "piezo1_pos_n": denom,
                    "piezo1_peptide_both_n": int(both.sum()),
                    "piezo1_peptide_receptor_all3_n":
                        int((both & (vr > 0)).sum()) if vr is not None else np.nan,
                })
    if co:
        pd.DataFrame(co).to_csv(
            config.B1 / "D1_coexpression_piezo1_neuropeptides.csv",
            index=False, lineterminator="\n")

    adata.write_h5ad(config.B1 / "hDRG_annotated.h5ad")
    log.info("DONE b1_02 (cloud full-run)")


if __name__ == "__main__":
    main()
