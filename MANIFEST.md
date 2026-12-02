# MANIFEST — piezo1-dfu-reanalysis v0.5.2

Every tracked file with its role. Checksums in `SHA256SUMS.txt`.
Regenerate with: `sha256sum $(git ls-files) > SHA256SUMS.txt` (from repo root, bash).

## scripts/ — analysis pipeline (run order)

| File | Role | Manuscript section |
|---|---|---|
| `b1_01_load_qc.py` | DRG GSE168243: load 6 preps, QC, Leiden clustering, UMAP | 4.2 |
| `b1_02_piezo1_quantify.py` | DRG: subtype annotation, PIEZO1/PIEZO2 quantification, neuropeptide co-expression (D1) | 2.1, 4.3 |
| `b2_01_load_qc.py` | DFU GSE165816: parse sample metadata from series matrix, QC, gene whitelist, per-sample downsampling, Harmony integration | 4.2 |
| `b2_02_fibroblast_senescence.py` | Lineage annotation, fibroblast subclustering, senescence/SASP/YAP scoring, D2 tests | 2.2, 4.3 |
| `b2_03_sensitivity.py` | Ki-67-exclusion sensitivity analysis S1–S8 with BH correction | 2.3, 4.4 |
| `b3_01_ligand_receptor.py` | Cross-dataset ligand–receptor priority ranking (D3) | 2.4 |
| `b4_01_figures.py` | Publication figures Fig1–Fig4 (300 dpi PNG + vector PDF) | 8 |
| `c0_fetch_range.py` | GEO supplementary-file downloader (64-KB range requests; tolerates proxies that ignore `Range`) | 2.7 |
| `c1_bulk_validation.py` | Three independent bulk cohorts: symbol/Ensembl mapping, MWU + bootstrap CI (two-group) and exact signed-rank (paired), within-cohort BH, direction concordance, exploratory adjusted models | 2.7, 3.5 |
| `c2_bulk_figure.py` | Figure 5 (bulk-validation panels) | 8 |

## output/b1/ — DRG derived tables

| File | Role |
|---|---|
| `qc_stats_per_prep_before.csv`, `qc_per_cell_after.csv`, `qc_stats_*.csv` | QC audit trail |
| `marker_avg_expr_by_cluster.csv`, `piezo1_piezo2_positive_rate_by_cluster.csv` | PIEZO1/2 per-cluster rates |
| `annotation_counts.csv`, `D1_piezo_positive_summary.csv`, `D1_piezo_positive_per_prep.csv` | annotated class counts |
| `D1_coexpression_piezo1_neuropeptides.csv` | **co-expression among PIEZO1+ nuclei (Table S1 source)** |

## output/b2/ — DFU derived tables

| File | Role |
|---|---|
| `b2_qc_per_sample.csv`, `b2_qc_per_cell.csv`, `b2_gene_whitelist.csv` | QC audit trail |
| `b2_foot_sample_metadata.csv` | sample↔condition mapping parsed from GEO series matrix (11/8/9/5) |
| `b2_lineage_counts.csv`, `b2_fibroblast_subcluster_by_condition.csv`, `b2_fibroblast_subcluster_top20.csv` | lineage/subcluster composition (Table S2 source) |
| `D2_piezo1_fraction_per_sample.csv` | per-sample Piezo1+ fibroblast fraction |
| `D2_paired_senescence_scores.csv`, `D2_senescence_by_piezo1_per_sample.csv` | paired within-sample scores |
| **`D2s_sensitivity_summary.csv`** | **all S1–S8 tests with p and BH q (Table S4 source; headline q=0.028)** |
| `D2s_per_sample_combined.csv`, `D2s_condition_means.csv` | per-sample combined sensitivity data |
| `D3_receptor_expr_per_sample.csv` | receptor expression audit (b2 side) |

## output/b3/ — interaction tables

| File | Role |
|---|---|
| **`D3_ligand_receptor_priority.csv`** | **ligand–receptor priority (Table S3 source)** |
| `D3_receptor_by_subcluster_piezo1.csv`, `D3_receptor_paired_per_sample.csv` | receptor expression detail |

## output/c1/ — independent bulk-cohort tables (Table S5 source)

| File | Role |
|---|---|
| **`c1_stats_by_gene.csv`** | **per cohort × gene: design, n, effect metric, test, p, within-cohort BH q, effect size and CI (Table S5)** |
| `c1_direction_concordance.csv` | cohorts higher / lower / null at the healing end per gene |
| `c1_paired_deltas.csv` | per-patient 0% vs 50% log2 values and differences (GSE269483) |
| `c1_sensitivity_ols.csv` | exploratory adjusted models, with the covariates actually available per cohort |
| `c1_correlations.csv` | within-cohort Spearman PIEZO1 ~ VGF / NTRK2 |
| `c1_expression_GSE134431.csv`, `c1_expression_GSE143735.csv`, `c1_expression_GSE269483.csv` | long-format sample-level expression used by the tests |
| `c1_summary.txt`, `c1_run.log` | human-readable summary and run log (seed, skipped cohorts, warnings) |

## output/figures/ — publication figures

`Fig1_dataset_overview`, `Fig2_drg_neuropeptide_axes`, `Fig3_fibroblast_states`, `Fig4_senescence_sensitivity`, `Fig5_bulk_validation` — each as PNG (300 dpi) + PDF (vector). **Five figures; this is the complete submission figure set.**

## Excluded from this package

| Artefact | Reason |
|---|---|
| `Fig6_geomx_spatial` (PNG/PDF) and `d1_geomx_spatial.py` | Exploratory GeoMx re-analysis of GSE166120 (23 ROIs, 2 vs 2 subjects). Never cited in the manuscript; removed from the submission package in v0.5.1 so that the figure set ends at Fig5. Archived outside the repository in the project `exploratory/` directory; working script `bioinfo/scripts/d1_geomx_spatial.py`, full report `bioinfo/reports/d1_geomx_spatial_report_v0.1.md`. Still present in the historical tag `v0.5.0`. |
| `output/d1/` tables | Same GeoMx analysis; not part of the manuscript's derived tables. |

## manuscript/

`piezo1-dfu-reanalysis-manuscript_v0.5.md` — manuscript source (submission-ready working draft; adds the bulk-validation layer).
`piezo1-dfu-reanalysis-manuscript_v0.2.md` — superseded draft, retained for audit.

## Not tracked here

- `*.h5ad` intermediate AnnData objects (regenerated by scripts; large)
- GEO raw downloads (see README §2 for exact commands)
- `data/` and `bioinfo/` working roots; scripts resolve them via the `PIEZO1_DFU_PROJ` environment variable
