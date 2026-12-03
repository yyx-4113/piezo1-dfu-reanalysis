# MANIFEST — piezo1-dfu-reanalysis v0.8.9

Every tracked file with its role. Checksums in `SHA256SUMS.txt`.
Regenerate with: `git ls-files | grep -v '^SHA256SUMS.txt$' | xargs -d '\n' sha256sum > SHA256SUMS.txt` (from repo root, bash).
All text outputs are LF-terminated by construction.

## scripts/ — analysis pipeline (run order)

| File | Role | Manuscript section |
|---|---|---|
| `b1_01_load_qc.py` | DRG GSE168243: load 6 preps, QC, Leiden clustering, UMAP | 2.2, 3.1 |
| `b1_02_piezo1_quantify.py` | DRG: subtype annotation, PIEZO1/PIEZO2 quantification, neuropeptide co-expression (D1) | 2.3, 3.1 |
| `b2_01_load_qc.py` | DFU GSE165816: parse sample metadata from the series matrix, QC, gene whitelist, per-sample downsampling (cap set by `MAX_PER_SAMPLE`), Harmony integration | 2.2, 3.2 |
| `b2_02_fibroblast_senescence.py` | Lineage annotation, fibroblast subclustering, senescence/SASP/YAP scoring, D2 tests | 2.3, 3.2, 3.3 |
| `b2_03_sensitivity.py` | Ki-67-exclusion sensitivity analysis S1–S8 (fourteen tests) with joint BH correction | 2.4, 3.3 |
| `b3_01_ligand_receptor.py` | Cross-dataset ligand–receptor priority ranking (D3) | 3.4 |
| `b4_01_figures.py` | Publication figures Fig1–Fig4 (300 dpi PNG + vector PDF) | 8 |
| `c0_fetch_range.py` | GEO supplementary-file downloader (64-KB range requests; tolerates proxies that ignore `Range`) | 2.7 |
| `c1_bulk_validation.py` | Three independent bulk cohorts: symbol/Ensembl mapping, MWU + bootstrap CI (two-group) and exact signed-rank (paired), within-cohort BH, direction concordance, exploratory adjusted models | 2.7, 3.5 |
| `c2_bulk_figure.py` | Figure 5 (bulk-validation panels) | 8 |
| `c3_00_gate.py` | GSE231643 feasibility gate: archive integrity, species verification on four criteria, lineage/marker annotation, per-sample MKI67-negative fibroblast and panel-gene counts. **Performs no outcome comparison.** | 2.8 |
| `c3_01_replication.py` | GSE231643 prespecified replication: per-sample arrest score, exact MWU, secondary readouts, three sensitivity analyses, Figure S1. Imports `c3_00_gate` so that data assembly is shared, and hard-asserts that cell and fibroblast counts equal the gate's deposited values before any test | 2.8, 3.6, 8 |

## output/b1/ — DRG derived tables

| File | Role |
|---|---|
| `qc_stats_per_prep_before.csv`, `qc_per_cell_after.csv` | QC audit trail |
| `marker_avg_expr_by_cluster.csv`, `piezo1_piezo2_positive_rate_by_cluster.csv` | PIEZO1/2 per-cluster rates |
| `annotation_counts.csv`, `D1_piezo_positive_summary.csv`, `D1_piezo_positive_per_prep.csv` | annotated class counts |
| `D1_coexpression_piezo1_neuropeptides.csv` | **co-expression among PIEZO1+ nuclei (Table S1 source)** |

## output/b2/ — DFU derived tables (primary, downsampled analysis)

| File | Role |
|---|---|
| `b2_qc_per_sample.csv`, `b2_qc_per_cell.csv`, `b2_gene_whitelist.csv` | QC audit trail |
| `b2_foot_sample_metadata.csv` | sample↔condition mapping parsed from the GEO series matrix (11/8/9/5) |
| `b2_lineage_counts.csv`, `b2_fibroblast_subcluster_by_condition.csv`, `b2_fibroblast_subcluster_top20.csv` | lineage/subcluster composition (Table S2 source) |
| `D2_piezo1_fraction_per_sample.csv` | per-sample Piezo1+ fibroblast fraction |
| `D2_paired_senescence_scores.csv`, `D2_senescence_by_piezo1_per_sample.csv` | paired within-sample scores |
| **`D2s_sensitivity_summary.csv`** | **all fourteen tests with p and joint BH q (Table S4 source; the sole source of every q value quoted in the manuscript; headline q = 0.028)** |
| `D2s_per_sample_combined.csv`, `D2s_condition_means.csv` | per-sample combined sensitivity data |
| `D2s_S7_all33_descriptive.csv` | S7 computed on all 33 samples (signed-rank p = 0.048). **Descriptive only: outside the BH family**, because 19 of the 33 samples carry no healing outcome. The corrected family uses the 14 DFU samples (p = 0.020, q = 0.095) |
| `D3_receptor_expr_per_sample.csv` | receptor expression audit (b2 side) |

## output/b3/ — interaction tables

| File | Role |
|---|---|
| **`D3_ligand_receptor_priority.csv`** | **ligand–receptor priority (Table S3 source)** |
| `D3_receptor_by_subcluster_piezo1.csv`, `D3_receptor_paired_per_sample.csv` | receptor expression detail |

## output/c1/ — independent bulk-cohort tables (Table S5 source)

| File | Role |
|---|---|
| **`c1_stats_by_gene.csv`** | **per cohort × gene: design, n, effect metric, test, p, within-cohort BH q, effect size and CI** |
| `c1_direction_concordance.csv` | cohorts higher / lower / null at the healing end per gene |
| `c1_paired_deltas.csv` | per-patient 0% vs 50% log2 values and differences (GSE269483) |
| `c1_sensitivity_ols.csv` | exploratory adjusted models, with the covariates actually available per cohort |
| `c1_correlations.csv` | within-cohort Spearman PIEZO1 ~ VGF / NTRK2 |
| `c1_expression_GSE134431.csv`, `c1_expression_GSE143735.csv`, `c1_expression_GSE269483.csv` | long-format sample-level expression used by the tests |
| `c1_summary.txt`, `c1_run.log` | human-readable summary and run log (seed, skipped cohorts, warnings) |

## output/c3/ — external single-cell replication attempt (Table S7 source)

| File | Role |
|---|---|
| **`c3_gate_report.txt`** | **feasibility-gate verdict (`GATE PASS`), species decision, per-sample table** |
| `c3_gate_species_check.csv` | four-criterion species verification per sample (ENSG vs ENSMUSG, `MT-` vs `mt-`, human- vs mouse-case symbols, feature count) |
| `c3_gate_per_sample.csv` | fibroblasts, MKI67-negative fibroblasts, MKI67+ fraction, panel genes detected, per-sample gate verdict |
| `c3_gate_qc_per_sample.csv`, `c3_gate_lineage_by_sample.csv` | QC and lineage audit trail for the gate |
| **`c3_primary_and_secondary.csv`** | **prespecified endpoint and secondary readouts: n, group means, U, exact p, rank-biserial, bootstrap CI, direction flag** |
| `c3_sample_scores.csv` | per-sample arrest, SASP, PIEZO1 and MKI67 values used by the tests |
| `c3_sensitivity.csv` | three post hoc sensitivity analyses (median aggregation, 1,200-cell cap, excluding the single sample of non-Black ancestry) |
| `c3_sample_scores_1200cap.csv` | per-sample values under the capped re-analysis |
| `c3_summary.txt` | human-readable summary, permitted and forbidden wording, caveats that must accompany the result |
| `c3_run.log`, `c3_01_run.log` | run logs (LF) |

## cloud_fullrun/ — full-cohort re-run without per-sample downsampling (Table S6 source)

| Path | Role |
|---|---|
| `config.py`, `preflight.py`, `run_all.sh`, `requirements.txt` | cloud entry point: same scripts, `MAX_PER_SAMPLE = None`, pinned versions, preflight checks |
| `scripts/` | the pipeline as executed on the cloud instance (identical code, no per-sample cap) |
| `output_full/b1`, `output_full/b2`, `output_full/b3` | derived tables of the full run (79,880 cells, 27,065 fibroblasts) |
| `output_full/figures/` | figures regenerated from the full run (robustness only; manuscript figures come from the primary analysis) |
| **`Table_S6_fullrun_sensitivity.csv`** | **side-by-side p and BH q for the fourteen tests, primary vs full-cohort run, with a direction-concordance flag** |
| `README_CLOUD.md`, `FULLRUN_REPORT_v0.1.md` | instance specification, wall times, and what the re-run did and did not change |

## output/figures/ — publication figures

`Fig1_dataset_overview`, `Fig2_drg_neuropeptide_axes`, `Fig3_fibroblast_states`, `Fig4_senescence_sensitivity`, `Fig5_bulk_validation`, `FigS1_external_replication` — each as PNG (300 dpi) + PDF (vector). **Five main figures plus one supplementary figure; this is the complete submission figure set.**

## Excluded from this package

| Artefact | Reason |
|---|---|
| `Fig6_geomx_spatial` (PNG/PDF) and `d1_geomx_spatial.py` | Exploratory GeoMx re-analysis of GSE166120 (23 ROIs, 2 vs 2 subjects). Never cited in the manuscript; removed from the submission package in v0.5.1 so that the figure set ends at Fig5. Archived outside the repository in the project `exploratory/` directory; working script `bioinfo/scripts/d1_geomx_spatial.py`, full report `bioinfo/reports/d1_geomx_spatial_report_v0.1.md`. Still present in the historical tag `v0.5.0`. |
| `output/d1/` tables | Same GeoMx analysis; not part of the manuscript's derived tables. |
| GSE231643 raw archive (372 MB) | Public GEO deposit; the download and the four-criterion species check are scripted in `c3_00_gate.py` and documented in README §2. |

## reports/ — prespecified analysis plan

| File | Role |
|---|---|
| `c3_external_scrna_replication_plan_v0.1.md` | Plan for the external replication attempt, written and versioned **before** the outcome comparison was run: cohort selection and why the other candidate series were excluded, the single prespecified endpoint, the three-tier decision rule, the feasibility gate, and the deviations from the discovery pipeline (v0.3 records the executed result and the wording that the result permits and forbids). |

## manuscript/

`piezo1-dfu-reanalysis-manuscript_v0.8.9.md` — current manuscript source. v0.8.9 rewrites the supporting-information section into the PLOS form (eight captions at the end of the manuscript, "S1 Table" rather than "Table S1") and ships S1_Table.csv through S7_Table.xlsx and S1_Fig.tif with the submission; no analysis, number, table or figure changed. `piezo1-dfu-reanalysis-manuscript_v0.8.8.md` — previous draft. v0.8.4 corrected the S7 sample scope, the 4-vs-3 minimum p, and four round-1 items that had not been applied (audit notes 28–31); v0.8.5 replaced the previously unbacked 'reserved DOI' with the real Zenodo concept DOI 10.5281/zenodo.24758671 (audit note 32); v0.8.6 put the reference list into PLOS Vancouver form (first six authors then et al., numbered by first appearance); v0.8.7 added the AI-use disclosure PLOS requires in the body of the article; v0.8.8 retitled the external component from "external validation" to "external replication attempts" and renamed the three in-body labels that still said validation, because all four external analyses were null (audit note 36).
`piezo1-dfu-reanalysis-manuscript_v0.8.9.docx` — submission build of the above (110 blocks, 8,001 words, text-identity gate passed). `piezo1-dfu-reanalysis-manuscript_v0.8.8.docx` — previous submission build (104 blocks, 7,881 words).
`piezo1-dfu-reanalysis-manuscript_v0.8.5.md` / `.docx` — previous archived draft, retained for audit.
`piezo1-dfu-reanalysis-manuscript_v0.5.md` — previous submission draft (bulk layer only), retained for audit.
`piezo1-dfu-reanalysis-manuscript_v0.2.md` — earliest draft, retained for audit.

## Not tracked here

- `*.h5ad` intermediate AnnData objects (regenerated by scripts; large)
- GEO raw downloads (see README §2 for exact commands)
- `data/` and `bioinfo/` working roots; scripts resolve them via the `PIEZO1_DFU_PROJ` environment variable
