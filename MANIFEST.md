# MANIFEST — piezo1-dfu-reanalysis v0.9.2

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
| `g1_00_export_genesets.R` | Export senescence gene sets from the locally installed MSigDB snapshot (msigdbr 7.5.1, offline) and record provenance | 2.4, 3.3 |
| `g1_01_gene_set_robustness.py` | Pre-submission evidence audit G1: score-variant reproduction gate, three published senescence signatures (SenMayo, GO:BP, Reactome), leave-one-out, single-gene tests, 200 size-matched random-signature null distribution | 2.4, 3.3 |
| `g2_01_dilution_and_bulk.py` | Pre-submission evidence audit G2: within-cohort dilution demo (fibroblast-only vs all-cells averaging), per-lineage signature direction, post-hoc bulk SERPINE1 with one exploratory three-cohort BH family | 2.4, 3.5 |
| `g3_01_covariates.py` | Pre-submission evidence audit G3: parse the source study's clinical details (Supplementary Dataset 4), sample-independence audit, patient-level aggregation and retest, covariate balance and score associations | 2.1, 2.4, 3.3 |
| `g4_01_effect_size_power.py` | Pre-submission evidence audit G4: Hedges g / rank-biserial, MDE of the existing 9-vs-5 design, power tables for balanced designs, binary-endpoint feasibility | planning only (no manuscript section) |
| `g5_00_parallel_fetch.py` | Parallel 8-segment Range downloader for the GSE326622 RAW archive (1.1 GB) | 2.8 |
| `g5_01_mouse_conservation.py` | Pre-submission evidence audit G5: mouse-wound scRNA (GSE326622) species gate, fibroblast annotation, Piezo1+ vs Piezo1- Serpine1/Cdkn1a/Cdkn2a per-sample tests, per-cell Spearman, human same-calibre pooled comparison | cross-species support for 3.3/4.1 wording |
| `g6_01_detection_threshold_and_stress.py` | Round-1 review follow-up G6: PIEZO1-positive fraction recomputed from the raw UMI counts of GSE165816_RAW.tar at >=1/>=2/>=3 UMI, crossed with three denominators; 8-gene dissociation-stress score | 2.4 (iv)-(v), 3.2, 3.4 |
| `g7_01_score_gene_control_archive.py` | Review follow-up G7 (R1-BIO-01): archives the control genes that `scanpy.tl.score_genes` actually drew (ctrl_size = 50 per expression bin) for every gene set that feeds a reported score, by wrapping scanpy's own bin sampler during a normal call; two gates require the b2 panels to reproduce the archived per-cell scores and the g1 variants to reproduce `g1_variant_summary.csv` | 2.3, 2.4 |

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

## output/g1/ — pre-submission evidence audit G1 (gene-set robustness; audit note 39)

| File | Role |
|---|---|
| **`g1_variant_summary.csv`** | **per score-variant: source, genes detected, U, exact p, rank-biserial, group means. V0 row is the reproduction gate (recomputed score equals the archived per-sample scores bit-for-bit); senmayo/gobp/reactome rows give p = 0.52/0.24/0.70; loo_SERPINE1 gives p = 0.364 (collapse)** |
| `g1_single_gene_supplement.csv` | per-panel-gene per-sample test: SERPINE1 p = 0.007, the other five genes p > 0.43 |
| `g1_random_null.csv`, **`g1_null_summary.txt`** | 200 size-matched random six-gene signatures (seed 12345) and the empirical two-sided p = 0.020 of the original score against that null |
| `g1_provenance.json`, `g1_run.log` | run parameters and log (LF) |
| `gene_sets/SAUL_SEN_MAYO.v2023.2.Hs.gmt`, `gene_sets/SAUL_SEN_MAYO.v2025.1.Hs.gmt` | SenMayo as distributed in MSigDB, both versions kept with sha256 in `gene_sets/provenance.json`. v2023.2 (125 genes) is the primary version used (v2025.1 drops CCL3L1 through MSigDB symbol curation); SenMayo is Saul et al., Nat Commun 2022;13(1):4827 |
| `gene_sets/gene_sets_from_msigdbr.csv` | GO:BP (GO:0090398) and Reactome (R-HSA-2559582) cellular-senescence sets exported from the locally installed MSigDB snapshot |

## output/g2/ — pre-submission evidence audit G2 (composition vs state; audit note 40)

| File | Role |
|---|---|
| **`g2_dilution_demo.csv`** | **same-signature averaging per cell set: fibroblast non-proliferating rank-biserial 0.87 vs all-cells 0.29 (p = 0.44) — the quantitative dilution account for the bulk nulls; myeloid p = 0.029, endothelial p = 0.042 (signature is not fibroblast-specific)** |
| `g2_bulk_per_gene.csv` | post-hoc bulk SERPINE1 in the three cohorts: GSE143735 p = 0.0159, rb +1.00 (three-cohort family BH q = 0.048); GSE134431 p = 0.295; GSE269483 p = 1.00. Exploratory, never counted as replication |
| `g2_bulk_expression_GSE*.csv`, `g2_summary.txt`, `g2_run.log` | long-format values, decision summary and log (LF) |

## output/g3/ — pre-submission evidence audit G3 (independence and covariates; audit note 38)

| File | Role |
|---|---|
| **`g3_independence_audit.csv`** | **the sample-independence finding: G4/G23, G7/G8 (healer) and G33/G34 (non-healer) are same-patient duplicate foot samples per Supplementary Dataset 4; 14 DFU samples come from 11 patients (7 healer, 4 non-healer)** |
| **`g3_patient_level_tests.csv`**, `g3_patient_level_scores.csv` | **patient-level retest: arrest U = 0 of 28, exact p = 0.006061 (minimum attainable at 7 vs 4), rank-biserial +1.0; SASP p = 0.109** |
| `g3_covariate_balance.csv`, `g3_covariate_score_spearman.csv`, `g3_sample_covariates.csv` | covariate balance (no imbalance, all p >= 0.11), score associations (age–arrest Spearman +0.48, p = 0.081), per-sample clinical table |
| `g3_summary.txt`, `g3_run.log` | decision summary and log (LF) |

## output/g4/ — pre-submission evidence audit G4 (effect size and power; planning only)

| File | Role |
|---|---|
| `g4_effect_size.csv`, `g4_power_table.csv`, `g4_binary_table.csv` | Hedges g = 1.94 / rb = 0.911 for the primary endpoint; balanced-design power (n = 8/group reaches 0.8); binary p16-positive-rate endpoint needs ~2407/group (not feasible) |
| `g4_summary.txt`, `g4_run.log` | decision summary incl. the winner's-curse caveat and log (LF) |

## output/g5/ — pre-submission evidence audit G5 (cross-species conservation)

| File | Role |
|---|---|
| `g5_species_gate.csv`, `g5_qc_per_sample.csv` | mouse-wound scRNA (GSE326622, Berryman et al. JID 2026) species verification and QC for all 12 samples |
| **`g5_paired_serpine1_by_piezo1.csv`**, `g5_fibroblast_per_sample.csv` | **Piezo1+ vs Piezo1- non-proliferating fibroblast Serpine1: positive in 12/12 samples (Wilcoxon p = 0.0005, the theoretical minimum)** |
| `g5_piezo1_gene_spearman.csv`, `g5_human_per_sample_spearman.csv`, **`g5_human_pooled_spearman.csv`** | per-cell Spearman(Piezo1, Serpine1/Cdkn1a/Cdkn2a); human discovery-cohort same-calibre pooled Serpine1 r = +0.149 (p = 1.9e-62) — direction and magnitude concordant across species; Cdkn2a weak in both |
| `g5_summary.txt`, `g5_run.log` | decision summary and log (LF). GSE326622 raw data (1.1 GB) are not redistributed; download documented in README §2 |

## output/g6/ — round-1 review follow-ups (detection threshold and dissociation stress)

| File | Role |
|---|---|
| **`g6_piezo1_threshold_sensitivity_discovery.csv`** | PIEZO1-positive fibroblast fraction recomputed from the raw counts of `GSE165816_RAW.tar` (`expm1(X) * total / 1e4`), at >=1, >=2 and >=3 UMI, crossed with three denominators. Direction (non-healer lower) is stable in every combination; **all p > 0.18**, so the threshold choice does not create the original 13.7% vs 20.7% difference |
| `g6_stress_per_sample_discovery.csv` | 8-gene dissociation-stress score (FOS, JUN, JUNB, EGR1, ATF3, DUSP1, HSPA1A, HSPA1B) per discovery sample: no healing-outcome difference (exact p = 1.00), so the arrest attenuation is not a dissociation artefact |
| `g6_summary.txt`, `g6_run.log` | decision summary and run log (LF) |

## output/g7/ — the control genes behind every `score_genes` score (R1-BIO-01)

| File | Role |
|---|---|
| **`g7_control_genes.csv`** | long table of the control genes actually drawn: one row per (gene set, expression bin, rank within bin), 6,066 rows over 14 gene sets |
| `g7_control_gene_sets.txt` | the same lists as one line per gene set (gene set, genes used, control count, control genes) — grep a single gene here |
| `g7_summary.csv` | per gene set: genes requested vs present, bins used, control count, `v1_maxabsdiff_vs_stored` (b2 panels, must be 0) and `v2_maxabsdiff_vs_g1` (g1 variants, must be 0) |
| `g7_provenance.json` | scanpy/numpy versions, sha256 of the h5ad the scores were computed on, and the pinned convention (ctrl_size 50, random_state 0, n_bins 25, ctrl_as_ref true, gene pool = `var_names`) |

The lists are captured, not re-derived: `scanpy.tools._score_genes._score_genes_bins` is wrapped in place and the
bins it yields during a normal `score_genes` call are recorded, so the archive contains the genes that produced the
published scores. Two gates enforce this: the b2 panels reproduce the archived per-cell `s_*` columns exactly
(max |delta| = 0) and the g1 variants reproduce `g1_variant_summary.csv` per-sample means exactly (max |delta| = 0).
Note that 11 of the 14 listed SASP genes and 4 of the 5 YAP/TAZ genes are present in this matrix (MMP1, MMP3, MMP10
and ANKRD1 are absent), which `n_genes_in_data` records for each set. The 200 random-draw signatures of G1 are not
archived individually; they follow deterministically from seed 12345 and `g1_random_null.csv`.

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

## data/ — source-derived input tables not available from GEO

| File | Role |
|---|---|
| `GSE165816_supplementary_dataset4_clinical.xlsx` | Clinical details of all 33 foot-skin samples as published in Supplementary Dataset 4 of Theocharidis et al. 2022 (downloaded from static-content.springer.com, sha256 f40c571a…; 14.2 KB). Input of `g3_01_covariates.py`; the basis of the sample-independence correction (audit note 38). GEO itself exposes only tissue and disease fields, so this file is required to reproduce G3 and is redistributed here with attribution |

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
| `g1_gene_set_robustness_report_v0.1.md` | G1 decision report: the six-gene arrest signal is SERPINE1-driven (basis of manuscript audit note 39) |
| `g2_composition_vs_state_report_v0.1.md` | G2 decision report: dilution account for the bulk nulls and the non-fibroblast-specific signature (audit note 40) |
| `g3_covariates_independence_report_v0.1.md` | G3 decision report: the same-patient duplicate samples, the patient-level retest and the covariate screen (audit note 38; supersedes the v0.8.4 independence claim in audit note 26) |
| `g5_mouse_conservation_report_v0.1.md` | G5 decision report: the Piezo1-Serpine1 axis is conserved, the Piezo1-Cdkn2a axis is not; dataset correction (GSE280992 is rat bulk RNA-seq, not mouse scRNA — GSE326622 was used instead) |

## manuscript/

`piezo1-dfu-reanalysis-manuscript_v0.9.2.md` — current manuscript source. v0.9.2 is a text-only correction of v0.9.1 (no statistic, figure or conclusion changes): the Figure 5 legend no longer calls the bulk analysis an "independent replication" when the same legend reports no significant comparison; Methods 2.3 states the gene coverage of the composite scores (arrest 6/6, SASP 11/14 with MMP1, MMP3 and MMP10 absent, YAP/TAZ 4/5 with ANKRD1 absent); and the Data availability sentence loses a duplicated clause and now cites the audit outputs as g1-g7, so that the control-gene archive ships with the version the manuscript points at.
`piezo1-dfu-reanalysis-manuscript_v0.9.2.docx` — submission build of the above (112 blocks, 10,652 words, text-identity gate passed, missing blocks = 0). `piezo1-dfu-reanalysis-manuscript_v0.9.1.md` — previous draft, retained for audit. v0.9.1 applies the five-expert review round 1 + round-2 re-review: title reframed to the SERPINE1-driven arrest programme, abstract rebuilt (296 words), age-confounder logic corrected, the S2 33-sample exception fixed, the 20.3%/14.0% transposition fixed, the SASP panel listed, PAI-1 non-specificity disclosed, Armstrong NEJM 2017 added as ref 4 with first-citation order 1–18 restored, back matter unnumbered, and two exploratory g6 analyses added (detection-threshold sensitivity from raw counts; dissociation-stress score) with Methods 2.4 (iv)–(v).
`piezo1-dfu-reanalysis-manuscript_v0.9.1.docx` — submission build of the above (112 blocks, 10,598 words, text-identity gate passed). `piezo1-dfu-reanalysis-manuscript_v0.9.0.md` — previous draft, retained for audit. v0.9.0 applies three evidence-driven corrections from the g-series audits: the sample-independence claim is corrected (14 DFU samples from 11 patients; patient-level sensitivity analysis added, arrest separates completely, p = 0.0061), the arrest finding is reported as SERPINE1-driven rather than a canonical p16/p21 programme, and two exploratory analyses (all-cells dilution; bulk SERPINE1) are reported with explicit exploratory labels. New reference 13 (Saul et al., SenMayo); former 13–16 renumbered to 14–17 (audit notes 38–40).
`piezo1-dfu-reanalysis-manuscript_v0.9.0.docx` — submission build of the above (112 blocks, 9,128 words, text-identity gate passed). `piezo1-dfu-reanalysis-manuscript_v0.8.9.md` — previous draft, retained for audit. v0.8.9 rewrites the supporting-information section into the PLOS form (eight captions at the end of the manuscript, "S1 Table" rather than "Table S1") and ships S1_Table.csv through S7_Table.xlsx and S1_Fig.tif with the submission; no analysis, number, table or figure changed. `piezo1-dfu-reanalysis-manuscript_v0.8.8.md` — previous draft. v0.8.4 corrected the S7 sample scope, the 4-vs-3 minimum p, and four round-1 items that had not been applied (audit notes 28–31); v0.8.5 replaced the previously unbacked 'reserved DOI' with the real Zenodo concept DOI 10.5281/zenodo.24758671 (audit note 32); v0.8.6 put the reference list into PLOS Vancouver form (first six authors then et al., numbered by first appearance); v0.8.7 added the AI-use disclosure PLOS requires in the body of the article; v0.8.8 retitled the external component from "external validation" to "external replication attempts" and renamed the three in-body labels that still said validation, because all four external analyses were null (audit note 36).
`piezo1-dfu-reanalysis-manuscript_v0.8.9.docx` — submission build of the above (110 blocks, 8,001 words, text-identity gate passed). `piezo1-dfu-reanalysis-manuscript_v0.8.8.docx` — previous submission build (104 blocks, 7,881 words).
`piezo1-dfu-reanalysis-manuscript_v0.8.5.md` / `.docx` — previous archived draft, retained for audit.
`piezo1-dfu-reanalysis-manuscript_v0.5.md` — previous submission draft (bulk layer only), retained for audit.
`piezo1-dfu-reanalysis-manuscript_v0.2.md` — earliest draft, retained for audit.

## Not tracked here

- `*.h5ad` intermediate AnnData objects (regenerated by scripts; large)
- GEO raw downloads (see README §2 for exact commands)
- `bioinfo/` working root (raw GEO downloads, h5ad intermediates); scripts resolve it via the `PIEZO1_DFU_PROJ` environment variable. The one source-derived table not available from GEO (the clinical xlsx) IS tracked under `data/`
