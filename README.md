# piezo1-dfu-reanalysis

Reproducible pipeline for the single-cell reanalysis manuscript:

> **Senescence-associated programmes are attenuated in non-healing diabetic foot ulcer fibroblasts: a single-cohort reanalysis with external replication attempts**
>
> Yongxin Yang (single author)
>
> **DOI (all versions)**: [10.5281/zenodo.24758671](https://doi.org/10.5281/zenodo.24758671) — concept DOI, stable across archived versions.
> This snapshot is archived as [10.5281/zenodo.24767599](https://doi.org/10.5281/zenodo.24767599).

## Overview

This repository contains all analysis code, derived result tables, and publication figures for a reanalysis of two public single-cell datasets:

| Dataset | Content | Role |
|---|---|---|
| [GSE168243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168243) | Human DRG snRNA-seq (Nguyen et al., *eLife* 2021; 5 donors, 6 preparations) | Neural side: PIEZO1/PIEZO2 quantification, neuropeptide co-expression |
| [GSE165816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816) | Diabetic foot skin scRNA-seq (Theocharidis et al., *Nat Commun* 2022; 33 foot-skin samples: 11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU) | Target side: fibroblast states, senescence scoring, healing-outcome comparisons |
| [GSE134431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134431) | DFU biopsy bulk RNA-seq (Sawaya et al., *Nat Commun* 2020; 7 healer / 6 non-healer + 8 diabetic foot skin) | Independent bulk replication of PIEZO1/VGF/NTRK2 vs healing outcome |
| [GSE143735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143735) | Forearm whole-skin bulk RNA-seq (Theocharidis et al., *Diabetes* 2020; 5 healer / 4 non-healer + 4 diabetic no ulcer) | Independent bulk validation (systemic skin surrogate, not wound tissue) |
| [GSE269483](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269483) | DFU wound-bed bulk RNA-seq, paired sampling (Wang et al., *Front Endocrinol* 2024; 5 patients × 0% and 50% closure = 10 samples) | Independent bulk replication with a within-patient longitudinal design |
| [GSE231643](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231643) | Debrided DFU scRNA-seq (Choi et al., *J Invest Dermatol* 2025; 8 samples: 5 healing, 3 non-healing, predominantly non-Hispanic Black patients) | Prespecified external replication attempt of the arrest-score difference (did not support it) |

Raw data are **not** redistributed here (GEO download required; see below). Raw FASTQ-level reprocessing was not possible for GSE165816 (processed-only release); GEO-deposited count matrices were used for both single-cell datasets.

## Repository map

```
├── scripts/
│   ├── b1_01_load_qc.py           # DRG load, QC, clustering (stage B1)
│   ├── b1_02_piezo1_quantify.py   # DRG annotation, PIEZO1/2 quantification, co-expression
│   ├── b2_01_load_qc.py           # DFU load, QC, Harmony integration (stage B2)
│   ├── b2_02_fibroblast_senescence.py  # fibroblast subclustering, senescence scoring, D2 tests
│   ├── b2_03_sensitivity.py       # Ki-67-exclusion sensitivity analysis (S1–S8, fourteen tests)
│   ├── b3_01_ligand_receptor.py   # cross-dataset ligand–receptor ranking (stage B3)
│   ├── b4_01_figures.py           # publication figures Fig 1–4
│   ├── c0_fetch_range.py          # GEO supplementary downloader (proxy-truncation resistant)
│   ├── c1_bulk_validation.py      # three independent bulk cohorts: PIEZO1/VGF/NTRK2 vs healing
│   ├── c2_bulk_figure.py          # Fig5 bulk-validation figure
│   ├── c3_00_gate.py              # GSE231643 feasibility gate (species check; no outcome test)
│   └── c3_01_replication.py       # GSE231643 prespecified replication + FigS1
├── output/
│   ├── b1/                        # DRG QC tables, annotation counts, D1 co-expression tables
│   ├── b2/                        # DFU QC tables, D2 tables, sensitivity-analysis summary
│   ├── b3/                        # D3 ligand–receptor priority tables
│   ├── c1/                        # bulk expression, MWU/signed-rank/BH tables, paired deltas, adjusted models
│   ├── c3/                        # external replication: gate, per-sample scores, endpoint, sensitivities
│   └── figures/                   # Fig1–Fig5 + FigS1 (300-dpi PNG + vector PDF)
├── cloud_fullrun/                 # full-cohort re-run without the per-sample cap (Table S6)
│   ├── config.py, run_all.sh      # entry point (MAX_PER_SAMPLE = None, pinned versions)
│   ├── scripts/                   # pipeline as executed on the 128-core instance
│   └── output_full/               # full-run tables and figures + Table_S6_fullrun_sensitivity.csv
├── manuscript/                    # manuscript source (Markdown, v0.8.5; earlier drafts retained)
├── data/                          # (created by you) GEO downloads
├── MANIFEST.md                    # file inventory with roles
├── SHA256SUMS.txt                 # checksums of every tracked file
├── author_verification_statement.md
├── CITATION.cff
├── LICENSE (MIT)
└── .github/workflows/release.yml  # creates a GitHub Release with zipped artifacts on tag push
```

## How to reproduce

### 1. Environment

- Python 3.13.14
- scanpy 1.13.0, anndata 0.13.4, numpy 2.5.4, pandas 3.1.1, scipy 1.18.1, matplotlib 3.11.1, scikit-learn 1.9.1, harmonypy 0.0.9, leidenalg 0.12.0, igraph 1.0.0

```bash
python -m pip install scanpy==1.13.0 anndata==0.13.4 numpy pandas scipy matplotlib scikit-learn "harmonypy==0.0.9" leidenalg igraph
```

### 2. Download data (≈420 MB)

```bash
mkdir -p data && cd data
# DRG processed matrices (9.3 MB)
curl -s -o GSE168243_RAW.tar "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168243/suppl/GSE168243_RAW.tar" && mkdir -p GSE168243 && tar -xf GSE168243_RAW.tar -C GSE168243
# DFU processed matrices (410 MB)
curl -s -o GSE165816_RAW.tar "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165816/suppl/GSE165816_RAW.tar" && mkdir -p GSE165816 && tar -xf GSE165816_RAW.tar -C GSE165816
# DFU sample metadata (disease grouping is parsed programmatically from this file)
curl -s -o GSE165816_series_matrix.txt.gz "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165816/matrix/GSE165816_series_matrix.txt.gz"

# Independent bulk cohorts
curl -s -o GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134431/suppl/GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx"
curl -s -o GSE143735_RAW.tar "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143735/suppl/GSE143735_RAW.tar" && mkdir -p GSE143735 && tar -xf GSE143735_RAW.tar -C GSE143735
curl -s -o GSE269483_FPKM_anno.txt.gz "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269483/suppl/GSE269483_FPKM_anno.txt.gz"

# External single-cell replication cohort (372 MB; the FTP server throttles single streams,
# so use range requests in parallel — see c3_00_gate.py, which also verifies the archive)
curl -s -o GSE231643_RAW.tar "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE231nnn/GSE231643/suppl/GSE231643_RAW.tar" && mkdir -p GSE231643 && tar -xf GSE231643_RAW.tar -C GSE231643
cd ..
```

The per-sample GSE143735 count files truncate repeatedly behind some proxies; the series-level `RAW.tar` is the reliable route (all 13 files verified with `gzip -t`). **GSE269483 has 26,021 rows and ships with gene annotation columns**; `c1_bulk_validation.py` reads only `id` plus the ten sample columns (`C1–C5`, `K1–K5`).

**GSE231643 metadata trap**: the series record states `Assembly: mm10`, but the matrices are human. `c3_00_gate.py` verifies this on four criteria before any analysis (36,601 features with ENSG identifiers and no ENSMUSG; thirteen `MT-` genes and no `mt-`; human-case `CDKN1A`/`PIEZO1` present and mouse-case absent; platform GPL18573 registered as *Homo sapiens*) and aborts if any criterion disagrees. The deposited gate output is `output/c3/c3_gate_report.txt`.

Scripts resolve their working root from the `PIEZO1_DFU_PROJ` environment variable, falling back to the author's local `bioinfo/` path and then to the repository root:

```bash
export PIEZO1_DFU_PROJ=/path/to/your/bioinfo
```

Expected layout under that root: `data/` (GEO downloads) and `output/` (derived tables).

### 3. Run the pipeline (in order)

```bash
python scripts/b1_01_load_qc.py           # DRG: 1,807 nuclei, 12 Leiden clusters
python scripts/b1_02_piezo1_quantify.py   # DRG: D1 co-expression tables
python scripts/b2_01_load_qc.py           # DFU: 37,280 cells integrated (run time ~30 min on 8 GB RAM)
python scripts/b2_02_fibroblast_senescence.py  # 12,694 fibroblasts, 10 subclusters
python scripts/b2_03_sensitivity.py       # S1–S8 sensitivity tests with BH q values
python scripts/b3_01_ligand_receptor.py   # D3 ligand–receptor priority
python scripts/b4_01_figures.py           # Fig1–Fig4
python scripts/c1_bulk_validation.py      # three bulk cohorts (GSE134431, GSE143735, GSE269483)
python scripts/c2_bulk_figure.py          # Fig5
python scripts/c3_00_gate.py              # GSE231643 gate: species, QC, per-sample counts (no outcome test)
python scripts/c3_01_replication.py       # GSE231643 prespecified replication + FigS1
```

The full-cohort re-run (no per-sample cap) is a separate entry point and does not overwrite the primary outputs:

```bash
bash cloud_fullrun/run_all.sh             # MAX_PER_SAMPLE = None; writes cloud_fullrun/output_full/
```

All random seeds are fixed (12345). Key derived outputs (already included in `output/`) are overwritten on re-run.

## Key outputs

- `output/b2/D2s_sensitivity_summary.csv` — all eight prespecified sensitivity tests with unadjusted p and Benjamini–Hochberg q. **Headline result**: cell-cycle-arrest score within Piezo1-positive fibroblasts is lower in non-healing DFUs (median −0.040 vs +0.039; Mann–Whitney p = 0.0040, q = 0.0280).
- `output/b2/D2_piezo1_fraction_per_sample.csv` — per-sample Piezo1-positive fibroblast fraction (healer vs non-healer difference is directional only: p = 0.24).
- `output/b1/D1_coexpression_piezo1_neuropeptides.csv` — neuropeptide co-expression among PIEZO1-positive DRG nuclei (CALCA 60.6%).
- `output/b3/D3_ligand_receptor_priority.csv` — ligand–receptor priority ranking (VGF–NTRK2 first, by co-expression rank only).
- `output/c1/c1_stats_by_gene.csv` — bulk-cohort statistics for every cohort × gene: test, n, effect, p, within-cohort BH q, effect size and CI. **Bulk result**: no candidate reaches nominal p < 0.05 in any cohort; PIEZO1 is higher at the healing end in 2 of 3 cohorts (rank-biserial +0.60 and +0.87), VGF in 0 of 3.
- `output/c1/c1_direction_concordance.csv` — explicit count of cohorts higher / lower / null at the healing end.
- `output/c1/c1_paired_deltas.csv` — per-patient 0% vs 50% log2 values and differences for GSE269483 (4 of 5 patients rise for PIEZO1).
- `output/c1/c1_sensitivity_ols.csv` — exploratory adjusted models, recording which covariates each cohort's public metadata actually provides (GSE134431 has no age/sex fields).
- `output/c3/c3_primary_and_secondary.csv` — **external replication result**: per-sample mean arrest score −0.039 (healing, n = 5) vs −0.042 (non-healing, n = 3); U = 8/15, exact p = 1.00, rank-biserial +0.07 (95% CI −1.00 to +1.00), against +0.91 in the discovery cohort. With three non-healers only complete separation (p = 0.036) could have reached significance, so the result is reported as "did not support", never as "replicated" or "failed to replicate".
- `output/c3/c3_sensitivity.csv` — median aggregation, 1,200-cell cap and leave-one-sample-out re-analyses; all p ≥ 0.85.
- `output/c3/c3_gate_report.txt` — feasibility verdict and the four-criterion species check that resolves the `mm10` metadata error.

## Known caveats

1. **Downsampling in the primary analysis, and why it does not matter.** The 1,200-cell per-sample cap was imposed by an 8-GB local RAM limit; it is seeded and applied without reference to clinical group. The whole pipeline was re-run on a 128-core, 1-TB instance with no cap (79,880 cells, 27,065 fibroblasts; `cloud_fullrun/`): all fourteen sensitivity tests kept their direction, the arrest comparison returned the identical p, and Table S6 reports both runs side by side. The primary numbers are retained because they are the prespecified analysis, not because the cap is preferable.
2. **Leiden cluster identifiers are not stable across runs.** The full-cohort object resolves eleven fibroblast states rather than ten and renumbers them. Any code that needs the proliferative compartment therefore locates it by highest mean MKI67, never by a fixed cluster ID.
3. DFU data are **processed-only** (no FASTQ); quality is bounded by the original authors' cell calling.
4. DRG nuclei represent **somata**; nerve-terminal-local Piezo1 protein cannot be assessed from snRNA-seq.
5. Senescence scoring is **mRNA-based** and proliferation-confounded; the Ki-67-exclusion analysis (S1–S8) addresses the proliferation part, but protein-level senescence markers (p16, SA-β-gal) require histology.
6. Ligand–receptor matching across two datasets is **rank-order inference**, not formal communication inference.
7. Statistical unit = biological sample throughout; no cell-level inference. Each sample contributes one score per programme (the mean of its cell-level scores); the Mann–Whitney test ranks those per-sample values and group medians are descriptive summaries of the same values.
8. Bulk cohorts are heterogeneous in tissue (ulcer biopsy vs forearm skin) and platform; no cross-cohort pooled p value is reported. GSE143735 shares a senior author with GSE165816, so complete patient independence cannot be verified from public metadata.
9. GSE269483 is a five-patient paired series from a single-arm dressing trial; at n = 5 the exact two-sided signed-rank test cannot return p < 0.0625, so "4 of 5 patients rise" is the strongest attainable signal, not a significant result.
10. Cross-sectional (GSE134431) and longitudinal (GSE269483) designs answer different questions and are not expected to agree; the manuscript reports them side by side rather than as a single replication.
11. GSE134431 does not release age or sex; the adjusted model for that cohort therefore contains only the fibroblast-marker score, and this is recorded in the output table rather than silently filled.
12. Bulk RNA-seq measures whole-tissue expression and cannot resolve the fibroblast compartment-level signal seen in scRNA; bulk null results are not evidence of absence at the cell-state level.
13. **The external single-cell replication is underpowered by design and must not be read as a refutation.** GSE231643 contributes five healing and three non-healing samples, so only complete separation can reach p < 0.05 (minimum 0.036). The end point excludes proliferating cells, but the cohort's MKI67-positive fraction (2.3–10.2%) is several-fold higher than in the discovery cohort because the tissue is debrided wound bed processed for viable cells rather than a punch biopsy. Permitted wording is "did not support"; "replicated", "consistent with" and "trend towards" are not supported by these data.
14. **GSE231643 metadata states `Assembly: mm10` for human samples.** This is a depositor error, not ours; `c3_00_gate.py` proves the matrices are human on four independent criteria before any analysis and aborts otherwise.


## License & citation

Code and derived tables: MIT (see `LICENSE`, verbatim so that the licence is machine-detectable).
Raw single-cell data are not redistributed here; they remain under their original GEO depositions
(GSE168243, GSE165816, GSE231643). See `CITATION.cff` for the machine-readable citation.
