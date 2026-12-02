# piezo1-dfu-reanalysis

Reproducible pipeline for the single-cell reanalysis manuscript:

> **Attenuated senescence-associated programmes in Piezo1-positive fibroblasts of non-healing diabetic foot ulcers: a single-cell reanalysis integrating human DRG neuropeptide mapping**
>
> Yongxin Yang (single author)

## Overview

This repository contains all analysis code, derived result tables, and publication figures for a reanalysis of two public single-cell datasets:

| Dataset | Content | Role |
|---|---|---|
| [GSE168243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168243) | Human DRG snRNA-seq (Nguyen et al., *eLife* 2021; 5 donors, 6 preparations) | Neural side: PIEZO1/PIEZO2 quantification, neuropeptide co-expression |
| [GSE165816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816) | Diabetic foot skin scRNA-seq (Theocharidis et al., *Nat Commun* 2022; 33 foot-skin samples: 11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU) | Target side: fibroblast states, senescence scoring, healing-outcome comparisons |

Raw data are **not** redistributed here (GEO download required; see below). Raw FASTQ-level reprocessing was not possible for GSE165816 (processed-only release); GEO-deposited count matrices were used for both datasets.

## Repository map

```
├── scripts/
│   ├── b1_01_load_qc.py           # DRG load, QC, clustering (stage B1)
│   ├── b1_02_piezo1_quantify.py   # DRG annotation, PIEZO1/2 quantification, co-expression
│   ├── b2_01_load_qc.py           # DFU load, QC, Harmony integration (stage B2)
│   ├── b2_02_fibroblast_senescence.py  # fibroblast subclustering, senescence scoring, D2 tests
│   ├── b2_03_sensitivity.py       # Ki-67-exclusion sensitivity analysis (S1–S8, BH correction)
│   ├── b3_01_ligand_receptor.py   # cross-dataset ligand–receptor ranking (stage B3)
│   └── b4_01_figures.py           # publication figures Fig 1–4
├── output/
│   ├── b1/                        # DRG QC tables, annotation counts, D1 co-expression tables
│   ├── b2/                        # DFU QC tables, D2 tables, sensitivity-analysis summary
│   ├── b3/                        # D3 ligand–receptor priority tables
│   └── figures/                   # Fig1–Fig4 (300-dpi PNG + vector PDF)
├── manuscript/                    # manuscript source (Markdown, v0.2)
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
cd ..
```

Scripts expect this layout: `bioinfo/data/` — adjust the `DATA` / `PROJ` constants at the top of each script if you use a different location.

### 3. Run the pipeline (in order)

```bash
python scripts/b1_01_load_qc.py           # DRG: 1,807 nuclei, 12 Leiden clusters
python scripts/b1_02_piezo1_quantify.py   # DRG: D1 co-expression tables
python scripts/b2_01_load_qc.py           # DFU: 37,280 cells integrated (run time ~30 min on 8 GB RAM)
python scripts/b2_02_fibroblast_senescence.py  # 12,694 fibroblasts, 10 subclusters
python scripts/b2_03_sensitivity.py       # S1–S8 sensitivity tests with BH q values
python scripts/b3_01_ligand_receptor.py   # D3 ligand–receptor priority
python scripts/b4_01_figures.py           # Fig1–Fig4
```

All random seeds are fixed (12345). Key derived outputs (already included in `output/`) are overwritten on re-run.

## Key outputs

- `output/b2/D2s_sensitivity_summary.csv` — all eight prespecified sensitivity tests with unadjusted p and Benjamini–Hochberg q. **Headline result**: cell-cycle-arrest score within Piezo1-positive fibroblasts is lower in non-healing DFUs (median −0.040 vs +0.039; Mann–Whitney p = 0.0040, q = 0.0280).
- `output/b2/D2_piezo1_fraction_per_sample.csv` — per-sample Piezo1-positive fibroblast fraction (healer vs non-healer difference is directional only: p = 0.24).
- `output/b1/D1_coexpression_piezo1_neuropeptides.csv` — neuropeptide co-expression among PIEZO1-positive DRG nuclei (CALCA 60.6%).
- `output/b3/D3_ligand_receptor_priority.csv` — ligand–receptor priority ranking (VGF–NTRK2 first).

## Known caveats

1. **Per-sample downsampling (≤1,200 cells) was imposed by an 8-GB RAM constraint.** Seeded and condition-unbiased, but a full-cohort rerun on a high-memory machine is planned before submission.
2. DFU data are **processed-only** (no FASTQ); quality is bounded by the original authors' cell calling.
3. DRG nuclei represent **somata**; nerve-terminal-local Piezo1 protein cannot be assessed from snRNA-seq.
4. Senescence scoring is **mRNA-based** and proliferation-confounded; the Ki-67-exclusion sensitivity analysis (S1–S8) addresses the proliferation part, but protein-level senescence markers (p16, SA-β-gal) require histology.
5. Ligand–receptor matching across two datasets is **rank-order inference**, not formal communication inference.
6. Statistical unit = biological sample throughout; no cell-level inference.

## License & citation

Code and derived tables: MIT (see `LICENSE`). Data remain under their original GEO depositions. See `CITATION.cff`.
