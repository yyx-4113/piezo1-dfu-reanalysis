"""Central configuration for the cloud FULL-RUN Piezo1/DFU pipeline.

All paths and memory-related switches live here so the analysis scripts contain
no hardcoded Windows paths. The default layout assumes this directory sits next
to a ``data/`` directory, e.g.:

    deploy/
    ├── data/
    │   ├── GSE168243/*.csv.gz
    │   ├── GSE165816/*.csv.gz
    │   └── GSE165816_series_matrix.txt.gz
    └── cloud_fullrun/

Environment overrides (all optional):
    PIEZO1_DATA_DIR      directory containing the two GSE datasets
    PIEZO1_OUTPUT_DIR    directory for full-run outputs (default: ./output_full)
    PIEZO1_SEED          integer seed (default: 12345)

The key change versus the published/downsampled run is MAX_PER_SAMPLE = None:
every QC-passing cell is retained. Recommended RAM is >= 32 GB.
"""
from __future__ import annotations

import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIOINFO = HERE.parent


def _env_path(name: str, default: Path) -> Path:
    return Path(os.environ.get(name, str(default))).expanduser().resolve()


DATA_DIR = _env_path("PIEZO1_DATA_DIR", BIOINFO / "data")
OUTPUT_DIR = _env_path("PIEZO1_OUTPUT_DIR", HERE / "output_full")
SEED = int(os.environ.get("PIEZO1_SEED", "12345"))

# ---------------- full-run switches ----------------
# None = keep all QC-passing cells (the whole point of this cloud run).
# Set to an integer only if you deliberately want to reproduce the downsampled
# 8-GB local analysis on a smaller machine.
MAX_PER_SAMPLE: int | None = None

MIN_CELLS_PER_GENE = 100   # gene whitelist: detected in >=100 cells cohort-wide
MIN_CELLS = 200
MAX_CELLS = 6000
MAX_MT = 15.0
MIN_COUNTS = 1000

N_HVG = 2000
N_PCS = 30
LEIDEN_RES_MAJOR = 0.5
LEIDEN_RES_FIBRO = 0.6
N_NEIGHBORS = 15

# ---------------- data files ----------------
DRG_DATA = DATA_DIR / "GSE168243"
DFU_DATA = DATA_DIR / "GSE165816"
DFU_SERIES_MATRIX = DATA_DIR / "GSE165816_series_matrix.txt.gz"

# ---------------- output directories ----------------
B1 = OUTPUT_DIR / "b1"
B2 = OUTPUT_DIR / "b2"
B3 = OUTPUT_DIR / "b3"
FIG = OUTPUT_DIR / "figures"

for _d in (OUTPUT_DIR, B1, B2, B3, FIG):
    _d.mkdir(parents=True, exist_ok=True)


def summary() -> str:
    return (
        f"DATA_DIR     = {DATA_DIR}\n"
        f"OUTPUT_DIR   = {OUTPUT_DIR}\n"
        f"SEED         = {SEED}\n"
        f"MAX_PER_SAMPLE = {MAX_PER_SAMPLE} (None = full cohort)\n"
        f"MIN_CELLS_PER_GENE = {MIN_CELLS_PER_GENE}\n"
        f"N_HVG / N_PCS = {N_HVG} / {N_PCS}\n"
    )
