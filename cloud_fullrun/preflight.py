#!/usr/bin/env python
"""Preflight check for the cloud full-run pipeline.

Validates input files, reports the true number of foot-skin cells that will be
loaded after removing the downsampling cap, estimates download size, and warns
on insufficient RAM/disk. Does not run any analysis.
"""
from __future__ import annotations

import gzip
import shutil
import sys
from pathlib import Path

import config

EXPECTED_DRG_PREPS = 6
EXPECTED_FOOT_SAMPLES = 33
MIN_RAM_GB = 24          # warn below this; 32 GB recommended
MIN_FREE_DISK_GB = 20    # h5ad + temporary files


def parse_foot_samples(path: Path) -> list[tuple[str, str]]:
    """Return [(GSM, disease)] for samples whose tissue == 'Foot skin'."""
    order: list[str] = []
    tissue: list[str] = []
    disease: list[str] = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("!Sample_geo_accession"):
                order = [t.strip('"') for t in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [t.strip('"') for t in line.split("\t")[1:]]
                if not vals:
                    continue
                if vals[0].startswith("tissue:") and not tissue:
                    tissue = [v.split("tissue:")[1].strip() for v in vals]
                elif vals[0].startswith("disease:") and not disease:
                    disease = [v.split("disease:")[1].strip() for v in vals]
    if not (order and tissue and disease):
        raise ValueError(f"Could not parse GEO metadata from {path}")
    return [(g, disease[i]) for i, g in enumerate(order) if tissue[i] == "Foot skin"]


def count_csv_cells(path: Path) -> int:
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n")
    return max(len(header.split(",")) - 1, 0)


def total_ram_gb() -> float | None:
    try:
        with open("/proc/meminfo", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    return kb / 1024 / 1024
    except OSError:
        return None
    return None


def main() -> int:
    print(config.summary())
    problems: list[str] = []

    # ---- DRG side ----
    drg_files = sorted(config.DRG_DATA.glob("GSM51345*_prep*.csv.gz"))
    print(f"DRG prep files: {len(drg_files)} (expected {EXPECTED_DRG_PREPS})")
    if len(drg_files) != EXPECTED_DRG_PREPS:
        problems.append(f"GSE168243: expected {EXPECTED_DRG_PREPS} prep files, found {len(drg_files)}")

    # ---- DFU side ----
    if not config.DFU_SERIES_MATRIX.exists():
        problems.append(f"Missing metadata: {config.DFU_SERIES_MATRIX}")
        foot: list[tuple[str, str]] = []
    else:
        foot = parse_foot_samples(config.DFU_SERIES_MATRIX)
        print(f"Foot-skin samples in metadata: {len(foot)} (expected {EXPECTED_FOOT_SAMPLES})")
        if len(foot) != EXPECTED_FOOT_SAMPLES:
            problems.append(f"GSE165816: expected {EXPECTED_FOOT_SAMPLES} foot samples, found {len(foot)}")

    n_cells = 0
    n_bytes = 0
    for gsm, disease in foot:
        matches = sorted(config.DFU_DATA.glob(f"{gsm}_*counts.csv.gz"))
        if not matches:
            problems.append(f"Missing count file for {gsm}")
            continue
        f = matches[0]
        n_cells += count_csv_cells(f)
        n_bytes += f.stat().st_size

    if foot:
        print(f"Raw foot-skin cells to be loaded: {n_cells:,}")
        print(f"Compressed DFU input size: {n_bytes / 1024 / 1024:.1f} MB")
        print(f"Expected QC-passing cells (rough): {int(n_cells * 0.82):,}-{int(n_cells * 0.90):,}")
        print("  (local downsampled run retained 37,280 cells; full run is ~2-2.3x)")

    # ---- RAM / disk ----
    ram = total_ram_gb()
    if ram is not None:
        print(f"Detected RAM: {ram:.1f} GB")
        if ram < MIN_RAM_GB:
            problems.append(
                f"RAM {ram:.1f} GB < {MIN_RAM_GB} GB; full run is not safe on this machine. "
                "Use a >=32 GB instance or set MAX_PER_SAMPLE explicitly."
            )
    else:
        print("RAM check: not available on this OS (Linux /proc/meminfo only); README requires >=32 GB")

    usage = shutil.disk_usage(config.OUTPUT_DIR.parent)
    free_gb = usage.free / 1024 / 1024 / 1024
    print(f"Free disk at {config.OUTPUT_DIR.parent}: {free_gb:.1f} GB")
    if free_gb < MIN_FREE_DISK_GB:
        problems.append(f"Free disk {free_gb:.1f} GB < {MIN_FREE_DISK_GB} GB")

    if problems:
        print("\nPREFLIGHT FAILED:", file=sys.stderr)
        for p in problems:
            print(f"  - {p}", file=sys.stderr)
        return 1

    print("\nPREFLIGHT OK — run: bash run_all.sh")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
