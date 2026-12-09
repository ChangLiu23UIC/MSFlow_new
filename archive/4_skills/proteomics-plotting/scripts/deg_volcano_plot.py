#!/usr/bin/env python3
"""Standalone DEG volcano plot.

Reads a deg_results.csv produced by proteomics-analysis/deg_analysis.py
and renders a volcano plot. Reuses the shared `plot_volcano` helper from
proteomics-analysis/scripts/_plot_helpers.py — single source of truth, no
duplicated plotting code.
"""

import argparse
import os
import sys

import pandas as pd

# Locate the shared helpers module in the sibling skill package.
_HERE = os.path.dirname(os.path.abspath(__file__))
_ANALYSIS_SCRIPTS = os.path.normpath(
    os.path.join(_HERE, "..", "..", "proteomics-analysis", "scripts")
)
if _ANALYSIS_SCRIPTS not in sys.path:
    sys.path.insert(0, _ANALYSIS_SCRIPTS)

from _plot_helpers import plot_volcano  # noqa: E402


def _load(file_path: str) -> pd.DataFrame:
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(file_path)
    if ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {ext}")


def main() -> None:
    parser = argparse.ArgumentParser(description="DEG volcano plot")
    parser.add_argument("--deg_results", required=True,
                        help="DEG results file (CSV/TSV/Excel) — must have log2FC, padj columns")
    parser.add_argument("--output", required=True,
                        help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--fc_threshold", type=float, default=1.0)
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--title", default="Volcano Plot")
    args = parser.parse_args()

    df = _load(args.deg_results)
    plot_volcano(
        df, args.output,
        fc_threshold=args.fc_threshold,
        padj_threshold=args.padj_threshold,
        title=args.title,
    )


if __name__ == "__main__":
    main()
