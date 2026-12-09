#!/usr/bin/env python3
"""Standalone DEG heatmap.

Reads a deg_results file from proteomics-analysis/deg_analysis.py PLUS the
log-transformed intensity matrix and renders a heatmap of the top-N most
significant proteins, z-scored per row. Reuses `plot_deg_heatmap` from the
shared _plot_helpers.py.
"""

import argparse
import os
import sys

import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_ANALYSIS_SCRIPTS = os.path.normpath(
    os.path.join(_HERE, "..", "..", "proteomics-analysis", "scripts")
)
if _ANALYSIS_SCRIPTS not in sys.path:
    sys.path.insert(0, _ANALYSIS_SCRIPTS)

from _plot_helpers import plot_deg_heatmap  # noqa: E402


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
    parser = argparse.ArgumentParser(description="DEG heatmap (top-N proteins)")
    parser.add_argument("--deg_results", required=True,
                        help="DEG results file (CSV/TSV/Excel) — must have padj, significant columns")
    parser.add_argument("--intensity_matrix", required=True,
                        help="Log-transformed intensity matrix (id column + sample columns)")
    parser.add_argument("--output", required=True, help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--top_n", type=int, default=50,
                        help="Number of most-significant proteins to include (default: 50)")
    parser.add_argument("--id_column", default="Protein",
                        help="Identifier column to match across files (default: Protein)")
    parser.add_argument("--sample_columns", nargs="+", default=None,
                        help="Sample columns to plot (default: all numeric columns)")
    parser.add_argument("--no_zscore", action="store_true",
                        help="Plot raw intensities instead of per-row z-scores")
    parser.add_argument("--title", default="Top DEG Heatmap")
    args = parser.parse_args()

    deg = _load(args.deg_results)
    intensity = _load(args.intensity_matrix)
    plot_deg_heatmap(
        deg, intensity, args.output,
        top_n=args.top_n,
        id_column=args.id_column,
        sample_columns=args.sample_columns,
        z_score_rows=not args.no_zscore,
        title=args.title,
    )


if __name__ == "__main__":
    main()
