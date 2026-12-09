#!/usr/bin/env python3
"""Standalone all-pairs correlation scatter matrix.

Renders a grid of pairwise sample scatters with linear fits in the lower
triangle, R values in the upper triangle, and intensity KDEs on the diagonal.
Caps at --max_samples (default 8) to keep the figure readable. Reuses
`plot_correlation_pairs` from the shared _plot_helpers.py.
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

from _plot_helpers import plot_correlation_pairs  # noqa: E402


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
    parser = argparse.ArgumentParser(description="Pairwise sample correlation matrix plot")
    parser.add_argument("--intensity_matrix", required=True,
                        help="Intensity matrix (id column + sample columns)")
    parser.add_argument("--output", required=True, help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--sample_columns", nargs="+", default=None,
                        help="Sample columns to include (default: all numeric columns)")
    parser.add_argument("--method", choices=["pearson", "spearman"], default="pearson")
    parser.add_argument("--max_samples", type=int, default=8,
                        help="Cap on number of samples (figure becomes unreadable beyond ~8)")
    parser.add_argument("--title", default="Pairwise sample correlation")
    args = parser.parse_args()

    intensity = _load(args.intensity_matrix)
    plot_correlation_pairs(
        intensity, args.output,
        sample_columns=args.sample_columns,
        method=args.method,
        max_samples=args.max_samples,
        title=args.title,
    )


if __name__ == "__main__":
    main()
