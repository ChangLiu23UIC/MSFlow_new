#!/usr/bin/env python3
"""Standalone sample-vs-sample correlation scatter plot.

Scatter of two samples' intensities with linear regression line and Pearson r,
R², p-value annotated. Standard proteomics QC visualization. Reuses
`plot_correlation_scatter` from the shared _plot_helpers.py.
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

from _plot_helpers import plot_correlation_scatter  # noqa: E402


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
    parser = argparse.ArgumentParser(
        description="Sample-vs-sample correlation scatter with linear fit + r/R²/p"
    )
    parser.add_argument("--intensity_matrix", required=True,
                        help="Intensity matrix (id column + sample columns)")
    parser.add_argument("--sample_x", required=True, help="Sample column name for x-axis")
    parser.add_argument("--sample_y", required=True, help="Sample column name for y-axis")
    parser.add_argument("--output", required=True, help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--id_column", default="Protein",
                        help="Identifier column (default: Protein)")
    parser.add_argument("--method", choices=["pearson", "spearman"], default="pearson")
    parser.add_argument("--log_scale", action="store_true",
                        help="Plot in log10 space (use for raw intensities; "
                             "leave off if already log-transformed)")
    parser.add_argument("--title", default=None)
    args = parser.parse_args()

    intensity = _load(args.intensity_matrix)
    plot_correlation_scatter(
        intensity, args.output,
        sample_x=args.sample_x,
        sample_y=args.sample_y,
        id_column=args.id_column,
        method=args.method,
        log_scale=args.log_scale,
        title=args.title,
    )


if __name__ == "__main__":
    main()
