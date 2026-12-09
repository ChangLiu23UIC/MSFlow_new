#!/usr/bin/env python3
"""Standalone sample-correlation heatmap.

Reads either a precomputed correlation_matrix.csv or a wide proteomics
intensity table (with id columns + sample columns) and renders a heatmap.
Reuses the shared `plot_correlation_heatmap` / `plot_correlation_clustermap`
helpers from proteomics-analysis/scripts/_plot_helpers.py.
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

from _plot_helpers import (  # noqa: E402
    plot_correlation_clustermap,
    plot_correlation_heatmap,
)
from column_detection import detect_identifier_columns  # noqa: E402


def _load(file_path: str) -> pd.DataFrame:
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(file_path, index_col=0) if _is_corr_matrix(file_path) else pd.read_csv(file_path)
    if ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {ext}")


def _is_corr_matrix(file_path: str) -> bool:
    """Heuristic: a saved correlation matrix's first column matches its header."""
    df = pd.read_csv(file_path, nrows=1)
    return df.columns[0] in {"", "Unnamed: 0"} or df.columns[0] in df.columns[1:]


def main() -> None:
    parser = argparse.ArgumentParser(description="Sample correlation heatmap")
    parser.add_argument("--input", required=True,
                        help="correlation_matrix.csv OR raw wide intensity table")
    parser.add_argument("--output", required=True,
                        help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--method", default="pearson",
                        choices=["pearson", "spearman", "kendall"])
    parser.add_argument("--clustermap", action="store_true",
                        help="Render clustered version instead of plain heatmap")
    parser.add_argument("--annot", action="store_true",
                        help="Annotate cells with correlation values")
    parser.add_argument("--id_columns", nargs="+", default=None,
                        help="Identifier columns to exclude when computing correlations")
    parser.add_argument("--title", default="Sample Correlation Heatmap")
    args = parser.parse_args()

    df = _load(args.input)

    # If input is a wide table (has id columns), compute correlation. Otherwise treat as matrix.
    if df.shape[0] == df.shape[1] and (df.columns == df.index).all() if hasattr(df.index, "all") else False:
        corr_matrix = df
    else:
        id_cols = args.id_columns or detect_identifier_columns(df)
        sample_cols = df.columns.drop([c for c in id_cols if c in df.columns])
        corr_matrix = df[sample_cols].corr(method=args.method)

    if args.clustermap:
        plot_correlation_clustermap(corr_matrix, args.output, title=args.title)
    else:
        plot_correlation_heatmap(corr_matrix, args.output, title=args.title, annot=args.annot)


if __name__ == "__main__":
    main()
