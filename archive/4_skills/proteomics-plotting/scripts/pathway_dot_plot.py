#!/usr/bin/env python3
"""Standalone pathway enrichment dot plot.

Reads a pathway_results.csv produced by proteomics-analysis/pathway_enrichment.py
and renders a dot plot. Reuses the shared `plot_pathway_dot` helper from
proteomics-analysis/scripts/_plot_helpers.py.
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

from _plot_helpers import plot_pathway_dot, plot_pathway_heatmap  # noqa: E402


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
    parser = argparse.ArgumentParser(description="Pathway enrichment dot plot")
    parser.add_argument("--enrichment_results", required=True,
                        help="pathway_results.csv (from pathway_enrichment.py)")
    parser.add_argument("--output", required=True,
                        help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--top_n", type=int, default=10,
                        help="Top N pathways per comparison/direction (default: 10)")
    parser.add_argument("--heatmap", action="store_true",
                        help="Render heatmap variant instead of dot plot")
    parser.add_argument("--title", default="Pathway Enrichment Analysis")
    args = parser.parse_args()

    df = _load(args.enrichment_results)
    if args.heatmap:
        plot_pathway_heatmap(df, args.output, top_n=args.top_n, title=args.title)
    else:
        plot_pathway_dot(df, args.output, top_n=args.top_n, title=args.title)


if __name__ == "__main__":
    main()
