#!/usr/bin/env python3
"""Standalone UMAP / PCA visualization of samples.

Reads a log-transformed intensity matrix (rows = proteins, cols = samples)
and renders a 2D embedding of the samples colored by group. Uses UMAP if
umap-learn is installed; otherwise falls back to PCA. Reuses `plot_umap`
from the shared _plot_helpers.py.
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

from _plot_helpers import plot_umap  # noqa: E402


def _load(file_path: str) -> pd.DataFrame:
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(file_path)
    if ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {ext}")


def _parse_groups(spec: str | None) -> dict[str, str]:
    """Parse 'sample1=group_a,sample2=group_a,sample3=group_b' into a mapping."""
    if not spec:
        return {}
    out: dict[str, str] = {}
    for chunk in spec.split(","):
        if "=" not in chunk:
            continue
        k, v = chunk.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="UMAP / PCA visualization of samples")
    parser.add_argument("--intensity_matrix", required=True,
                        help="Log-transformed intensity matrix (id column + sample columns)")
    parser.add_argument("--output", required=True, help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--sample_columns", nargs="+", default=None,
                        help="Sample columns to project (default: all numeric columns)")
    parser.add_argument(
        "--groups", default=None,
        help="Comma-separated sample=group mapping for color "
             "(e.g. 'Ctrl_1=control,Ctrl_2=control,Trt_1=treatment')",
    )
    parser.add_argument("--method", choices=["auto", "umap", "pca"], default="auto",
                        help="auto picks UMAP if available, else PCA")
    parser.add_argument("--n_neighbors", type=int, default=15,
                        help="UMAP n_neighbors (ignored for PCA)")
    parser.add_argument("--min_dist", type=float, default=0.1,
                        help="UMAP min_dist (ignored for PCA)")
    parser.add_argument("--title", default=None)
    args = parser.parse_args()

    intensity = _load(args.intensity_matrix)
    groups = _parse_groups(args.groups)
    plot_umap(
        intensity, args.output,
        sample_columns=args.sample_columns,
        group_assignment=groups or None,
        method=args.method,
        title=args.title,
        n_neighbors=args.n_neighbors,
        min_dist=args.min_dist,
    )


if __name__ == "__main__":
    main()
