#!/usr/bin/env python3
"""Standalone venn diagram of significant DEG proteins across comparisons.

Accepts 2 or 3 deg_results files (one per comparison) and renders a venn of
the significantly differentially-expressed proteins. Optionally restricts to
up- or down-regulated subsets via --direction. Reuses `plot_venn` from the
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

from _plot_helpers import plot_venn  # noqa: E402


def _load(file_path: str) -> pd.DataFrame:
    ext = os.path.splitext(file_path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(file_path)
    if ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {ext}")


def _significant_ids(
    df: pd.DataFrame, id_column: str, direction: str | None
) -> set[str]:
    """Return the set of identifiers for significant proteins in df."""
    sig = df[df.get("significant", False) == True]  # noqa: E712
    if direction in ("up", "down"):
        sig = sig[sig.get("direction", "") == direction.capitalize()]
    if id_column not in sig.columns:
        raise ValueError(f"deg results missing id_column '{id_column}'")
    return set(sig[id_column].astype(str).tolist())


def main() -> None:
    parser = argparse.ArgumentParser(description="Venn diagram of significant DEG proteins")
    parser.add_argument(
        "--deg_results", nargs="+", required=True,
        help="2 or 3 deg results files (one per comparison)",
    )
    parser.add_argument(
        "--labels", nargs="+", default=None,
        help="Labels for each input file (default: derived from filename)",
    )
    parser.add_argument("--output", required=True, help="Output plot file (PNG/PDF/SVG)")
    parser.add_argument("--id_column", default="Protein",
                        help="Identifier column (default: Protein)")
    parser.add_argument(
        "--direction", choices=["up", "down", "both"], default="both",
        help="Restrict to up/down/both (default: both)",
    )
    parser.add_argument("--title", default="DEG protein overlap")
    args = parser.parse_args()

    if not (2 <= len(args.deg_results) <= 3):
        parser.error("Need 2 or 3 deg_results files")

    if args.labels and len(args.labels) != len(args.deg_results):
        parser.error("--labels count must match --deg_results count")

    direction_arg = None if args.direction == "both" else args.direction

    sets: dict[str, set[str]] = {}
    for i, path in enumerate(args.deg_results):
        df = _load(path)
        label = (args.labels[i] if args.labels
                 else os.path.splitext(os.path.basename(path))[0])
        sets[label] = _significant_ids(df, args.id_column, direction_arg)
        print(f"  {label}: {len(sets[label])} significant proteins")

    plot_venn(sets, args.output, title=args.title)


if __name__ == "__main__":
    main()
