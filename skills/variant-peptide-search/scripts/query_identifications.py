#!/usr/bin/env python3
"""
Query whether specific proteins or peptides were identified in a sample set.

This script searches an identification/intensity matrix for one or more
protein or peptide identifiers (exact, substring, or regex matching) and
reports, per sample, whether each match was identified (non-NaN, non-zero
intensity). It also supports searching peptide sequences for a specific
motif or mutation/variant sequence.
"""

import argparse
import os
import re
import sys

import pandas as pd


def load_data(path):
    """
    Load a tabular data file based on its extension.

    Parameters:
    path (str): Path to input file (.csv, .tsv, .txt, .xlsx, .xls).

    Returns:
    pd.DataFrame: Loaded dataframe.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    elif ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    raise ValueError(f"Unsupported file format: {ext}")


def _match_ids(series, queries, mode):
    """
    Build a boolean mask of rows whose id matches any of the queries.

    Parameters:
    series (pd.Series): Column of identifiers to search.
    queries (list[str]): Query strings.
    mode (str): One of "exact", "substring", "regex".

    Returns:
    pd.Series: Boolean mask aligned to ``series``.
    """
    values = series.astype(str)
    mask = pd.Series(False, index=series.index)
    for q in queries:
        if mode == "exact":
            mask = mask | (values == q)
        elif mode == "substring":
            mask = mask | values.str.contains(re.escape(q), na=False)
        elif mode == "regex":
            mask = mask | values.str.contains(q, regex=True, na=False)
        else:
            raise ValueError(f"Unknown mode: {mode}")
    return mask


def query_matrix(df, queries, id_column="Protein", mode="exact"):
    """
    Search an identification matrix for matching ids and summarize presence.

    A target is considered "present" in a given sample when the sample's
    intensity value is both non-NaN and non-zero.

    Parameters:
    df (pd.DataFrame): Input matrix with an id column and sample columns.
    queries (list[str]): Protein/peptide identifiers to look for.
    id_column (str): Column containing identifiers.
    mode (str): Matching mode ("exact", "substring", "regex").

    Returns:
    tuple: (matches_df, presence_df) where ``matches_df`` is the subset of
        rows that matched and ``presence_df`` is a boolean per-sample
        presence table indexed by the id column.
    """
    if id_column not in df.columns:
        raise ValueError(f"id_column '{id_column}' not in data")

    mask = _match_ids(df[id_column], queries, mode)
    matches = df.loc[mask].copy()

    sample_cols = [c for c in df.columns if c != id_column]
    # Restrict presence to numeric sample columns only.
    numeric_cols = [c for c in sample_cols if pd.api.types.is_numeric_dtype(df[c])]

    presence = pd.DataFrame(index=matches[id_column].values)
    for c in numeric_cols:
        vals = matches[c]
        presence[c] = (vals.notna() & (vals != 0)).values
    return matches, presence


def search_peptide_motif(df, pattern, sequence_column="Peptide", regex=False):
    """
    Find peptides whose sequence contains a motif (substring or regex).

    Useful for locating peptides bearing a specific mutation/variant
    sequence or a sequence motif of interest.

    Parameters:
    df (pd.DataFrame): Input peptide table.
    pattern (str): Motif (literal substring, or regex if ``regex`` is True).
    sequence_column (str): Column holding peptide sequences.
    regex (bool): Treat ``pattern`` as a regular expression.

    Returns:
    pd.DataFrame: Rows whose peptide sequence matches the motif.
    """
    if sequence_column not in df.columns:
        raise ValueError(f"sequence_column '{sequence_column}' not in data")
    seqs = df[sequence_column].astype(str)
    if regex:
        mask = seqs.str.contains(pattern, regex=True, na=False)
    else:
        mask = seqs.str.contains(re.escape(pattern), na=False)
    return df.loc[mask].copy()


def _read_queries(args):
    """Collect query strings from --query or --query_file."""
    queries = []
    if args.query:
        queries.extend([q.strip() for q in args.query.split(",") if q.strip()])
    if args.query_file:
        with open(args.query_file) as fh:
            queries.extend([line.strip() for line in fh if line.strip()])
    return queries


def main():
    parser = argparse.ArgumentParser(
        description="Query proteins/peptides in an identification matrix."
    )
    parser.add_argument("--input", required=True, help="Input matrix file")
    parser.add_argument(
        "--query", help="Comma-separated list of ids/motifs to search for"
    )
    parser.add_argument("--query_file", help="File with one query per line")
    parser.add_argument(
        "--id_column", default="Protein", help="Identifier column (default: Protein)"
    )
    parser.add_argument(
        "--mode",
        default="exact",
        choices=["exact", "substring", "regex"],
        help="Matching mode (default: exact)",
    )
    parser.add_argument(
        "--sequence_column",
        default="Peptide",
        help="Peptide sequence column for motif/mutation search (default: Peptide)",
    )
    parser.add_argument(
        "--peptide_search",
        action="store_true",
        help="Search the sequence_column for the query motif instead of ids",
    )
    parser.add_argument("--output", help="Output CSV of matches + presence")

    args = parser.parse_args()

    try:
        df = load_data(args.input)
        queries = _read_queries(args)
        if not queries:
            print("Error: no queries provided (use --query or --query_file)")
            sys.exit(1)

        if args.peptide_search:
            results = pd.DataFrame()
            for q in queries:
                hit = search_peptide_motif(
                    df,
                    q,
                    sequence_column=args.sequence_column,
                    regex=(args.mode == "regex"),
                )
                results = pd.concat([results, hit])
            results = results.drop_duplicates()
            print(f"Peptide motif search found {len(results)} rows.")
            for q in queries:
                n = len(
                    search_peptide_motif(
                        df,
                        q,
                        sequence_column=args.sequence_column,
                        regex=(args.mode == "regex"),
                    )
                )
                status = "FOUND" if n else "NOT FOUND"
                print(f"  {q}: {status} ({n} peptides)")
            if args.output:
                results.to_csv(args.output, index=False)
                print(f"Saved matches to {args.output}")
            return

        matches, presence = query_matrix(
            df, queries, id_column=args.id_column, mode=args.mode
        )

        sample_cols = list(presence.columns)
        print(f"Searched {len(queries)} queries in column '{args.id_column}'.")
        for q in queries:
            sub = _match_ids(df[args.id_column], [q], args.mode)
            if not sub.any():
                print(f"  {q}: NOT FOUND")
                continue
            ids = df.loc[sub, args.id_column].astype(str).tolist()
            for ident in ids:
                if ident in presence.index:
                    present_in = [
                        c for c in sample_cols if bool(presence.loc[ident, c])
                    ]
                    print(
                        f"  {q} -> {ident}: present in "
                        f"{len(present_in)}/{len(sample_cols)} samples: {present_in}"
                    )
                else:
                    print(f"  {q} -> {ident}: matched (no numeric sample columns)")

        if args.output:
            matches.to_csv(args.output, index=False)
            print(f"Saved matches to {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
