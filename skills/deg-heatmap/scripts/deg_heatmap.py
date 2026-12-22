#!/usr/bin/env python3
"""
Clustered heatmap of differentially expressed genes/proteins (DEGs).

This script selects the top differentially expressed features ranked by a
statistic (e.g. adjusted p-value), builds an expression matrix restricted to
those features, and renders a row-scaled, hierarchically clustered heatmap
with publication-quality styling.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def load_data(path):
    """
    Load tabular data from a CSV, TSV, TXT (tab), or Excel file.

    Parameters:
    path (str): Path to the input data file.

    Returns:
    pd.DataFrame: Loaded dataframe.
    """
    file_ext = os.path.splitext(path)[1].lower()

    if file_ext == ".csv":
        df = pd.read_csv(path)
    elif file_ext in (".tsv", ".txt"):
        df = pd.read_csv(path, sep="\t")
    elif file_ext in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    else:
        raise ValueError(f"Unsupported file format: {file_ext}")

    return df


def select_top_features(
    deg_df, id_col="Gene", stat_col="padj", top_n=50, ascending=True
):
    """
    Select the top-N feature identifiers ranked by a statistic column.

    Parameters:
    deg_df (pd.DataFrame): DEG results table.
    id_col (str): Column holding feature identifiers.
    stat_col (str): Column to rank by (e.g. adjusted p-value).
    top_n (int): Number of features to return.
    ascending (bool): Sort ascending (True for p-values, smallest first).

    Returns:
    list: Ranked feature identifiers (length <= top_n).
    """
    if id_col not in deg_df.columns:
        raise ValueError(f"ID column '{id_col}' not found in DEG results.")
    if stat_col not in deg_df.columns:      # the test skills name the adjusted p-value differently
        stat_col = next((c for c in ("padj", "adj_p_value", "adj.P.Val", "q_value", "qvalue", "FDR", "pvalue", "p_value")
                         if c in deg_df.columns), stat_col)
    if stat_col not in deg_df.columns:
        raise ValueError(f"Statistic column '{stat_col}' not found in DEG results.")

    ranked = deg_df.dropna(subset=[stat_col]).sort_values(stat_col, ascending=ascending)
    return ranked[id_col].head(top_n).tolist()


def build_expression_matrix(expr_df, features, id_col, sample_columns):
    """
    Build a features x samples numeric matrix restricted to selected features.

    Parameters:
    expr_df (pd.DataFrame): Expression data table.
    features (list): Feature identifiers to keep (preserves order).
    id_col (str): Column holding feature identifiers.
    sample_columns (list): Columns to use as sample values.

    Returns:
    pd.DataFrame: Numeric matrix indexed by feature id, columns are samples.
    """
    if id_col not in expr_df.columns:
        raise ValueError(f"ID column '{id_col}' not found in expression data.")

    missing = [c for c in sample_columns if c not in expr_df.columns]
    if missing:
        raise ValueError(f"Sample columns not found in expression data: {missing}")

    indexed = expr_df.set_index(id_col)
    kept = [f for f in features if f in indexed.index]
    if not kept:
        raise ValueError("None of the selected features were found in expression data.")

    matrix = indexed.loc[kept, sample_columns].apply(pd.to_numeric, errors="coerce")
    return matrix


def plot_deg_heatmap(
    matrix_df,
    output_file,
    z_score_rows=True,
    cmap="vlag",
    cluster=True,
    title="DEG Heatmap",
):
    """
    Render a row-scaled clustered heatmap of an expression matrix.

    Parameters:
    matrix_df (pd.DataFrame): Features x samples numeric matrix.
    output_file (str): Path for the output figure (PNG, PDF, SVG).
    z_score_rows (bool): Z-score each row (feature) across samples.
    cmap (str): Diverging colormap name.
    cluster (bool): Hierarchically cluster rows and columns.
    title (str): Figure title.

    Returns:
    str: The output file path.
    """
    data = matrix_df.dropna(how="all").fillna(0.0)

    if cluster:
        z_score = 0 if z_score_rows else None
        grid = sns.clustermap(
            data,
            cmap=cmap,
            z_score=z_score,
            center=0 if z_score_rows else None,
            figsize=(12, 10),
            linewidths=0.0,
            cbar_kws={"label": "Z-score" if z_score_rows else "Expression"},
        )
        grid.fig.suptitle(title, fontweight="bold")
        grid.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(grid.fig)
    else:
        plot_data = data
        if z_score_rows:
            row_mean = data.mean(axis=1)
            row_std = data.std(axis=1).replace(0, np.nan)
            plot_data = data.sub(row_mean, axis=0).div(row_std, axis=0).fillna(0.0)

        fig, ax = plt.subplots(figsize=(12, 10))
        sns.heatmap(
            plot_data,
            cmap=cmap,
            center=0 if z_score_rows else None,
            linewidths=0.0,
            cbar_kws={"label": "Z-score" if z_score_rows else "Expression"},
            ax=ax,
        )
        ax.set_title(title, fontweight="bold", pad=15)
        fig.tight_layout()
        fig.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(fig)

    return output_file


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Create a clustered heatmap of top differentially expressed features"
        )
    )
    parser.add_argument(
        "--deg_results", required=True, help="DEG results file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--expression_data", required=True, help="Expression data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output", required=True, help="Output figure file (PNG, PDF, SVG)"
    )
    parser.add_argument(
        "--id_col", default="Gene", help="Feature identifier column (default: Gene)"
    )
    parser.add_argument(
        "--stat_col",
        default="padj",
        help="Statistic column to rank features by (default: padj)",
    )
    parser.add_argument(
        "--top_n",
        type=int,
        default=50,
        help="Number of top features to plot (default: 50)",
    )
    parser.add_argument(
        "--sample_columns",
        nargs="+",
        default=None,
        help="Sample columns in expression data (default: inferred numeric columns)",
    )
    parser.add_argument(
        "--no_cluster",
        action="store_true",
        help="Disable hierarchical clustering",
    )
    parser.add_argument("--title", default="DEG Heatmap", help="Figure title")

    args = parser.parse_args()

    try:
        print(f"Loading DEG results from: {args.deg_results}")
        deg_df = load_data(args.deg_results)
        print(f"Loading expression data from: {args.expression_data}")
        expr_df = load_data(args.expression_data)

        features = select_top_features(
            deg_df,
            id_col=args.id_col,
            stat_col=args.stat_col,
            top_n=args.top_n,
        )

        sample_columns = args.sample_columns
        if sample_columns is None:
            numeric = expr_df.drop(columns=[args.id_col], errors="ignore")
            numeric = numeric.select_dtypes(include="number")
            sample_columns = list(numeric.columns)
            print(f"Inferred {len(sample_columns)} sample columns: {sample_columns}")

        if not sample_columns:
            raise ValueError("No sample columns available in expression data.")

        matrix = build_expression_matrix(
            expr_df, features, id_col=args.id_col, sample_columns=sample_columns
        )

        plot_deg_heatmap(
            matrix,
            output_file=args.output,
            cluster=not args.no_cluster,
            title=args.title,
        )

        print(f"Plotted {matrix.shape[0]} features across {matrix.shape[1]} samples.")
        print(f"Heatmap saved to: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
