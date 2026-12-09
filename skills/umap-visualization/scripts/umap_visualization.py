#!/usr/bin/env python3
"""
UMAP visualization of high-dimensional proteomics data.

This script projects samples from a proteomics intensity table into a 2D
UMAP embedding and renders a publication-quality scatter plot. Samples are
treated as points (the intensity matrix is transposed so each sample is a
row), revealing sample relationships, clusters, and outliers.

The heavy UMAP computation (``run_umap``) and the plotting (``plot_embedding``)
are kept in separate functions so the pure data-preparation and plotting code
can be tested without ``umap-learn`` installed.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import umap
from matplotlib import rcParams


def set_scientific_style():
    """Configure matplotlib for scientific publication quality."""
    rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 10,
            "axes.labelsize": 11,
            "axes.titlesize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
            "figure.titlesize": 12,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.1,
            "axes.linewidth": 0.8,
            "grid.linewidth": 0.5,
            "lines.linewidth": 1.5,
        }
    )


def load_data(file_path):
    """
    Load tabular proteomics data from file.

    Parameters:
    file_path (str): Path to input file (CSV, TSV, TXT, or Excel)

    Returns:
    pd.DataFrame: Loaded dataframe
    """
    file_ext = os.path.splitext(file_path)[1].lower()

    if file_ext == ".csv":
        df = pd.read_csv(file_path)
    elif file_ext in [".tsv", ".txt"]:
        df = pd.read_csv(file_path, sep="\t")
    elif file_ext in [".xlsx", ".xls"]:
        df = pd.read_excel(file_path)
    else:
        raise ValueError(f"Unsupported file format: {file_ext}")

    return df


def prepare_matrix(df, id_columns=["Protein", "Gene"]):
    """
    Build the samples-as-rows numeric matrix from a proteomics dataframe.

    All columns except ``id_columns`` are treated as samples. Values are
    coerced to numeric, missing values are filled with zero, and the matrix is
    transposed so that each SAMPLE is one row (a point in the embedding).

    Parameters:
    df (pd.DataFrame): Input dataframe with identifier and sample columns
    id_columns (list): Columns that are NOT samples (metadata columns)

    Returns:
    tuple: (matrix, labels) where matrix is a (n_samples, n_proteins) ndarray
           and labels is the list of sample names (one per row).
    """
    sample_cols = [col for col in df.columns if col not in id_columns]

    if not sample_cols:
        raise ValueError(f"No sample columns found. ID columns: {id_columns}")

    numeric = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)

    # Transpose: rows become samples, columns become proteins.
    matrix = numeric.to_numpy().T
    labels = list(sample_cols)

    return matrix, labels


def run_umap(
    data_matrix,
    n_neighbors=15,
    min_dist=0.1,
    metric="correlation",
    n_components=2,
    random_state=42,
):
    """
    Compute a UMAP embedding of a samples-as-rows data matrix.

    This is the only function that uses ``umap``.

    Parameters:
    data_matrix (ndarray): (n_samples, n_features) numeric matrix
    n_neighbors (int): Size of the local neighborhood
    min_dist (float): Minimum distance between embedded points
    metric (str): Distance metric (e.g. correlation, euclidean, cosine)
    n_components (int): Number of embedding dimensions
    random_state (int): Random seed for reproducibility

    Returns:
    ndarray: (n_samples, n_components) embedding
    """
    data_matrix = np.asarray(data_matrix, dtype=float)
    n_samples = data_matrix.shape[0]

    # n_neighbors must be strictly less than the number of samples.
    effective_neighbors = min(n_neighbors, max(2, n_samples - 1))

    reducer = umap.UMAP(
        n_neighbors=effective_neighbors,
        min_dist=min_dist,
        metric=metric,
        n_components=n_components,
        random_state=random_state,
    )
    embedding = reducer.fit_transform(data_matrix)

    return np.asarray(embedding)


def plot_embedding(
    embedding,
    labels,
    output_file,
    title="UMAP",
    figsize=(10, 8),
):
    """
    Render a 2D scatter plot of a precomputed UMAP embedding.

    This function does NOT use ``umap`` (only matplotlib and numpy), so it can
    be tested without ``umap-learn`` installed.

    Parameters:
    embedding (ndarray): (n_samples, 2) embedding coordinates
    labels (list): Sample names, one per point (used for coloring/annotation)
    output_file (str): Path for the output plot file (PNG, PDF, SVG)
    title (str): Plot title
    figsize (tuple): Figure size (width, height) in inches

    Returns:
    str: The output file path that was written.
    """
    set_scientific_style()

    embedding = np.asarray(embedding, dtype=float)
    if embedding.ndim != 2 or embedding.shape[1] < 2:
        raise ValueError("embedding must be a 2D array with at least 2 columns")

    n_points = embedding.shape[0]
    labels = list(labels) if labels is not None else [str(i) for i in range(n_points)]

    cmap = plt.get_cmap("viridis")
    colors = cmap(np.linspace(0.1, 0.9, max(n_points, 1)))

    fig, ax = plt.subplots(figsize=figsize)

    for i in range(n_points):
        ax.scatter(
            embedding[i, 0],
            embedding[i, 1],
            color=colors[i],
            edgecolor="black",
            linewidth=0.5,
            s=80,
            label=labels[i],
        )
        ax.annotate(
            labels[i],
            (embedding[i, 0], embedding[i, 1]),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=8,
        )

    ax.set_xlabel("UMAP 1", fontweight="bold")
    ax.set_ylabel("UMAP 2", fontweight="bold")
    ax.set_title(title, fontweight="bold", pad=15)
    ax.grid(True, linestyle="--", alpha=0.5)
    ax.set_axisbelow(True)

    if n_points <= 20:
        ax.legend(
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=False,
            title="Sample",
        )

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return output_file


def main():
    parser = argparse.ArgumentParser(
        description=("Project proteomics samples into a 2D UMAP embedding and plot it")
    )

    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/TXT/Excel)"
    )
    parser.add_argument(
        "--output", required=True, help="Output plot file (PNG, PDF, SVG)"
    )
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Identifier columns to exclude from samples (default: Protein Gene)",
    )
    parser.add_argument(
        "--n_neighbors",
        type=int,
        default=15,
        help="Size of local neighborhood (default: 15)",
    )
    parser.add_argument(
        "--min_dist",
        type=float,
        default=0.1,
        help="Minimum distance between embedded points (default: 0.1)",
    )
    parser.add_argument(
        "--metric",
        default="correlation",
        help="Distance metric (default: correlation)",
    )
    parser.add_argument(
        "--title",
        default="UMAP Projection of Proteomics Data",
        help="Plot title",
    )

    args = parser.parse_args()

    try:
        print(f"Loading data from: {args.input}")
        df = load_data(args.input)
        print(f"Loaded {len(df)} proteins with {len(df.columns)} columns")

        missing_id_cols = [col for col in args.id_columns if col not in df.columns]
        if missing_id_cols:
            print(f"Warning: Some ID columns not found: {missing_id_cols}")
            print(f"Available columns: {list(df.columns)}")

        matrix, labels = prepare_matrix(df, id_columns=args.id_columns)
        print(f"Built matrix with {matrix.shape[0]} samples (points): {labels}")
        print(f"Each sample described by {matrix.shape[1]} proteins")

        print("\nComputing UMAP embedding...")
        embedding = run_umap(
            matrix,
            n_neighbors=args.n_neighbors,
            min_dist=args.min_dist,
            metric=args.metric,
            n_components=2,
        )

        print("Rendering plot...")
        plot_embedding(
            embedding,
            labels=labels,
            output_file=args.output,
            title=args.title,
        )

        print(f"\nUMAP plot successfully created: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
