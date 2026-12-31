#!/usr/bin/env python3
"""
Pathway enrichment analysis for proteomics data.

This script performs Over-Representation Analysis (ORA) on differentially
expressed genes/proteins to identify enriched biological pathways.
"""

import argparse
import json
import os
import sys

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# Make the shared proteomics-common helpers importable when run standalone.
sys.path.insert(
    0,
    os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "..",
        "proteomics-common",
        "scripts",
    ),
)

from file_utils import get_output_filename  # noqa: E402


def run_pathway_enrichment(
    deg_df,
    gene_sets="KEGG_2021_Human",
    organism="human",
    padj_cutoff=0.05,
    comparison_col="comparison",
    selection="significance",
):
    """
    Runs Over-Representation Analysis (ORA) on significantly up/downregulated genes.

    Parameters:
    deg_df (pd.DataFrame): Output from the deg_analysis function.
    gene_sets (str or list): Enrichr library name(s)
        (e.g., 'KEGG_2021_Human', 'GO_Biological_Process_2021').
    organism (str): 'human', 'mouse', 'yeast', etc.
    padj_cutoff (float): Adjusted p-value threshold to consider a pathway enriched.
    comparison_col (str): Column name containing comparison labels.

    Returns:
    pd.DataFrame: A combined dataframe of enriched pathways for all comparisons.
    """
    all_enrichment_results = []

    # Get unique comparisons from your DEG results
    if comparison_col not in deg_df.columns:
        # If no comparison column, create a default one
        deg_df[comparison_col] = "Group2_vs_Group1"
    comparisons = deg_df[comparison_col].unique()

    for comp in comparisons:
        for direction in (["List"] if selection == "author_list" else ["Up", "Down"]):
            # 1. Extract significant genes for this comparison/direction
            mask = (
                (deg_df[comparison_col] == comp)
                & (deg_df["selected"] if "selected" in deg_df else deg_df["significant"])
                & (deg_df["selection_direction"] == direction if "selection_direction" in deg_df else deg_df["direction"] == direction)
            )

            # Get the list of gene symbols, dropping any missing values
            gene_list = deg_df.loc[mask, "Gene"].dropna().astype(str).drop_duplicates().tolist()

            # Enrichr requires at least a few genes to run meaningful statistics
            if len(gene_list) < 3:
                n = len(gene_list)
                print(f"Skipping {comp} ({direction}): Only {n} selected genes.")
                continue

            n = len(gene_list)
            print(f"Running enrichment for {comp} ({direction}) with {n} genes...")

            # 2. Run gseapy Enrichr
            try:
                enr = gp.enrichr(
                    gene_list=gene_list,
                    gene_sets=gene_sets,
                    organism=organism,
                    outdir=None,
                )  # Set to None so it doesn't write files to disk automatically

                res_df = enr.results

                # 3. Filter for significant pathways and add metadata
                sig_res = res_df[res_df["Adjusted P-value"] < padj_cutoff].copy()

                if not sig_res.empty:
                    sig_res = sig_res.copy()
                    sig_res["selection"] = selection
                    sig_res["comparison"] = comp
                    sig_res["direction"] = direction
                    all_enrichment_results.append(sig_res)
            except Exception as e:
                raise RuntimeError(f"Enrichr failed for {comp} ({direction}): {e}") from e

    # 4. Combine everything into one master dataframe
    if all_enrichment_results:
        final_enrichment_df = pd.concat(all_enrichment_results, ignore_index=True)
        # Sort by most significant pathways
        return final_enrichment_df.sort_values(
            by=["comparison", "direction", "Adjusted P-value"]
        )
    else:
        print("No significantly enriched pathways found across any groups.")
        return pd.DataFrame()


def create_enrichment_plot(
    enrichment_df, output_file, top_n=10, title="Pathway Enrichment Analysis"
):
    """
    Create a dot plot of enriched pathways.

    Parameters:
    enrichment_df (pd.DataFrame): Enrichment results
    output_file (str): Path for output plot
    top_n (int): Number of top pathways to show per comparison/direction
    title (str): Plot title
    """
    if enrichment_df.empty:
        print("No enrichment results to plot")
        return

    # Select top pathways for each comparison/direction
    top_pathways = []
    for comp in enrichment_df["comparison"].unique():
        for direction in ["Up", "Down", "List"]:
            comp_dir_df = enrichment_df[
                (enrichment_df["comparison"] == comp)
                & (enrichment_df["direction"] == direction)
            ]
            if not comp_dir_df.empty:
                top = comp_dir_df.nsmallest(top_n, "Adjusted P-value")
                top_pathways.append(top)

    if not top_pathways:
        print("No pathways to plot after filtering")
        return

    plot_df = pd.concat(top_pathways)

    # Create figure
    plt.figure(figsize=(12, max(8, len(plot_df) * 0.3)))

    # Create dot plot
    scatter = plt.scatter(
        plot_df["Odds Ratio"],
        range(len(plot_df)),
        c=-np.log10(plot_df["Adjusted P-value"]),
        cmap="viridis",
        s=100,
        alpha=0.8,
    )

    # Add labels
    plt.yticks(range(len(plot_df)), plot_df["Term"])
    plt.xlabel("Odds Ratio")
    plt.ylabel("Pathway")
    plt.title(title)

    # Add colorbar
    cbar = plt.colorbar(scatter)
    cbar.set_label("-Log10(Adjusted P-value)")

    # Add grid
    plt.grid(True, alpha=0.3, axis="x")

    # Adjust layout
    plt.tight_layout()

    # Save plot
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Enrichment plot saved to: {output_file}")


def create_enrichment_heatmap(
    enrichment_df, output_file, top_n=15, title="Pathway Enrichment Heatmap"
):
    """
    Create a heatmap of enriched pathways across comparisons.

    Parameters:
    enrichment_df (pd.DataFrame): Enrichment results
    output_file (str): Path for output plot
    top_n (int): Number of top pathways to include
    title (str): Plot title
    """
    if enrichment_df.empty:
        print("No enrichment results to plot")
        return

    # Select top pathways overall
    top_pathways = enrichment_df.nsmallest(top_n, "Adjusted P-value")["Term"].unique()

    # Create pivot table
    pivot_data = []
    for pathway in top_pathways:
        pathway_data = {"Pathway": pathway}
        for _, row in enrichment_df[enrichment_df["Term"] == pathway].iterrows():
            key = f"{row['comparison']}_{row['direction']}"
            pathway_data[key] = -np.log10(row["Adjusted P-value"])
        pivot_data.append(pathway_data)

    pivot_df = pd.DataFrame(pivot_data).set_index("Pathway").fillna(0)

    # Create heatmap
    plt.figure(
        figsize=(max(10, len(pivot_df.columns) * 1.5), max(8, len(pivot_df) * 0.4))
    )

    sns.heatmap(
        pivot_df,
        cmap="YlOrRd",
        linewidths=0.5,
        cbar_kws={"label": "-Log10(Adjusted P-value)"},
    )

    plt.title(title, fontsize=14, fontweight="bold")
    plt.xlabel("Comparison & Direction")
    plt.ylabel("Pathway")
    plt.xticks(rotation=45, ha="right")

    # Adjust layout
    plt.tight_layout()

    # Save plot
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Enrichment heatmap saved to: {output_file}")


def generate_enrichment_summary(enrichment_df):
    """
    Generate summary statistics for enrichment analysis.

    Parameters:
    enrichment_df (pd.DataFrame): Enrichment results

    Returns:
    dict: Summary statistics
    """
    if enrichment_df.empty:
        return {"total_enriched_pathways": 0}

    summary = {
        "total_enriched_pathways": len(enrichment_df),
        "comparisons": list(enrichment_df["comparison"].unique()),
        "enriched_by_comparison": enrichment_df["comparison"].value_counts().to_dict(),
        "enriched_by_direction": enrichment_df["direction"].value_counts().to_dict(),
        "top_pathways": enrichment_df.nsmallest(10, "Adjusted P-value")[
            ["Term", "Adjusted P-value", "comparison", "direction"]
        ].to_dict("records"),
        "min_padj": enrichment_df["Adjusted P-value"].min(),
        "max_odds_ratio": enrichment_df["Odds Ratio"].max(),
        "mean_genes_per_pathway": enrichment_df["Overlap"]
        .apply(lambda x: int(x.split("/")[0]))
        .mean(),
    }

    return summary


def load_deg_results(file_path):
    """
    Load DEG results from file.

    Parameters:
    file_path (str): Path to DEG results file

    Returns:
    pd.DataFrame: Loaded dataframe
    """
    file_ext = os.path.splitext(file_path)[1].lower()

    if file_ext == ".csv":
        df = pd.read_csv(file_path)
    elif file_ext == ".tsv" or file_ext == ".txt":
        df = pd.read_csv(file_path, sep="\t")
    elif file_ext in [".xlsx", ".xls"]:
        df = pd.read_excel(file_path)
    else:
        raise ValueError(f"Unsupported file format: {file_ext}")

    return df


def select_genes(table, mode, threshold=None, author=None):
    table = table.copy()
    if "Gene" not in table:
        raise ValueError("Missing Gene column")
    if mode == "significance":
        table["selected"] = table["significant"].eq(True)
        table["selection_direction"] = table["direction"]
    elif mode == "fold_change":
        if threshold is None or not np.isfinite(threshold) or threshold <= 1:
            raise ValueError("A linear fold threshold above 1 is required")
        ratios = pd.to_numeric(table["fold_change"], errors="coerce")
        table["selected"] = np.isfinite(ratios) & (ratios >= 0) & ((ratios >= threshold) | (ratios <= 1 / threshold))
        table["selection_direction"] = np.where(ratios >= threshold, "Up", "Down")
    elif mode == "author_list":
        if author is None:
            raise ValueError("Supply author_genes.csv")
        key = "Gene" if "Gene" in author else "Protein"
        ids = set(author[key].dropna().astype(str).str.strip()) - {""}
        available = table[key].astype("string").str.strip()
        missing = ids - set(available[table["Gene"].notna()].dropna())
        if missing or not ids:
            raise ValueError(f"Author list empty or {len(missing)} IDs lack a gene mapping")
        table["selected"] = available.isin(ids)
        table["selection_direction"] = "List"
    else:
        raise ValueError("Unsupported selection method")
    return table


def main():
    parser = argparse.ArgumentParser(
        description="Pathway enrichment analysis for proteomics data"
    )

    # Required arguments
    parser.add_argument(
        "--deg_results", required=True, help="DEG results file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output_dir", required=True, help="Output directory for results"
    )

    # Enrichment parameters
    parser.add_argument(
        "--gene_sets",
        default="KEGG_2021_Human",
        help="Enrichr library name(s) (comma-separated for multiple)",
    )
    parser.add_argument(
        "--organism", default="human", help="Organism (human, mouse, yeast, etc.)"
    )
    parser.add_argument(
        "--padj_cutoff",
        type=float,
        default=0.05,
        help="Adjusted p-value threshold for enrichment",
    )
    parser.add_argument(
        "--comparison_col",
        default="comparison",
        help="Column name containing comparison labels",
    )

    # Visualization
    parser.add_argument(
        "--create_dot_plot", action="store_true", help="Create enrichment dot plot"
    )
    parser.add_argument(
        "--create_heatmap", action="store_true", help="Create enrichment heatmap"
    )
    parser.add_argument(
        "--top_n_pathways",
        type=int,
        default=10,
        help="Number of top pathways to show in plots",
    )

    parser.add_argument("--selection", choices=["significance", "fold_change", "author_list"], default="significance")
    parser.add_argument("--fold_threshold", type=float)
    parser.add_argument("--input_author")
    args = parser.parse_args()

    try:
        # Create output directory
        os.makedirs(args.output_dir, exist_ok=True)

        # Load DEG results
        print(f"Loading DEG results from: {args.deg_results}")
        deg_df = load_deg_results(args.deg_results)
        print(f"Loaded {len(deg_df)} DEG results")

        # Check required columns
        required_cols = ["Gene"] + {"significance": ["significant", "direction"],
                                    "fold_change": ["fold_change"], "author_list": []}[args.selection]
        missing_cols = [col for col in required_cols if col not in deg_df.columns]
        if missing_cols:
            print(f"Error: Missing required columns: {missing_cols}")
            print(f"Available columns: {list(deg_df.columns)}")
            sys.exit(1)

        # Keep list membership distinct from results of a statistical test.
        author = pd.read_csv(args.input_author) if args.input_author else None
        deg_df = select_genes(deg_df, args.selection, args.fold_threshold, author)
        print(f"Selected {deg_df['selected'].sum()} rows by {args.selection}")

        # Parse gene sets
        if "," in args.gene_sets:
            gene_sets_list = [gs.strip() for gs in args.gene_sets.split(",")]
        else:
            gene_sets_list = args.gene_sets

        # Run pathway enrichment
        print("\nRunning pathway enrichment analysis...")
        print(f"  Gene sets: {gene_sets_list}")
        print(f"  Organism: {args.organism}")
        print(f"  P-value cutoff: {args.padj_cutoff}")

        enrichment_df = run_pathway_enrichment(
            deg_df=deg_df,
            gene_sets=gene_sets_list,
            organism=args.organism,
            padj_cutoff=args.padj_cutoff,
            comparison_col=args.comparison_col,
            selection=args.selection,
        )

        # Save results
        if not enrichment_df.empty:
            # Generate output file names using flexible naming
            results_file = get_output_filename(
                "pathway_results", args.deg_results, args.output_dir
            )
            summary_file = get_output_filename(
                "enrichment_summary", args.deg_results, args.output_dir
            )

            enrichment_df.to_csv(results_file, index=False)
            print(f"Enrichment results saved to: {results_file}")

            # Generate summary
            summary = generate_enrichment_summary(enrichment_df)
            print("\nEnrichment Analysis Summary:")
            print(f"  Total enriched pathways: {summary['total_enriched_pathways']}")
            print(f"  Comparisons: {', '.join(summary['comparisons'])}")
            print(f"  Minimum adjusted p-value: {summary['min_padj']:.2e}")

            # Save summary
            with open(summary_file, "w") as f:
                json.dump(summary, f, indent=2, default=str)
            print(f"Enrichment summary saved to: {summary_file}")

            # Create visualizations
            if args.create_dot_plot:
                dot_file = get_output_filename(
                    "pathway_dot_plot", args.deg_results, args.output_dir
                )
                create_enrichment_plot(
                    enrichment_df,
                    dot_file,
                    top_n=args.top_n_pathways,
                    title="Pathway Enrichment Analysis",
                )

            if args.create_heatmap:
                heatmap_file = get_output_filename(
                    "pathway_heatmap", args.deg_results, args.output_dir
                )
                create_enrichment_heatmap(
                    enrichment_df,
                    heatmap_file,
                    top_n=args.top_n_pathways,
                    title="Pathway Enrichment Heatmap",
                )

        else:
            print("\nNo significantly enriched pathways found.")
            pd.DataFrame(columns=["Term", "Adjusted P-value", "comparison", "direction", "selection"]).to_csv(
                os.path.join(args.output_dir, "pathway_enrichment_results.csv"), index=False)

        print("\nPathway enrichment analysis completed!")
        print(f"All results saved to: {args.output_dir}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
