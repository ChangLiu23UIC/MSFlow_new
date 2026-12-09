"""Shared plotting helpers for proteomics analysis + plotting skills.

Lives in proteomics-analysis/scripts/ so the analysis scripts can import it
as a sibling. Standalone plot scripts in proteomics-plotting/scripts/ add
this directory to sys.path so they can reuse the same helpers (single
source of truth, no duplication).
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats as _scipy_stats
from statsmodels.nonparametric.smoothers_lowess import lowess


# ── DEG plots ────────────────────────────────────────────────────────────────


def plot_volcano(
    results: pd.DataFrame,
    output_file: str,
    fc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    title: str = "Volcano Plot",
) -> None:
    """Save a volcano plot (log2FC vs -log10 padj) of DEG results."""
    plot_df = results.dropna(subset=["log2FC", "padj"]).copy()
    plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"])

    plt.figure(figsize=(10, 8))

    colors = []
    for _, row in plot_df.iterrows():
        if row["padj"] < padj_threshold and abs(row["log2FC"]) > fc_threshold:
            colors.append("red" if row["log2FC"] > 0 else "blue")
        else:
            colors.append("gray")

    plt.scatter(plot_df["log2FC"], plot_df["neg_log10_padj"], c=colors, alpha=0.6, s=20)

    plt.axhline(y=-np.log10(padj_threshold), color="black", linestyle="--", alpha=0.5,
                label=f"FDR={padj_threshold}")
    plt.axvline(x=fc_threshold, color="black", linestyle="--", alpha=0.5,
                label=f"FC={fc_threshold}")
    plt.axvline(x=-fc_threshold, color="black", linestyle="--", alpha=0.5)

    up_sig = plot_df[(plot_df["padj"] < padj_threshold) & (plot_df["log2FC"] > fc_threshold)]
    down_sig = plot_df[(plot_df["padj"] < padj_threshold) & (plot_df["log2FC"] < -fc_threshold)]
    plt.legend(
        [
            f"Up-regulated ({len(up_sig)})",
            f"Down-regulated ({len(down_sig)})",
            f"Not significant ({len(plot_df) - len(up_sig) - len(down_sig)})",
            "FDR threshold", "FC threshold",
        ],
        loc="best", frameon=True,
    )

    plt.xlabel("Log2 Fold Change")
    plt.ylabel("-Log10 Adjusted P-value")
    plt.title(title)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Volcano plot saved to: {output_file}")


def plot_ma(
    results: pd.DataFrame,
    output_file: str,
    padj_threshold: float = 0.05,
    fc_threshold: float = 1.0,
    title: str = "MA Plot",
) -> None:
    """Save an MA plot (mean expression vs log2FC) with LOWESS trend line."""
    plot_df = results.dropna(subset=["log2FC", "padj", "mean_group1", "mean_group2"]).copy()
    plot_df["mean_expression"] = (plot_df["mean_group1"] + plot_df["mean_group2"]) / 2

    plt.figure(figsize=(10, 8))

    colors = []
    for _, row in plot_df.iterrows():
        if row["padj"] < padj_threshold and abs(row["log2FC"]) > fc_threshold:
            colors.append("red" if row["log2FC"] > 0 else "blue")
        else:
            colors.append("gray")

    plt.scatter(plot_df["mean_expression"], plot_df["log2FC"], c=colors, alpha=0.6, s=20)
    plt.axhline(y=0, color="black", linestyle="-", alpha=0.3)
    plt.axhline(y=fc_threshold, color="black", linestyle="--", alpha=0.5)
    plt.axhline(y=-fc_threshold, color="black", linestyle="--", alpha=0.5)

    smoothed = lowess(plot_df["log2FC"], plot_df["mean_expression"], frac=0.3, it=3)
    plt.plot(smoothed[:, 0], smoothed[:, 1], "orange", linewidth=2, label="Trend line")

    plt.xlabel("Mean Expression (log2)")
    plt.ylabel("Log2 Fold Change")
    plt.title(title)
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"MA plot saved to: {output_file}")


def plot_deg_heatmap(
    deg_results: pd.DataFrame,
    intensity_matrix: pd.DataFrame,
    output_file: str,
    top_n: int = 50,
    id_column: str = "Protein",
    sample_columns: list[str] | None = None,
    z_score_rows: bool = True,
    title: str = "Top DEG Heatmap",
    cmap: str = "RdBu_r",
) -> None:
    """Heatmap of intensity values for the top-N significant DEG proteins.

    deg_results: output of deg_analysis (must have id_column + 'padj' + 'significant').
    intensity_matrix: log-transformed sample intensity table (id_column + sample columns).
    Rows are z-scored across samples so relative pattern dominates absolute scale.
    """
    if deg_results.empty or intensity_matrix.empty:
        print("DEG results or intensity matrix empty; skipping heatmap")
        return

    # Pick top-N by smallest padj (preferring significant first if any).
    sig = deg_results[deg_results.get("significant", False) == True]  # noqa: E712
    pool = sig if not sig.empty else deg_results
    top = pool.nsmallest(top_n, "padj")
    if id_column not in top.columns:
        raise ValueError(f"DEG results missing id_column '{id_column}'")
    top_ids = top[id_column].astype(str).tolist()

    # Subset intensities to those proteins, ordered by padj (most-significant first)
    if id_column not in intensity_matrix.columns:
        raise ValueError(f"Intensity matrix missing id_column '{id_column}'")
    int_subset = intensity_matrix.set_index(id_column).reindex(top_ids).dropna(how="all")
    if int_subset.empty:
        print(f"No matching proteins between deg_results and intensity matrix on '{id_column}'")
        return

    # Pick sample columns (numeric cols if not specified)
    if sample_columns is None:
        sample_columns = [
            c for c in int_subset.columns
            if pd.api.types.is_numeric_dtype(int_subset[c])
        ]
    if not sample_columns:
        print("No numeric sample columns found in intensity matrix")
        return

    matrix = int_subset[sample_columns].apply(pd.to_numeric, errors="coerce")
    if z_score_rows:
        # Per-row z-score; rows with zero variance go to 0 (avoid NaN)
        row_mean = matrix.mean(axis=1)
        row_std = matrix.std(axis=1).replace(0, np.nan)
        matrix = matrix.sub(row_mean, axis=0).div(row_std, axis=0).fillna(0)

    height = max(8, min(0.2 * len(matrix), 24))
    width = max(8, min(0.6 * len(sample_columns), 20))
    plt.figure(figsize=(width, height))
    sns.heatmap(
        matrix, cmap=cmap, center=0 if z_score_rows else None,
        cbar_kws={"label": "Z-score" if z_score_rows else "Intensity"},
        yticklabels=True, xticklabels=True, linewidths=0,
    )
    plt.title(f"{title}  (top {len(matrix)} of {len(deg_results)})", fontsize=14, fontweight="bold")
    plt.xlabel("Sample")
    plt.ylabel(id_column)
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0, fontsize=max(4, min(8, 200 // max(1, len(matrix)))))
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"DEG heatmap saved to: {output_file}")


# ── Correlation plots ────────────────────────────────────────────────────────


def plot_correlation_heatmap(
    corr_matrix: pd.DataFrame,
    output_file: str,
    title: str = "Sample Correlation Heatmap",
    cmap: str = "RdBu_r",
    annot: bool = True,
    figsize: tuple[int, int] = (10, 8),
) -> None:
    """Save a heatmap of the sample-correlation matrix."""
    plt.figure(figsize=figsize)
    sns.heatmap(
        corr_matrix, annot=annot, cmap=cmap, center=0, square=True,
        linewidths=0.5, cbar_kws={"shrink": 0.8},
    )
    plt.title(title, fontsize=14, fontweight="bold")
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Correlation heatmap saved to: {output_file}")


def plot_correlation_clustermap(
    corr_matrix: pd.DataFrame,
    output_file: str,
    title: str = "Sample Correlation Clustermap",
    cmap: str = "RdBu_r",
    figsize: tuple[int, int] = (12, 10),
) -> None:
    """Save a hierarchically-clustered correlation heatmap."""
    g = sns.clustermap(
        corr_matrix, cmap=cmap, center=0, figsize=figsize,
        dendrogram_ratio=0.15, cbar_pos=(0.02, 0.8, 0.03, 0.18), linewidths=0.5,
    )
    g.fig.suptitle(title, fontsize=14, fontweight="bold", y=1.02)
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Correlation clustermap saved to: {output_file}")


def plot_correlation_scatter(
    intensity_matrix: pd.DataFrame,
    output_file: str,
    sample_x: str,
    sample_y: str,
    id_column: str = "Protein",
    method: str = "pearson",
    log_scale: bool = False,
    title: str | None = None,
) -> None:
    """Scatter of `sample_x` vs `sample_y` intensities with linear fit + R/R²/p annotated.

    Classic proteomics QC plot. Drops rows missing either sample. Pearson is
    the default — Spearman if you pass method='spearman'. log_scale=True
    plots in log space (already-log values: leave False).
    """
    if sample_x not in intensity_matrix.columns or sample_y not in intensity_matrix.columns:
        raise ValueError(f"Samples '{sample_x}' and/or '{sample_y}' not in intensity matrix columns")

    x_raw = pd.to_numeric(intensity_matrix[sample_x], errors="coerce")
    y_raw = pd.to_numeric(intensity_matrix[sample_y], errors="coerce")
    mask = (~x_raw.isna()) & (~y_raw.isna())
    if log_scale:
        mask &= (x_raw > 0) & (y_raw > 0)
    x = x_raw[mask].values
    y = y_raw[mask].values

    if len(x) < 3:
        print(f"Too few points ({len(x)}) for scatter; skipping")
        return

    # Correlation
    if method.lower() == "spearman":
        r, p = _scipy_stats.spearmanr(x, y)
        r_label = "Spearman ρ"
    else:
        r, p = _scipy_stats.pearsonr(x, y)
        r_label = "Pearson r"
    r2 = r * r

    # Linear fit (least squares) on the values as displayed
    fit_x = np.log10(x) if log_scale else x
    fit_y = np.log10(y) if log_scale else y
    slope, intercept = np.polyfit(fit_x, fit_y, 1)
    line_x = np.linspace(fit_x.min(), fit_x.max(), 100)
    line_y = slope * line_x + intercept

    plt.figure(figsize=(8, 8))
    plt.scatter(x, y, s=14, alpha=0.4, edgecolors="none")

    # Plot fit line back in original space if not log
    if log_scale:
        plt.plot(10 ** line_x, 10 ** line_y, "r-", linewidth=2, label="Linear fit (log space)")
        plt.xscale("log")
        plt.yscale("log")
    else:
        plt.plot(line_x, line_y, "r-", linewidth=2, label="Linear fit")

    # Identity line for reference
    lo = min(min(x), min(y))
    hi = max(max(x), max(y))
    plt.plot([lo, hi], [lo, hi], "k--", linewidth=1, alpha=0.5, label="y = x")

    # Annotation box
    annot = (
        f"{r_label} = {r:.4f}\n"
        f"R² = {r2:.4f}\n"
        f"p = {p:.2e}\n"
        f"n = {len(x):,}\n"
        f"slope = {slope:.3f}\n"
        f"intercept = {intercept:.3f}"
    )
    plt.text(
        0.04, 0.96, annot, transform=plt.gca().transAxes,
        verticalalignment="top", horizontalalignment="left",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray", alpha=0.85),
        fontsize=10, family="monospace",
    )

    plt.xlabel(sample_x)
    plt.ylabel(sample_y)
    plt.title(title or f"{sample_x} vs {sample_y}")
    plt.legend(loc="lower right")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Correlation scatter saved to: {output_file}")


def plot_correlation_pairs(
    intensity_matrix: pd.DataFrame,
    output_file: str,
    sample_columns: list[str] | None = None,
    method: str = "pearson",
    max_samples: int = 8,
    title: str = "Pairwise sample correlation",
) -> None:
    """Grid of scatter plots across samples. Lower triangle: scatter + linear fit;
    upper triangle: correlation coefficient; diagonal: KDE of intensities.

    Caps at max_samples to keep the figure readable. If more samples are passed,
    the first max_samples are used.
    """
    if sample_columns is None:
        sample_columns = [
            c for c in intensity_matrix.columns
            if pd.api.types.is_numeric_dtype(intensity_matrix[c])
        ]
    sample_columns = sample_columns[:max_samples]
    if len(sample_columns) < 2:
        print(f"Need ≥2 sample columns; got {len(sample_columns)}")
        return

    data = intensity_matrix[sample_columns].apply(pd.to_numeric, errors="coerce").dropna(how="any")
    if data.empty:
        print("No common non-NaN rows across selected samples; skipping pairs plot")
        return

    g = sns.PairGrid(data, height=2.2, diag_sharey=False)
    g.map_lower(sns.regplot, scatter_kws={"s": 8, "alpha": 0.3, "edgecolor": "none"},
                line_kws={"color": "red", "linewidth": 1.5})
    g.map_diag(sns.kdeplot, fill=True, alpha=0.5)

    # Upper triangle: annotate r value
    def _annot(x, y, **kwargs):
        if method.lower() == "spearman":
            r, _ = _scipy_stats.spearmanr(x, y)
            label = "ρ"
        else:
            r, _ = _scipy_stats.pearsonr(x, y)
            label = "r"
        ax = plt.gca()
        ax.annotate(
            f"{label} = {r:.3f}\nR² = {r * r:.3f}",
            xy=(0.5, 0.5), xycoords=ax.transAxes,
            ha="center", va="center", fontsize=11,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray", alpha=0.85),
        )
        ax.set_xticks([])
        ax.set_yticks([])

    g.map_upper(_annot)
    g.fig.suptitle(title, fontsize=14, fontweight="bold", y=1.01)
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Pairwise correlation plot saved to: {output_file}")


def plot_correlation_distribution(corr_matrix: pd.DataFrame, output_file: str) -> None:
    """Save a histogram + KDE of the off-diagonal correlation values."""
    upper_triangle = corr_matrix.where(
        np.triu(np.ones(corr_matrix.shape), k=1).astype(bool)
    )
    corr_values = upper_triangle.stack().values

    plt.figure(figsize=(10, 6))
    plt.hist(corr_values, bins=30, alpha=0.7, edgecolor="black", density=True)
    kde = _scipy_stats.gaussian_kde(corr_values[~np.isnan(corr_values)])
    x_range = np.linspace(min(corr_values), max(corr_values), 100)
    plt.plot(x_range, kde(x_range), "r-", linewidth=2)

    mean_corr = np.nanmean(corr_values)
    plt.axvline(x=mean_corr, color="green", linestyle="--", linewidth=2,
                label=f"Mean = {mean_corr:.3f}")
    plt.title("Distribution of Sample Correlations", fontsize=14, fontweight="bold")
    plt.xlabel("Correlation Coefficient")
    plt.ylabel("Density")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Correlation distribution plot saved to: {output_file}")


# ── Dimensionality reduction ─────────────────────────────────────────────────


def plot_umap(
    intensity_matrix: pd.DataFrame,
    output_file: str,
    sample_columns: list[str] | None = None,
    group_assignment: dict[str, str] | None = None,
    method: str = "auto",
    title: str | None = None,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    random_state: int = 42,
) -> None:
    """2D embedding of samples (rows = proteins, cols = samples).

    method="auto" uses UMAP if umap-learn is installed, otherwise PCA.
    "umap" or "pca" force a specific algorithm. group_assignment maps
    sample column names → group label for color.
    """
    if intensity_matrix.empty:
        print("Empty intensity matrix; skipping UMAP/PCA")
        return

    if sample_columns is None:
        sample_columns = [
            c for c in intensity_matrix.columns
            if pd.api.types.is_numeric_dtype(intensity_matrix[c])
        ]
    if len(sample_columns) < 3:
        print(f"Need ≥3 samples for projection; got {len(sample_columns)}")
        return

    # Samples × proteins matrix (rows = samples)
    matrix = intensity_matrix[sample_columns].apply(pd.to_numeric, errors="coerce").T
    matrix = matrix.dropna(axis=1, how="any")  # drop proteins with NaN in any sample
    if matrix.empty:
        print("All proteins have NaNs across samples; nothing to embed")
        return

    chosen = method
    if method == "auto":
        try:
            import umap  # noqa: F401
            chosen = "umap"
        except ImportError:
            chosen = "pca"

    if chosen == "umap":
        try:
            import umap as umap_lib
            reducer = umap_lib.UMAP(
                n_neighbors=min(n_neighbors, max(2, matrix.shape[0] - 1)),
                min_dist=min_dist, n_components=2, random_state=random_state,
            )
            coords = reducer.fit_transform(matrix.values)
            algo_label = "UMAP"
        except ImportError:
            print("umap-learn not installed; falling back to PCA")
            chosen = "pca"

    if chosen == "pca":
        from sklearn.decomposition import PCA
        coords = PCA(n_components=2, random_state=random_state).fit_transform(matrix.values)
        algo_label = "PCA"

    plt.figure(figsize=(9, 7))
    sample_names = list(matrix.index)
    if group_assignment:
        groups = [group_assignment.get(s, "ungrouped") for s in sample_names]
        unique_groups = sorted(set(groups))
        palette = sns.color_palette("tab10", n_colors=len(unique_groups))
        for i, g in enumerate(unique_groups):
            mask = [grp == g for grp in groups]
            xs = [coords[j, 0] for j, m in enumerate(mask) if m]
            ys = [coords[j, 1] for j, m in enumerate(mask) if m]
            plt.scatter(xs, ys, label=g, color=palette[i], s=80, alpha=0.85, edgecolors="k", linewidths=0.5)
        plt.legend(loc="best", frameon=True, title="Group")
    else:
        plt.scatter(coords[:, 0], coords[:, 1], s=80, alpha=0.85, edgecolors="k", linewidths=0.5)

    for i, s in enumerate(sample_names):
        plt.annotate(s, (coords[i, 0], coords[i, 1]), fontsize=7, alpha=0.7,
                     xytext=(3, 3), textcoords="offset points")

    plt.xlabel(f"{algo_label} 1")
    plt.ylabel(f"{algo_label} 2")
    plt.title(title or f"{algo_label} of {len(sample_names)} samples × {matrix.shape[1]} proteins")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"{algo_label} plot saved to: {output_file}")


# ── Venn diagram ─────────────────────────────────────────────────────────────


def plot_venn(
    sets: dict[str, set[str]],
    output_file: str,
    title: str = "Overlap of significant proteins",
) -> None:
    """Save a venn diagram of 2 or 3 named protein sets.

    sets: e.g. {"Comparison A up": {"P1", "P2", ...}, "Comparison B up": {...}}
    Falls back to a bar+textual summary if matplotlib_venn is unavailable.
    """
    if not sets:
        print("No sets to plot")
        return
    if len(sets) > 3:
        print(f"Venn supports 2-3 sets; got {len(sets)}. Plotting first 3 only.")
        sets = dict(list(sets.items())[:3])

    labels = list(sets.keys())
    values = [sets[k] for k in labels]
    plt.figure(figsize=(8, 8))

    try:
        from matplotlib_venn import venn2, venn3
        if len(values) == 2:
            venn2(values, set_labels=labels)
        else:
            venn3(values, set_labels=labels)
    except ImportError:
        # Fallback: bar of set sizes + listed pairwise overlaps in title
        sizes = [len(s) for s in values]
        plt.bar(labels, sizes)
        plt.ylabel("Set size")
        if len(values) == 2:
            overlap = len(values[0] & values[1])
            plt.title(f"{title}\n(matplotlib_venn unavailable; overlap = {overlap})")
        else:
            plt.title(f"{title}\n(matplotlib_venn unavailable)")
        plt.xticks(rotation=15, ha="right")

    if "title" not in (getattr(plt.gca(), "get_title", lambda: "")()):
        plt.title(title, fontsize=14, fontweight="bold")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Venn diagram saved to: {output_file}")


# ── Pathway enrichment plots ─────────────────────────────────────────────────


def plot_pathway_dot(
    enrichment_df: pd.DataFrame,
    output_file: str,
    top_n: int = 10,
    title: str = "Pathway Enrichment Analysis",
) -> None:
    """Save a dot plot of top enriched pathways (Odds Ratio x −log10 padj)."""
    if enrichment_df.empty:
        print("No enrichment results to plot")
        return

    top_pathways = []
    for comp in enrichment_df["comparison"].unique():
        for direction in ["Up", "Down"]:
            comp_dir_df = enrichment_df[
                (enrichment_df["comparison"] == comp)
                & (enrichment_df["direction"] == direction)
            ]
            if not comp_dir_df.empty:
                top_pathways.append(comp_dir_df.nsmallest(top_n, "Adjusted P-value"))

    if not top_pathways:
        print("No pathways to plot after filtering")
        return

    plot_df = pd.concat(top_pathways)
    plt.figure(figsize=(12, max(8, len(plot_df) * 0.3)))
    scatter = plt.scatter(
        plot_df["Odds Ratio"], range(len(plot_df)),
        c=-np.log10(plot_df["Adjusted P-value"]),
        cmap="viridis", s=100, alpha=0.8,
    )
    plt.yticks(range(len(plot_df)), plot_df["Term"])
    plt.xlabel("Odds Ratio")
    plt.ylabel("Pathway")
    plt.title(title)
    cbar = plt.colorbar(scatter)
    cbar.set_label("-Log10(Adjusted P-value)")
    plt.grid(True, alpha=0.3, axis="x")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Enrichment dot plot saved to: {output_file}")


def plot_pathway_heatmap(
    enrichment_df: pd.DataFrame,
    output_file: str,
    top_n: int = 15,
    title: str = "Pathway Enrichment Heatmap",
) -> None:
    """Save a heatmap of enriched pathways across comparisons."""
    if enrichment_df.empty:
        print("No enrichment results to plot")
        return

    top_pathways = enrichment_df.nsmallest(top_n, "Adjusted P-value")["Term"].unique()
    pivot_data = []
    for pathway in top_pathways:
        pathway_data = {"Pathway": pathway}
        for _, row in enrichment_df[enrichment_df["Term"] == pathway].iterrows():
            key = f"{row['comparison']}_{row['direction']}"
            pathway_data[key] = -np.log10(row["Adjusted P-value"])
        pivot_data.append(pathway_data)

    pivot_df = pd.DataFrame(pivot_data).set_index("Pathway").fillna(0)
    plt.figure(
        figsize=(max(10, len(pivot_df.columns) * 1.5), max(8, len(pivot_df) * 0.4))
    )
    sns.heatmap(
        pivot_df, cmap="YlOrRd", linewidths=0.5,
        cbar_kws={"label": "-Log10(Adjusted P-value)"},
    )
    plt.title(title, fontsize=14, fontweight="bold")
    plt.xlabel("Comparison & Direction")
    plt.ylabel("Pathway")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Enrichment heatmap saved to: {output_file}")
