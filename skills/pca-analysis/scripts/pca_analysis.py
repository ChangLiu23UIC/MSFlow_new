#!/usr/bin/env python3
"""PCA, classical MDS / principal coordinates analysis and t-SNE of samples (or of proteins).

PCA: singular value decomposition of the centred (and optionally scaled) matrix, through
scikit-learn's PCA with the exact solver. Eigenvalues are variances with n - 1 below the line, as
in R's prcomp.

Classical MDS (Torgerson 1952) and principal coordinates analysis (Gower 1966, Biometrika 53:325)
are one calculation: the squared distances are double-centred, B = -1/2 J D^2 J, and the
coordinates are the eigenvectors of B times the square root of their eigenvalues. This is R's
cmdscale. With Euclidean distance the coordinates equal the PCA scores of the same matrix.

Confidence ellipses are the normal-theory ellipses of ggplot2's stat_ellipse(type = "norm"):
the group's covariance, radius sqrt(2 F(level; 2, n - 1)).
Outliers are flagged by Hotelling's T2 over the two plotted components against
A (n^2 - 1) / (n (n - A)) F(level; A, n - A), the limit drawn by SIMCA.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform

COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def classical_mds(distances, k):
    """Coordinates and all eigenvalues (largest first) of the double-centred squared distances."""
    n = len(distances)
    centring = np.eye(n) - np.ones((n, n)) / n
    values, vectors = np.linalg.eigh(-0.5 * centring @ (distances ** 2) @ centring)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    k = min(k, int((values > 1e-10 * max(values[0], 1e-300)).sum()))
    coords = vectors[:, :k] * np.sqrt(values[:k])
    return coords * np.where(np.abs(coords).max(axis=0) == coords.max(axis=0), 1, -1), values   # largest entry positive


def ellipse(points, level):
    """Outline of the normal-theory confidence ellipse of a group's points (two columns)."""
    n = len(points)
    radius = np.sqrt(2 * stats.f.ppf(level, 2, n - 1))
    values, vectors = np.linalg.eigh(np.cov(points.T))
    angle = np.linspace(0, 2 * np.pi, 200)
    circle = np.column_stack([np.cos(angle), np.sin(angle)]) * np.sqrt(np.clip(values, 0, None)) * radius
    return points.mean(axis=0) + circle @ vectors.T


def main():
    parser = argparse.ArgumentParser(description="PCA, classical MDS / PCoA or t-SNE of samples or proteins")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--method", default="pca", choices=["pca", "mds", "pcoa", "tsne"])
    parser.add_argument("--of", default="samples", choices=["samples", "proteins"], help="What becomes a point")
    parser.add_argument("--group_dict", default="", help='JSON {"control": ["s1","s2"], "treated": ["s3","s4"]}; only these samples are used')
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--n_components", type=int, default=5)
    parser.add_argument("--scaling", default="unit", choices=["none", "center", "unit", "pareto"])
    parser.add_argument("--missing", default="complete", choices=["complete", "row_mean"])
    parser.add_argument("--distance", default="euclidean", choices=["euclidean", "correlation", "braycurtis"], help="For mds, pcoa and tsne")
    parser.add_argument("--pc_x", type=int, default=1)
    parser.add_argument("--pc_y", type=int, default=2)
    parser.add_argument("--plot_3d", action="store_true", help="Also draw the first three axes in 3D")
    parser.add_argument("--ellipses", action="store_true", help="Confidence ellipse per group of three or more samples")
    parser.add_argument("--ellipse_level", type=float, default=0.95)
    parser.add_argument("--label_points", action="store_true", help="Write each point's name beside it")
    parser.add_argument("--group_means", action="store_true", help="Mark each group's mean on the score plot")
    parser.add_argument("--biplot", action="store_true", help="PCA only: draw the top loadings as arrows on the score plot")
    parser.add_argument("--top_loadings", type=int, default=10, help="PCA only: how many loadings to list per component")
    parser.add_argument("--color_column", default="", help="With --of proteins: a column of the table to colour points by (e.g. cluster)")
    parser.add_argument("--perplexity", type=float, default=0, help="t-SNE; 0 = min(30, (points - 1) / 3)")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    if args.color_column and args.color_column not in table.columns:
        sys.exit(f"Error: no column '{args.color_column}' to colour by. The columns: {', '.join(map(str, table.columns[:12]))}")
    groups = {}
    if args.group_dict:
        try:
            groups = json.loads(args.group_dict)
        except ValueError as error:
            sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"control\": [\"s1\", \"s2\"], \"treated\": [\"s3\", \"s4\"]}}")
        wanted = [s for members in groups.values() for s in members]
        missing = [s for s in wanted if s not in table.columns]
        if missing:
            sys.exit(f"Error: --group_dict names columns the table does not have: {', '.join(missing)}. "
                     f"Its columns: {', '.join(map(str, table.columns[:20]))}")
        samples = list(dict.fromkeys(wanted))
    else:
        samples = [c for c in table.columns if c not in ids and c != args.color_column and pd.api.types.is_numeric_dtype(table[c])]
    if len(samples) < 3:
        sys.exit(f"Error: {len(samples)} numeric sample column(s) found ({', '.join(samples) or 'none'}); an ordination needs at least 3. "
                 "Name the identifier columns with --id_columns if they were read as samples, or the samples with --group_dict.")
    values = table[samples].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(samples)} samples")

    # Missing values, always per protein (row of the table).
    holes = values.isna().any(axis=1)
    if args.missing == "complete":
        keep = ~holes
        print(f"Missing values: kept the {int(keep.sum())} rows with a value in every sample, dropped {int(holes.sum())}")
    else:
        keep = values.notna().any(axis=1)
        values = values.apply(lambda row: row.fillna(row.mean()), axis=1)
        print(f"Missing values: filled {int(holes[keep].sum())} rows with their own row mean; dropped {int((~keep).sum())} empty rows")
    values, table = values[keep], table[keep].reset_index(drop=True)
    if len(values) < 2:
        sys.exit(f"Error: {len(values)} row(s) left after handling missing values; use --missing row_mean, or impute the table first.")

    row_names = table[ids[0]].astype(str).tolist() if ids else [str(i + 1) for i in range(len(table))]
    if args.of == "samples":
        X, points, features = values.to_numpy(float).T, samples, table[ids] if ids else pd.DataFrame({"row": row_names})
        membership = {s: g for g, members in groups.items() for s in members}
        colour_by = [membership.get(s, "") for s in samples]
    else:
        X, points, features = values.to_numpy(float), row_names, pd.DataFrame({"sample": samples})
        colour_by = table[args.color_column].astype(str).tolist() if args.color_column else [""] * len(points)

    bray = args.method != "pca" and args.distance == "braycurtis"
    if bray:
        if (X < 0).any():
            sys.exit("Error: Bray-Curtis needs non-negative abundances and the table has negative values (log ratios?). "
                     "Give intensities that are not log-transformed, or use --distance euclidean.")
        print("Bray-Curtis is computed on the values as given; --scaling is not applied")
    else:
        sd = X.std(axis=0, ddof=1)
        if args.scaling in ("unit", "pareto"):
            flat = sd < 1e-12
            if flat.any():
                print(f"Dropped {int(flat.sum())} {'proteins' if args.of == 'samples' else 'samples'} that do not vary (cannot be scaled)")
                X, sd, features = X[:, ~flat], sd[~flat], features[~flat].reset_index(drop=True)
            X = (X - X.mean(axis=0)) / (sd if args.scaling == "unit" else np.sqrt(sd))
        elif args.scaling == "center" or args.method == "pca":
            X = X - X.mean(axis=0)      # PCA always centres
    n, p = X.shape
    if p < 2:
        sys.exit(f"Error: only {p} column(s) of data left to ordinate {n} points.")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    name = args.method
    point_label = "sample" if args.of == "samples" else (ids[0] if ids else "row")
    written = []

    if name == "pca":
        from sklearn.decomposition import PCA
        k = max(2, min(args.n_components, n - 1, p))
        model = PCA(n_components=k, svd_solver="full").fit(X)
        coords, percent = model.transform(X), 100 * model.explained_variance_ratio_
        eigenvalues, axis = model.explained_variance_, "PC"
        all_values = PCA(svd_solver="full").fit(X).explained_variance_
        all_percent = 100 * all_values / all_values.sum()
        loadings = model.components_.T
    elif name in ("mds", "pcoa"):
        distances = squareform(pdist(X, metric=args.distance))
        if np.isnan(distances).any():
            sys.exit(f"Error: the {args.distance} distance is undefined for some points (a point with no variation, or all zeros).")
        coords, all_values = classical_mds(distances, max(2, args.n_components))
        positive = all_values[all_values > 0].sum()
        all_percent = 100 * all_values / positive
        k = coords.shape[1]
        if k < 2:
            sys.exit("Error: the distances fit on fewer than two axes; nothing to plot.")
        eigenvalues, percent, axis = all_values[:k], all_percent[:k], "PCo" if name == "pcoa" else "MDS"
        negative = all_values[all_values < -1e-8 * all_values[0]]
        if len(negative):
            print(f"{len(negative)} negative eigenvalues (the distance is not Euclidean); percentages are of the positive ones, no correction applied")
    else:
        from sklearn.manifold import TSNE
        if n < 4:
            sys.exit(f"Error: t-SNE needs at least 4 points; there are {n}.")
        perplexity = args.perplexity or min(30.0, (n - 1) / 3)
        if perplexity >= n:
            sys.exit(f"Error: --perplexity {perplexity:g} must be below the number of points ({n}).")
        k = 3 if args.plot_3d else 2
        if args.distance == "euclidean":
            model = TSNE(n_components=k, perplexity=perplexity, init="pca", random_state=args.seed)
            coords = model.fit_transform(X)
        else:
            model = TSNE(n_components=k, perplexity=perplexity, init="random", metric="precomputed", random_state=args.seed)
            coords = model.fit_transform(squareform(pdist(X, metric=args.distance)))
        percent, axis = None, "tSNE"
        print(f"t-SNE: perplexity {perplexity:g}, seed {args.seed}, KL divergence {model.kl_divergence_:.4f}")

    columns = [f"{axis}{i + 1}" for i in range(k)]
    ix, iy = args.pc_x - 1, args.pc_y - 1
    if not (0 <= ix < k and 0 <= iy < k and ix != iy):
        sys.exit(f"Error: --pc_x {args.pc_x} and --pc_y {args.pc_y} must be two different axes between 1 and {k}.")

    scores = pd.DataFrame(coords, columns=columns)
    scores.insert(0, point_label, points)
    if args.of == "samples" and groups:
        scores.insert(1, "group", colour_by)
    elif args.color_column:
        scores.insert(1, args.color_column, colour_by)
    if name == "pca" and n > 2:
        spread = coords[:, [ix, iy]].var(axis=0, ddof=1)
        scores["hotelling_T2"] = (coords[:, [ix, iy]] ** 2 / spread).sum(axis=1)
        limit = 2 * (n * n - 1) / (n * (n - 2)) * stats.f.ppf(args.ellipse_level, 2, n - 2)
        scores["outlier"] = scores["hotelling_T2"] > limit
        flagged = scores.loc[scores["outlier"], point_label].tolist()
        print(f"Hotelling T2 over {columns[ix]} and {columns[iy]}: limit {limit:.2f} at {args.ellipse_level:g}; outside: {', '.join(map(str, flagged)) or 'none'}")
    scores.to_csv(out / f"{name}_scores.csv", index=False)
    written.append(f"{name}_scores.csv")

    if percent is not None:
        variance = pd.DataFrame({"component": [f"{axis}{i + 1}" for i in range(len(all_values))], "eigenvalue": all_values,
                                 "explained_variance_percent": all_percent, "cumulative_percent": np.cumsum(all_percent)})
        variance.to_csv(out / f"{name}_explained_variance.csv", index=False)
        written.append(f"{name}_explained_variance.csv")
        print("Explained: " + ", ".join(f"{c} {v:.1f}%" for c, v in zip(columns[:5], percent)))
        shown = variance[variance["eigenvalue"] > 0].head(10)
        fig, ax = plt.subplots(figsize=(1.5 + 0.5 * len(shown), 3.6))
        ax.bar(range(1, len(shown) + 1), shown["explained_variance_percent"], color=COLOURS[0], width=0.6)
        ax.plot(range(1, len(shown) + 1), shown["cumulative_percent"], color="#555555", marker="o", markersize=4, linewidth=1.5, label="cumulative")
        ax.set_xticks(range(1, len(shown) + 1))
        ax.set_xlabel("component")
        ax.set_ylabel("variance explained (%)")
        ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / f"{name}_scree.png", dpi=200)
        plt.close(fig)
        written.append(f"{name}_scree.png")

    top = None
    if name == "pca":
        frame = pd.concat([features.reset_index(drop=True), pd.DataFrame(loadings, columns=columns)], axis=1)
        frame.to_csv(out / "pca_loadings.csv", index=False)
        label = features.columns[0]
        rows = []
        for c in columns:
            order = frame[c].abs().sort_values(ascending=False).index[:args.top_loadings]
            rows += [{"component": c, "rank": r + 1, **{f: frame.at[i, f] for f in features.columns}, "loading": frame.at[i, c]} for r, i in enumerate(order)]
        top = pd.DataFrame(rows)
        top.to_csv(out / "pca_top_loadings.csv", index=False)
        written += ["pca_loadings.csv", "pca_top_loadings.csv"]
        fig, axes = plt.subplots(1, 2, figsize=(9, 1.2 + 0.28 * args.top_loadings), squeeze=False)
        for ax, c in zip(axes[0], (columns[ix], columns[iy])):
            part = top[top["component"] == c].iloc[::-1]
            ax.barh(part[label].astype(str).str.slice(0, 28), part["loading"], color=COLOURS[0], height=0.6)
            ax.axvline(0, color="#555555", linewidth=0.8)
            ax.set_xlabel(f"loading on {c}")
            ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "pca_top_loadings.png", dpi=200)
        plt.close(fig)
        written.append("pca_top_loadings.png")

    def axis_label(i):
        return f"{columns[i]} ({percent[i]:.1f}%)" if percent is not None else columns[i]

    names = list(dict.fromkeys(colour_by))
    style = {g: (COLOURS[i % 8], MARKERS[(i // 8) % len(MARKERS)]) for i, g in enumerate(names)}   # past 8 groups the marker changes
    labelled = [g for g in names if g]
    by = np.array(colour_by)

    fig, ax = plt.subplots(figsize=(6.4, 5))
    for g in names:
        at = by == g
        ax.scatter(coords[at, ix], coords[at, iy], s=22 if n > 200 else 46, color=style[g][0] if g else "#8a8a8a",
                   marker=style[g][1], edgecolor="white", linewidth=0.6, label=g or None, zorder=3)
        if g and args.ellipses and at.sum() >= 3:
            line = ellipse(coords[at][:, [ix, iy]], args.ellipse_level)
            ax.plot(line[:, 0], line[:, 1], color=style[g][0], linewidth=1.2, zorder=2)
        if g and args.group_means:
            ax.scatter(*coords[at][:, [ix, iy]].mean(axis=0), s=150, marker="+", color=style[g][0], linewidth=2, zorder=4)
    if args.label_points:
        for text, x, y in zip(points, coords[:, ix], coords[:, iy]):
            ax.annotate(str(text), (x, y), xytext=(4, 4), textcoords="offset points", fontsize=7, color="#333333")
    if args.biplot and top is not None:
        chosen = pd.unique(top[top["component"].isin([columns[ix], columns[iy]])].groupby("component").head(max(1, args.top_loadings // 2))[label])
        at = features[label].isin(chosen).to_numpy()
        reach = 0.8 * np.abs(coords[:, [ix, iy]]).max() / np.abs(loadings[at][:, [ix, iy]]).max()
        for text, (x, y) in zip(features[label][at].astype(str), loadings[at][:, [ix, iy]] * reach):
            ax.annotate("", (x, y), (0, 0), arrowprops={"arrowstyle": "->", "color": "#555555", "linewidth": 0.8})
            ax.annotate(text[:20], (x, y), fontsize=6.5, color="#333333")
    ax.axhline(0, color="#e7e7e7", linewidth=0.8, zorder=1)
    ax.axvline(0, color="#e7e7e7", linewidth=0.8, zorder=1)
    ax.set_xlabel(axis_label(ix))
    ax.set_ylabel(axis_label(iy))
    ax.set_title(args.title or {"pca": "PCA", "mds": f"Classical MDS ({args.distance})", "pcoa": f"PCoA ({args.distance})",
                                "tsne": "t-SNE"}[name] + f" of {args.of}")
    ax.spines[["top", "right"]].set_visible(False)
    if labelled:
        ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    fig.savefig(out / f"{name}_scores.png", dpi=200)
    plt.close(fig)
    written.append(f"{name}_scores.png")

    if args.plot_3d:
        if k < 3:
            print("No 3D plot: fewer than three axes")
        else:
            fig = plt.figure(figsize=(6.4, 5.4))
            ax = fig.add_subplot(projection="3d")
            for g in names:
                at = by == g
                ax.scatter(coords[at, 0], coords[at, 1], coords[at, 2], s=36, color=style[g][0] if g else "#8a8a8a", marker=style[g][1], label=g or None)
            ax.set_xlabel(axis_label(0))
            ax.set_ylabel(axis_label(1))
            ax.set_zlabel(axis_label(2))
            if labelled:
                ax.legend(frameon=False, fontsize=8)
            fig.savefig(out / f"{name}_scores_3d.png", dpi=200)
            plt.close(fig)
            written.append(f"{name}_scores_3d.png")

    print(f"{name.upper()} of {n} {args.of} over {p} {'proteins' if args.of == 'samples' else 'samples'}; wrote to {out.name}: {', '.join(written)}")


if __name__ == "__main__":
    main()
