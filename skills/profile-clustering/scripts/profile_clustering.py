#!/usr/bin/env python3
"""Cluster protein profiles across ordered conditions: fuzzy c-means, k-means or hierarchical.

Fuzzy c-means (Bezdek 1981, Pattern Recognition with Fuzzy Objective Function Algorithms) minimises
    J = sum_i sum_k u_ik^m |x_i - c_k|^2
by alternating
    u_ik = 1 / sum_j (|x_i - c_k| / |x_i - c_j|)^(2 / (m - 1)),   c_k = sum_i u_ik^m x_i / sum_i u_ik^m
from centres started at randomly chosen profiles, as e1071::cmeans (which Mfuzz calls) does.
Profiles are standardised per protein to mean 0 and SD 1 first, as Mfuzz::standardise
(Futschik & Carlisle 2005, J Bioinform Comput Biol 3:965).

The fuzzifier m, when not given, is the estimate of Schwammle & Jensen 2010 (Bioinformatics
26:2841, eq. 5; Mfuzz::mestimate) for N profiles of D conditions:
    m = 1 + (1418 / N + 22.05) D^-2 + (12.33 / N + 0.243) D^(-0.0406 ln N - 0.1134)
The same paper proposes the minimum distance between cluster centroids as a guide to the number
of clusters; it is written here, next to the silhouette, for each k tried.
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
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial.distance import cdist, pdist

RAMP = LinearSegmentedColormap.from_list("membership", ["#cce3fd", "#519ced", "#0e3d7e"])


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def estimate_fuzzifier(n, d):
    return 1 + (1418 / n + 22.05) * d ** -2 + (12.33 / n + 0.243) * d ** (-0.0406 * np.log(n) - 0.1134)


def memberships(X, centres, m):
    squared = np.maximum(cdist(X, centres, "sqeuclidean"), 1e-12)
    u = squared ** (-1 / (m - 1))
    return u / u.sum(axis=1, keepdims=True), squared


def fuzzy_cmeans(X, k, m, seed, starts=5, max_iter=500, tol=1e-8):
    """Centres and memberships of the best of several starts (lowest objective)."""
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        centres = X[rng.choice(len(X), k, replace=False)]
        for _ in range(max_iter):
            u, _ = memberships(X, centres, m)
            weights = u ** m
            new = weights.T @ X / weights.sum(axis=0)[:, None]
            moved = np.abs(new - centres).max()
            centres = new
            if moved < tol:
                break
        u, squared = memberships(X, centres, m)
        objective = (u ** m * squared).sum()
        if best is None or objective < best[0]:
            best = (objective, centres, u)
    return best[1], best[2]


def cluster(X, k, args, m):
    """Centres (k x conditions) and memberships (profiles x k; 0/1 for the hard methods)."""
    if args.method == "fuzzy":
        return fuzzy_cmeans(X, k, m, args.seed)
    if args.method == "kmeans":
        from sklearn.cluster import KMeans
        labels = KMeans(n_clusters=k, n_init=10, random_state=args.seed).fit_predict(X)
    else:
        from scipy.cluster.hierarchy import fcluster, linkage
        labels = fcluster(linkage(X, method=args.linkage, metric=args.distance), k, criterion="maxclust") - 1
    u = np.zeros((len(X), k))
    u[np.arange(len(X)), labels] = 1.0
    present = u.sum(axis=0) > 0
    u = u[:, present]
    return u.T @ X / u.sum(axis=0)[:, None], u


def main():
    parser = argparse.ArgumentParser(description="Cluster protein profiles across ordered conditions")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--method", default="fuzzy", choices=["fuzzy", "kmeans", "hierarchical"])
    parser.add_argument("--n_clusters", type=int, default=0, help="0 = the k with the best silhouette between 2 and --k_max")
    parser.add_argument("--k_max", type=int, default=12)
    parser.add_argument("--scan_k", action="store_true", help="Write the k selection table and plot even when --n_clusters is given")
    parser.add_argument("--group_dict", default="", help='JSON, conditions in order: {"0h": ["a1","a2"], "2h": ["b1","b2"]}; replicates are averaged')
    parser.add_argument("--sample_order", nargs="+", default=[], help="Sample columns in order, when there is no --group_dict")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--standardize", default="zscore", choices=["zscore", "center", "none"])
    parser.add_argument("--missing", default="complete", choices=["complete", "row_mean"])
    parser.add_argument("--min_sd", type=float, default=0.0, help="Drop profiles whose SD over the conditions is not above this")
    parser.add_argument("--fuzzifier", type=float, default=0.0, help="m of fuzzy c-means; 0 = Schwammle & Jensen estimate")
    parser.add_argument("--min_membership", type=float, default=0.5, help="Membership from which a protein counts as a core member")
    parser.add_argument("--linkage", default="ward", choices=["ward", "average", "complete"])
    parser.add_argument("--distance", default="euclidean", choices=["euclidean", "correlation"], help="For hierarchical clustering")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    order = [s for item in args.sample_order for s in item.split(",") if s.strip()]
    if args.group_dict:
        try:
            groups = json.loads(args.group_dict)
        except ValueError as error:
            sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"0h\": [\"a1\", \"a2\"], \"2h\": [\"b1\", \"b2\"]}}")
        absent = [s for members in groups.values() for s in members if s not in table.columns]
        if absent:
            sys.exit(f"Error: --group_dict names columns the table does not have: {', '.join(absent)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
        profiles = pd.DataFrame({g: table[members].apply(pd.to_numeric, errors="coerce").mean(axis=1) for g, members in groups.items()})
        print(f"Conditions (mean of replicates): {', '.join(f'{g} ({len(members)})' for g, members in groups.items())}")
    else:
        absent = [s for s in order if s not in table.columns]
        if absent:
            sys.exit(f"Error: --sample_order names columns the table does not have: {', '.join(absent)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
        columns = order or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
        profiles = table[columns].apply(pd.to_numeric, errors="coerce")
        print(f"Conditions, in this order: {', '.join(map(str, columns))}")
    profiles = profiles.replace([np.inf, -np.inf], np.nan)
    conditions = list(profiles.columns)
    if len(conditions) < 3:
        sys.exit(f"Error: a profile needs at least 3 ordered conditions; found {len(conditions)} ({', '.join(map(str, conditions)) or 'none'}).")
    if args.method == "hierarchical" and args.linkage == "ward" and args.distance != "euclidean":
        sys.exit("Error: ward linkage is defined for Euclidean distance only; use --linkage average with --distance correlation.")

    start = len(profiles)
    holes = profiles.isna().any(axis=1)
    if args.missing == "complete":
        profiles = profiles[~holes]
        print(f"Missing values: kept {len(profiles)} of {start} profiles with a value in every condition")
    else:
        profiles = profiles[profiles.notna().any(axis=1)]
        profiles = profiles.apply(lambda row: row.fillna(row.mean()), axis=1)
        print(f"Missing values: filled {int(holes.sum())} profiles with their own mean; {len(profiles)} of {start} kept")
    sd = profiles.std(axis=1, ddof=1)
    floor = max(args.min_sd, 1e-12 if args.standardize == "zscore" else -1.0)
    flat = sd <= floor
    if flat.any():
        print(f"Dropped {int(flat.sum())} profiles with SD of {floor:g} or less over the conditions")
        profiles, sd = profiles[~flat], sd[~flat]
    if args.standardize != "none":
        profiles = profiles.sub(profiles.mean(axis=1), axis=0)
    if args.standardize == "zscore":
        profiles = profiles.div(sd, axis=0)
    X = profiles.to_numpy(float)
    n, d = X.shape
    if n < 4:
        sys.exit(f"Error: {n} profile(s) left to cluster; nothing to do.")

    m = None
    if args.method == "fuzzy":
        m = args.fuzzifier or float(estimate_fuzzifier(n, d))
        if m <= 1:
            sys.exit(f"Error: --fuzzifier must be above 1 (it is {m:g}); 1 would be k-means.")
        print(f"Fuzzifier m = {m:.4f}" + ("" if args.fuzzifier else f" (Schwammle & Jensen estimate for {n} profiles of {d} conditions)"))

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    k = args.n_clusters
    if k and not 2 <= k < n:
        sys.exit(f"Error: --n_clusters {k} must be between 2 and the number of profiles minus one ({n - 1}).")

    if not k or args.scan_k:
        from sklearn.metrics import silhouette_score
        rows = []
        for trial in range(2, min(args.k_max, n - 1) + 1):
            centres, u = cluster(X, trial, args, m)
            labels = u.argmax(axis=1)
            silhouette = (silhouette_score(X, labels, sample_size=min(n, 2000), random_state=args.seed)
                          if 1 < len(set(labels)) < n else np.nan)
            rows.append({"k": trial, "silhouette": silhouette, "min_centroid_distance": pdist(centres).min() if len(centres) > 1 else np.nan,
                         "clusters_with_members": len(set(labels))})
        scan = pd.DataFrame(rows)
        if not k:
            if scan["silhouette"].isna().all():
                sys.exit("Error: no number of clusters gave two or more non-empty clusters; set --n_clusters, or a lower --fuzzifier.")
            k = int(scan.loc[scan["silhouette"].idxmax(), "k"])
            print(f"Chose k = {k}: the highest silhouette ({scan['silhouette'].max():.3f}) between 2 and {int(scan['k'].max())}")
        scan["chosen"] = scan["k"] == k
        scan.to_csv(out / "k_selection.csv", index=False)
        fig, axes = plt.subplots(1, 2, figsize=(8, 3.2))
        for ax, column in zip(axes, ("silhouette", "min_centroid_distance")):
            ax.plot(scan["k"], scan[column], color="#257de0", marker="o", markersize=5, linewidth=2)
            ax.axvline(k, color="#8a8a8a", linewidth=0.8, linestyle="--")
            ax.set_xlabel("number of clusters k")
            ax.set_ylabel(column.replace("_", " "))
            ax.set_xticks(scan["k"])
            ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(out / "k_selection.png", dpi=200)
        plt.close(fig)

    centres, u = cluster(X, k, args, m)
    labels = u.argmax(axis=1)
    by_size = np.argsort(-np.bincount(labels, minlength=u.shape[1]), kind="stable")     # cluster 1 is the largest
    centres, u = centres[by_size], u[:, by_size]
    labels, strength = u.argmax(axis=1) + 1, u.max(axis=1)
    k = u.shape[1]

    kept = table.loc[profiles.index, ids].reset_index(drop=True) if ids else pd.DataFrame({"row": profiles.index + 1})
    result = kept.copy()
    result["cluster"] = labels
    result["membership"] = strength
    result["core"] = strength >= args.min_membership
    standardized = pd.concat([result, profiles.reset_index(drop=True)], axis=1)
    if args.method == "fuzzy":
        for c in range(k):
            result[f"membership_{c + 1}"] = u[:, c]
    result.to_csv(out / "clusters.csv", index=False)
    standardized.to_csv(out / "cluster_profiles.csv", index=False)
    summary = pd.DataFrame(centres, columns=conditions)
    summary.insert(0, "cluster", range(1, k + 1))
    summary.insert(1, "n_proteins", [int((labels == c).sum()) for c in range(1, k + 1)])
    summary.insert(2, "n_core", [int(((labels == c) & result["core"]).sum()) for c in range(1, k + 1)])
    summary.to_csv(out / "cluster_centroids.csv", index=False)

    wide = min(4, k)
    tall = int(np.ceil(k / wide))
    fig, axes = plt.subplots(tall, wide, figsize=(3.1 * wide + 0.8, 2.6 * tall + 0.5), squeeze=False, sharey=True)
    x = np.arange(d)
    for c, ax in zip(range(1, k + 1), axes.flat):
        members = np.where(labels == c)[0]
        members = members[np.argsort(strength[members])]            # strongest members drawn last, on top
        lines = LineCollection([np.column_stack([x, X[i]]) for i in members], linewidths=0.7, cmap=RAMP, alpha=0.85)
        lines.set_array(strength[members])
        lines.set_clim(0, 1)
        if args.method != "fuzzy":
            lines.set_alpha(0.35)
        ax.add_collection(lines)
        ax.plot(x, centres[c - 1], color="#222222", linewidth=2)
        ax.set_title(f"cluster {c} (n = {len(members)})", fontsize=9)
        ax.set_xticks(x, [str(s) for s in conditions], rotation=45 if max(len(str(s)) for s in conditions) > 3 else 0,
                      ha="right" if max(len(str(s)) for s in conditions) > 3 else "center", fontsize=7)
        ax.set_xlim(-0.2, d - 0.8)
        ax.spines[["top", "right"]].set_visible(False)
    low, high = X.min(), X.max()
    for ax in axes.flat[:k]:
        ax.set_ylim(low - 0.05 * (high - low), high + 0.05 * (high - low))
    for ax in axes.flat[k:]:
        ax.set_visible(False)
    for row in axes:
        row[0].set_ylabel({"zscore": "z-score", "center": "centred value", "none": "value"}[args.standardize])
    if args.title:
        fig.suptitle(args.title)
    fig.tight_layout()
    if args.method == "fuzzy":
        fig.colorbar(lines, ax=axes, label="membership", fraction=0.025, pad=0.02)
    fig.savefig(out / "cluster_profiles.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    print(f"{args.method} clustering of {n} profiles over {d} conditions into {k} clusters: sizes {', '.join(map(str, summary['n_proteins']))}"
          + (f"; {int(result['core'].sum())} core members (membership >= {args.min_membership:g})" if args.method == "fuzzy" else ""))
    print(f"Wrote to {out.name}: " + ", ".join(sorted(f.name for f in out.iterdir() if f.suffix in (".csv", ".png"))))


if __name__ == "__main__":
    main()
