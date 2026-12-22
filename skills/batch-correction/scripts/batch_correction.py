#!/usr/bin/env python3
"""Remove batch effects from a log-intensity matrix, and draw a PCA of the samples before and after.

  mean-center, median-center   each protein is centred within each batch.
  limma                        a linear model per protein with a group term and a batch term; the
                               batch term is subtracted (what limma's removeBatchEffect does;
                               Ritchie et al. 2015, Nucleic Acids Res 43:e47).
  combat                       parametric empirical Bayes adjustment of the batch location and
                               scale (Johnson, Li & Rabinovic 2007, Biostatistics 8:118), written
                               in numpy after the steps of sva::ComBat.
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    return pd.read_csv(path, sep="," if path.suffix.lower() == ".csv" else "\t")


def names(items, columns):
    """Column names from the command line: separated by commas, or by spaces when the whole is not itself a column."""
    out = []
    for item in [p.strip() for given in items or [] for p in given.split(",") if p.strip()]:
        out += [item] if item in columns else item.split()
    return out


def mapping(text, option):
    """{sample: label} from JSON written either way round: {"s1": "b1"} or {"b1": ["s1", "s2"]}."""
    if not text:
        return {}
    try:
        data = json.loads(Path(text).read_text(encoding="utf-8") if not text.lstrip().startswith("{") else text)
        if not isinstance(data, dict):
            raise ValueError("not a JSON object")
    except (OSError, ValueError) as problem:
        sys.exit(f"Error: {option} must be JSON like {{\"s1\": \"batch1\", \"s2\": \"batch2\"}} or {{\"batch1\": [\"s1\", \"s2\"]}}: {problem}")
    if all(isinstance(v, list) for v in data.values()):
        return {str(s): str(label) for label, members in data.items() for s in members}
    if any(isinstance(v, (list, dict)) for v in data.values()):
        sys.exit(f"Error: {option} mixes the two forms; write it all as sample: label or all as label: [samples].")
    return {str(s): str(label) for s, label in data.items()}


def indicators(labels):
    levels = list(dict.fromkeys(labels))
    return np.array([[float(label == level) for level in levels] for label in labels]), levels


def by_pattern(seen):
    """The rows of a matrix, gathered by which samples they have a value in."""
    patterns, which = np.unique(seen, axis=0, return_inverse=True)
    which = which.ravel()
    return [(pattern, np.flatnonzero(which == p)) for p, pattern in enumerate(patterns)]


def centre(x, batches, middle):
    """Each protein minus its batch's mean (or median), plus the mean of its batch means."""
    out, levels = x.copy(), list(dict.fromkeys(batches))
    centres = np.column_stack([middle(x[:, [b == level for b in batches]], axis=1) for level in levels])
    overall = np.nanmean(centres, axis=1)
    for k, level in enumerate(levels):
        columns = [b == level for b in batches]
        out[:, columns] = x[:, columns] - centres[:, [k]] + overall[:, None]
    return out, np.zeros(len(x), bool)


def remove_batch_term(x, batches, groups):
    """Per protein: value ~ intercept + group + batch, with the batch effects summing to zero;
    the fitted batch part is taken away. A protein is fitted on the samples it has values in."""
    out, skipped = x.copy(), np.zeros(len(x), bool)
    for pattern, rows in by_pattern(np.isfinite(x)):
        here = np.flatnonzero(pattern)
        b, b_levels = indicators([batches[i] for i in here]) if len(here) else (np.zeros((0, 0)), [])
        if len(b_levels) < 2:
            skipped[rows] = True        # seen in one batch only: there is no batch difference to estimate
            continue
        contrasts = b[:, :-1] - b[:, [-1]]
        design = [np.ones((len(here), 1))]
        if groups:
            g, _ = indicators([groups[i] for i in here])
            design.append(g[:, 1:])
        design = np.hstack(design + [contrasts])
        if np.linalg.matrix_rank(design) < design.shape[1]:
            skipped[rows] = True        # batch and group cannot be told apart for these proteins
            continue
        coefficients = np.linalg.lstsq(design, x[np.ix_(rows, here)].T, rcond=None)[0]
        out[np.ix_(rows, here)] = x[np.ix_(rows, here)] - (contrasts @ coefficients[-contrasts.shape[1]:]).T
    return out, skipped


def combat(x, batches, groups, mean_only, log):
    """sva::ComBat with a parametric prior. Proteins without enough values in every batch are left as they are."""
    b, b_levels = indicators(batches)
    design = np.hstack([b, indicators(groups)[0][:, 1:]]) if groups else b
    seen = np.isfinite(x)
    in_batch = [np.flatnonzero(b[:, k] == 1) for k in range(len(b_levels))]
    fit = np.ones(len(x), bool)
    with np.errstate(invalid="ignore"):
        for columns in in_batch:
            fit &= seen[:, columns].sum(axis=1) >= (1 if mean_only else 2)
            if not mean_only:
                fit &= np.nan_to_num(np.nanvar(np.where(seen[:, columns], x[:, columns], np.nan), axis=1)) > 0
    # Standardise: take out the protein's mean and its group effects, divide by the pooled sd.
    stand_mean = np.full(x.shape, np.nan)
    pooled = np.full(len(x), np.nan)
    weights = b.sum(axis=0) / len(batches)
    for pattern, rows in by_pattern(seen):
        rows = rows[fit[rows]]
        here = np.flatnonzero(pattern)
        if not len(rows):
            continue
        if np.linalg.matrix_rank(design[here]) < design.shape[1]:
            fit[rows] = False
            continue
        y = x[np.ix_(rows, here)]
        coefficients = np.linalg.lstsq(design[here], y.T, rcond=None)[0]
        pooled[rows] = ((y - (design[here] @ coefficients).T) ** 2).mean(axis=1)
        grand = weights @ coefficients[:len(b_levels)]
        stand_mean[rows] = (grand + design[:, len(b_levels):] @ coefficients[len(b_levels):]).T
    fit &= np.nan_to_num(pooled) > 0
    if fit.sum() < 3:
        sys.exit(f"Error: ComBat needs proteins with {'a value' if mean_only else 'two or more values'} in every batch to learn its priors; "
                 f"only {int(fit.sum())} of {len(x)} rows qualify. Use --method limma or mean-center, or filter the matrix first.")
    s = (x[fit] - stand_mean[fit]) / np.sqrt(pooled[fit])[:, None]
    adjusted = s.copy()
    for k, columns in enumerate(in_batch):
        data = s[:, columns]
        n = np.isfinite(data).sum(axis=1)
        gamma_hat = np.nanmean(data, axis=1)
        gamma_bar, tau2 = gamma_hat.mean(), gamma_hat.var(ddof=1)
        if mean_only:
            gamma, delta = (tau2 * gamma_hat + gamma_bar) / (tau2 + 1), np.ones(len(data))     # as sva: n and the variance taken as 1
            log.append(f"batch {b_levels[k]}: {len(columns)} samples, prior mean {gamma_bar:.4g}, prior variance {tau2:.4g}")
        else:
            delta_hat = np.nanvar(data, axis=1, ddof=1)
            m, v = delta_hat.mean(), delta_hat.var(ddof=1)
            shape, rate = (2 * v + m * m) / v, (m * v + m ** 3) / v            # inverse gamma, by moments
            gamma, delta = gamma_hat.copy(), delta_hat.copy()
            for _ in range(1000):
                new_gamma = (tau2 * n * gamma_hat + delta * gamma_bar) / (tau2 * n + delta)
                new_delta = (0.5 * np.nansum((data - new_gamma[:, None]) ** 2, axis=1) + rate) / (n / 2 + shape - 1)
                change = max(np.max(np.abs(new_gamma - gamma) / np.maximum(np.abs(gamma), 1e-12)), np.max(np.abs(new_delta - delta) / delta))
                gamma, delta = new_gamma, new_delta
                if change < 1e-4:
                    break
            log.append(f"batch {b_levels[k]}: {len(columns)} samples, prior mean {gamma_bar:.4g}, prior variance {tau2:.4g}, "
                       f"inverse-gamma shape {shape:.4g} and rate {rate:.4g}")
        adjusted[:, columns] = (data - gamma[:, None]) / np.sqrt(delta)[:, None]
    out = x.copy()
    out[fit] = adjusted * np.sqrt(pooled[fit])[:, None] + stand_mean[fit]
    return out, ~fit


def pca(x):
    centred = x - x.mean(axis=1, keepdims=True)
    _, strength, axes = np.linalg.svd(centred, full_matrices=False)
    share = strength ** 2 / (strength ** 2).sum()
    return (axes[:2] * strength[:2, None]).T, share[:2]


def draw(before, after, samples, batches, groups, png, method):
    whole = np.isfinite(before).all(axis=1) & np.isfinite(after).all(axis=1)
    if whole.sum() < 3 or len(samples) < 3:
        return None
    rows = []
    batch_levels, group_levels = list(dict.fromkeys(batches)), list(dict.fromkeys(groups)) if groups else [""]
    colours = plt.get_cmap("tab10" if len(batch_levels) <= 10 else "tab20")
    markers = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    for ax, stage, matrix in ((axes[0], "before", before), (axes[1], "after", after)):
        points, share = pca(matrix[whole])
        for i, sample in enumerate(samples):
            group = groups[i] if groups else ""
            ax.scatter(points[i, 0], points[i, 1], color=colours(batch_levels.index(batches[i]) % colours.N),
                       marker=markers[group_levels.index(group) % len(markers)], s=42, edgecolor="black", linewidth=0.4)
            rows.append({"stage": stage, "sample": sample, "batch": batches[i], "group": group, "PC1": points[i, 0], "PC2": points[i, 1],
                         "PC1_explained": share[0], "PC2_explained": share[1], "proteins_used": int(whole.sum())})
        ax.set_xlabel(f"PC1 ({share[0]:.1%})")
        ax.set_ylabel(f"PC2 ({share[1]:.1%})")
        ax.set_title(stage if stage == "before" else f"after ({method})")
    handles = [plt.Line2D([], [], linestyle="", marker="o", color=colours(k % colours.N), label=f"batch {level}") for k, level in enumerate(batch_levels)]
    if groups:
        handles += [plt.Line2D([], [], linestyle="", marker=markers[k % len(markers)], color="grey", label=str(level)) for k, level in enumerate(group_levels)]
    axes[1].legend(handles=handles, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
    fig.tight_layout()
    fig.savefig(png, dpi=200)
    plt.close(fig)
    numbers = png.with_name(png.stem + "_stats.csv")
    pd.DataFrame(rows).to_csv(numbers, index=False)
    return numbers


def main():
    parser = argparse.ArgumentParser(description="Remove batch effects from a log-intensity matrix")
    parser.add_argument("--input", required=True, help="Log-transformed matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Batch-corrected matrix (CSV)")
    parser.add_argument("--method", default="combat", choices=["combat", "limma", "mean-center", "median-center"])
    parser.add_argument("--batch_map", default=None, help='JSON: {"s1": "b1", "s2": "b2"} or {"b1": ["s1"], "b2": ["s2"]}')
    parser.add_argument("--condition_map", default=None, help="JSON in the same form: the biological group of each sample, to be kept (combat, limma)")
    parser.add_argument("--input_annotation", default=None, help="Instead of the JSON: a table with one row per sample")
    parser.add_argument("--sample_column", default="Sample", help="Column of the annotation table that holds the sample column names")
    parser.add_argument("--batch_column", default="Batch", help="Column of the annotation table that holds the batch")
    parser.add_argument("--group_column", default=None, help="Column of the annotation table that holds the group to keep")
    parser.add_argument("--mean_only", action="store_true", help="combat: adjust the batch means only, not the variances (needed when a batch has one sample)")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in names(args.id_columns, table.columns) if c in table.columns]
    batch_of, group_of = mapping(args.batch_map, "--batch_map"), mapping(args.condition_map, "--condition_map")
    if args.input_annotation:
        notes = read_table(args.input_annotation)
        for column in filter(None, (args.sample_column, args.batch_column, args.group_column)):
            if column not in notes.columns:
                sys.exit(f"Error: {Path(args.input_annotation).name} has no column '{column}'. Its columns: {', '.join(map(str, notes.columns[:20]))}")
        listed = notes[args.sample_column].astype(str)
        batch_of = batch_of or dict(zip(listed, notes[args.batch_column].astype(str)))
        if args.group_column:
            group_of = group_of or dict(zip(listed, notes[args.group_column].astype(str)))
    if not batch_of:
        sys.exit("Error: say which batch each sample is in, with --batch_map (JSON) or --input_annotation (a table with Sample and Batch columns).")
    samples = [c for c in table.columns if str(c) in batch_of and c not in ids]
    absent = [s for s in batch_of if s not in map(str, table.columns)]
    if absent:
        sys.exit(f"Error: sample(s) {', '.join(absent[:10])} have a batch but are not columns of {Path(args.input).name}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    left = [c for c in table.columns if c not in ids and c not in samples and pd.api.types.is_numeric_dtype(table[c])]
    if left:
        print(f"Warning: numeric column(s) with no batch are left as they are: {', '.join(map(str, left))}")
    batches = [batch_of[str(s)] for s in samples]
    groups = None
    if group_of and args.method in ("combat", "limma"):
        no_group = [str(s) for s in samples if str(s) not in group_of]
        if no_group:
            sys.exit(f"Error: sample(s) {', '.join(no_group)} have a batch but no group in the condition map.")
        groups = [group_of[str(s)] for s in samples]
    elif group_of:
        print(f"Note: {args.method} does not use the groups; differences between groups that are unevenly spread over batches will shrink.")
    sizes = pd.Series(batches).value_counts(sort=False)
    if len(sizes) < 2:
        sys.exit(f"Error: all {len(samples)} samples are in one batch ({sizes.index[0]}), so there is nothing to correct.")
    if args.method == "combat" and not args.mean_only and sizes.min() < 2:
        sys.exit(f"Error: batch {sizes.idxmin()} has one sample; ComBat needs two or more per batch to adjust variances. Add --mean_only, or use --method limma.")
    if groups:
        full = np.hstack([indicators(batches)[0], indicators(groups)[0][:, 1:]])
        if np.linalg.matrix_rank(full) < full.shape[1]:
            sys.exit("Error: batch and group are confounded (a group lies wholly in batches that hold no other group), "
                     "so the batch effect cannot be separated from the group difference.")

    x = table[samples].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    x[~np.isfinite(x)] = np.nan
    print(f"{Path(args.input).name}: {len(table)} rows, {len(samples)} samples in {len(sizes)} batches "
          f"({', '.join(f'{b}: {n}' for b, n in sizes.items())}), {int(np.isnan(x).sum())} missing values")
    if np.nanmax(x) > 100:
        print("Warning: the values look unlogged (largest above 100). Batch correction is meant for log-transformed intensities.")

    log = [f"method: {args.method}" + (" (mean only)" if args.method == "combat" and args.mean_only else ""),
           f"batches: {', '.join(f'{b} ({n} samples)' for b, n in sizes.items())}",
           f"groups kept: {', '.join(dict.fromkeys(groups)) if groups else 'none given'}"]
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)       # a protein absent from a batch gives NaN there
        if args.method == "combat":
            out, skipped = combat(x, batches, groups, args.mean_only, log)
        elif args.method == "limma":
            out, skipped = remove_batch_term(x, batches, groups)
        else:
            out, skipped = centre(x, batches, np.nanmean if args.method == "mean-center" else np.nanmedian)
    out = np.where(np.isfinite(x), out, np.nan)
    skipped &= np.isfinite(x).any(axis=1)
    log.append(f"rows adjusted: {int(len(x) - skipped.sum())}; rows left as they were (too few values in some batch): {int(skipped.sum())}")

    result = table.copy()
    result[samples] = out
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    png = output.with_name(output.stem + "_pca.png")
    numbers = draw(x, out, [str(s) for s in samples], batches, groups, png, args.method)
    log_path = output.with_name("batch_correction_log.txt")
    log_path.write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))
    if numbers is None:
        print("No PCA drawn: it needs three or more samples and three or more proteins with a value in every sample.")
    print(f"wrote {output.name}, {log_path.name}" + (f", {png.name}, {numbers.name}" if numbers else ""))


if __name__ == "__main__":
    main()
