#!/usr/bin/env python3
"""Scatter plot of two numeric columns of one table, or of one column from each of two tables.

Pearson r and the regression line are scipy.stats.linregress; Spearman rho is scipy.stats.spearmanr.
Density colouring counts the points in each cell of a grid over the plot (numpy.histogram2d).
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUES = LinearSegmentedColormap.from_list("blues", ["#9dc8f7", "#257de0", "#0e3d7e"])
INK, GREY, GRID = "#191919", "#666666", "#e7e7e7"


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def pieces(values):
    """['a,b', 'c'] -> ['a', 'b', 'c']: a list option may come as one comma-separated value."""
    return [p.strip() for v in values or [] for p in str(v).split(",") if p.strip()]


def need(table, column, where):
    if column not in table.columns:
        sys.exit(f"Error: {where} has no column '{column}'. Its columns: {', '.join(map(str, table.columns[:15]))}")


def numbers(series, name, transform):
    values = pd.to_numeric(series, errors="coerce")
    if values.notna().sum() == 0:
        sys.exit(f"Error: column '{name}' holds no numbers (first values: {', '.join(map(str, series.head(3)))}).")
    if transform != "none":
        values = values.where(values > 0)      # a log of zero or less does not exist: those points are left out
        values = np.log2(values) if transform == "log2" else np.log10(values)
    return values


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c2c2c2")
    ax.tick_params(colors=GREY, labelsize=9)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def cell_density(x, y, bins=60):
    """How many points share each point's cell of a bins x bins grid."""
    counts, xe, ye = np.histogram2d(x, y, bins=bins)
    i = np.clip(np.searchsorted(xe, x, side="right") - 1, 0, bins - 1)
    j = np.clip(np.searchsorted(ye, y, side="right") - 1, 0, bins - 1)
    return counts[i, j]


def correlation(x, y):
    """Pearson, regression line and Spearman of the points, as (statistic, value) rows."""
    rows = [("n_points", len(x))]
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return rows, None
    fit = stats.linregress(x, y)
    rho, rho_p = stats.spearmanr(x, y)
    rows += [("pearson_r", fit.rvalue), ("r_squared", fit.rvalue ** 2), ("pearson_p_value", fit.pvalue),
             ("spearman_rho", rho), ("spearman_p_value", rho_p), ("slope", fit.slope), ("intercept", fit.intercept)]
    return rows, fit


def matrix(table, columns, args, out):
    """Every pair of the columns: scatter below the diagonal, r above it, histogram on it."""
    for c in columns:
        need(table, c, Path(args.input).name)
    data = pd.DataFrame({c: numbers(table[c], c, args.x_transform) for c in columns})
    n = len(columns)
    fig, axes = plt.subplots(n, n, figsize=(2.4 * n + 0.6, 2.4 * n + 0.6), squeeze=False)
    rows = []
    for i, cy in enumerate(columns):
        for j, cx in enumerate(columns):
            ax = axes[i][j]
            style(ax)
            both = data[[cx, cy]].dropna()
            if i == j:
                ax.hist(data[cx].dropna(), bins=40, color=PALETTE[0])
                ax.grid(False)
            elif i > j:
                ax.scatter(both[cx], both[cy], s=4, color=PALETTE[0], alpha=0.5, linewidths=0)
            else:
                stat, _ = correlation(both[cx].to_numpy(), both[cy].to_numpy())
                stat = dict(stat)
                rows.append({"x": cx, "y": cy, "n_points": stat["n_points"], "pearson_r": stat.get("pearson_r"),
                             "spearman_rho": stat.get("spearman_rho")})
                ax.text(0.5, 0.5, "r = " + (f"{stat['pearson_r']:.3f}" if "pearson_r" in stat else "n/a"),
                        ha="center", va="center", transform=ax.transAxes, fontsize=12, color=INK)
                ax.set_axis_off()
            if i == n - 1:
                ax.set_xlabel(cx, fontsize=9, color=GREY)
            if j == 0:
                ax.set_ylabel(cy, fontsize=9, color=GREY)
    if args.title:
        fig.suptitle(args.title, color=INK)
    fig.tight_layout()
    fig.savefig(out / "scatter_plot.png", dpi=200)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    pd.concat([table[ids], data], axis=1).to_csv(out / "scatter_points.csv", index=False)
    pd.DataFrame(rows).to_csv(out / "scatter_summary.csv", index=False)
    print(f"Scatter matrix of {n} columns, {len(data)} rows")
    for r in rows:
        print(f"  {r['x']} vs {r['y']}: n = {r['n_points']}, r = {r['pearson_r']}")
    print("Wrote scatter_plot.png, scatter_points.csv, scatter_summary.csv")


def main():
    parser = argparse.ArgumentParser(description="Scatter plot of two quantities")
    parser.add_argument("--input", required=True, help="Table with the x column (and the y column, when there is one table)")
    parser.add_argument("--input_second", help="Second table, holding the y column; joined to the first on --on")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--x", help="Column on the x axis")
    parser.add_argument("--y", help="Column on the y axis")
    parser.add_argument("--columns", nargs="+", help="Three or more columns: draw every pair as a scatter matrix")
    parser.add_argument("--on", help="Identifier column both tables share (default: the first of id_columns in both)")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--x_transform", default="none", choices=["none", "log2", "log10"])
    parser.add_argument("--y_transform", default="none", choices=["none", "log2", "log10"])
    parser.add_argument("--ma", action="store_true", help="Plot the mean of x and y against y minus x")
    parser.add_argument("--line", default="none", choices=["none", "identity", "regression", "both"])
    parser.add_argument("--annotate", default="r", choices=["r", "r2", "spearman", "none"])
    parser.add_argument("--x_thresholds", nargs="+", help="Vertical lines at these x values")
    parser.add_argument("--y_thresholds", nargs="+", help="Horizontal lines at these y values")
    parser.add_argument("--quadrants", action="store_true", help="Count the points in the four quadrants")
    parser.add_argument("--color_by", help="Column to colour the points by (categories, or numbers)")
    parser.add_argument("--size_by", help="Numeric column to size the points by")
    parser.add_argument("--density", action="store_true", help="Colour the points by how crowded their place is")
    parser.add_argument("--label_ids", nargs="+", help="Identifiers to label")
    parser.add_argument("--x_label")
    parser.add_argument("--y_label")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    columns = pieces(args.columns)
    if columns:
        if len(columns) < 3:
            sys.exit("Error: --columns draws a scatter matrix and needs three or more columns; for two, use --x and --y.")
        return matrix(table, columns, args, out)
    if not args.x or not args.y:
        sys.exit("Error: give --x and --y (the two columns to plot), or --columns for a scatter matrix.")
    if args.density and args.color_by:
        sys.exit("Error: --density and --color_by both set the point colour; give one of them.")

    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    x_name, y_name = args.x, args.y
    need(table, x_name, Path(args.input).name)
    if args.input_second:
        second = read_table(args.input_second)
        print(f"{Path(args.input_second).name}: {len(second)} rows, {len(second.columns)} columns")
        need(second, y_name, Path(args.input_second).name)
        on = args.on or next((c for c in ids if c in second.columns), None)
        if not on:
            sys.exit(f"Error: the two tables share none of the identifier columns ({args.id_columns}); name the shared column with --on.")
        for name, t in ((args.input, table), (args.input_second, second)):
            need(t, on, Path(name).name)
            if t[on].duplicated().any():
                sys.exit(f"Error: '{on}' has repeated values in {Path(name).name}, so its rows cannot be matched one to one.")
        extra = [c for c in (args.color_by, args.size_by) if c and c not in table.columns and c in second.columns]
        y_new = y_name if y_name not in table.columns else f"{y_name}_second"
        second = second[[on, y_name, *extra]].rename(columns={y_name: y_new})
        before = len(table)
        table = table.merge(second, on=on, how="inner")
        print(f"Joined on '{on}': {len(table)} rows in both tables (of {before} and {len(second)})")
        y_name = y_new
        if on not in ids:
            ids.insert(0, on)
    else:
        need(table, y_name, Path(args.input).name)
    for c in (args.color_by, args.size_by):
        if c:
            need(table, c, "the table")

    x = numbers(table[x_name], x_name, args.x_transform)
    y = numbers(table[y_name], y_name, args.y_transform)
    x_label = args.x_label or (x_name if args.x_transform == "none" else f"{args.x_transform}({x_name})")
    y_label = args.y_label or (y_name if args.y_transform == "none" else f"{args.y_transform}({y_name})")
    if args.ma:
        x, y = (x + y) / 2, y - x
        x_label, y_label = args.x_label or f"mean of {x_label} and {y_label}", args.y_label or f"{y_label} - {x_label}"
    keep = x.notna() & y.notna()
    points = table.loc[keep, ids].copy()
    points["x"], points["y"] = x[keep], y[keep]
    print(f"{len(points)} points plotted; {int((~keep).sum())} rows left out (missing, not a number, or not above zero under a log)")
    if points.empty:
        sys.exit(f"Error: no row has a number in both '{x_name}' and '{y_name}'.")
    px, py = points["x"].to_numpy(float), points["y"].to_numpy(float)

    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    style(ax)
    sizes = 14
    if args.size_by:
        s = pd.to_numeric(table.loc[keep, args.size_by], errors="coerce")
        if s.notna().sum() == 0:
            sys.exit(f"Error: --size_by column '{args.size_by}' holds no numbers.")
        points[args.size_by] = s
        low, high = s.min(), s.max()
        scaled = (s - low) / (high - low) if high > low else s * 0 + 0.5
        sizes = (10 + 190 * scaled.fillna(0)).to_numpy()
        for v in ([low, (low + high) / 2, high] if high > low else [low]):
            ax.scatter([], [], s=10 + 190 * ((v - low) / (high - low) if high > low else 0.5), color="#c2c2c2", label=f"{v:.3g}")
        size_legend = ax.legend(title=args.size_by, fontsize=8, title_fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(1.01, 0))
        ax.add_artist(size_legend)

    if args.density:
        points["density"] = cell_density(px, py)
        order = np.argsort(points["density"].to_numpy())      # crowded points drawn last, on top
        drawn = ax.scatter(px[order], py[order], c=points["density"].to_numpy()[order], cmap=BLUES,
                           s=np.asarray(sizes)[order] if args.size_by else sizes, linewidths=0)
        fig.colorbar(drawn, ax=ax, label="points in the same grid cell")
    elif args.color_by:
        colour = table.loc[keep, args.color_by]
        points[args.color_by] = colour
        if pd.api.types.is_numeric_dtype(colour) and colour.nunique() > len(PALETTE):
            drawn = ax.scatter(px, py, c=colour, cmap=BLUES, s=sizes, linewidths=0, plotnonfinite=True)
            fig.colorbar(drawn, ax=ax, label=args.color_by)
        else:
            label = colour.astype(object).where(colour.notna(), "not given").astype(str)
            names = list(label.value_counts().index)
            if len(names) > len(PALETTE):      # more categories than colours that can be told apart: the small ones share grey
                label = label.where(label.isin(names[:len(PALETTE) - 1]), "other")
                names = names[:len(PALETTE) - 1] + ["other"]
            handles = []
            for n, name in enumerate(names):
                where = (label == name).to_numpy()
                colour_n = "#9c9c9c" if name in ("other", "not given") else PALETTE[n]
                ax.scatter(px[where], py[where], s=np.asarray(sizes)[where] if args.size_by else sizes,
                           color=colour_n, alpha=0.75, linewidths=0)
                handles.append(plt.Line2D([], [], marker="o", linestyle="", color=colour_n, label=f"{name} ({int(where.sum())})"))
            ax.legend(handles=handles, title=args.color_by, fontsize=8, title_fontsize=8, frameon=False,
                      loc="upper left", bbox_to_anchor=(1.01, 1))
    else:
        ax.scatter(px, py, s=sizes, color=PALETTE[0], alpha=0.6, linewidths=0)

    summary, fit = correlation(px, py)
    low, high = min(px.min(), py.min()), max(px.max(), py.max())
    if args.line in ("identity", "both"):
        ax.plot([low, high], [low, high], color=GREY, linewidth=1, linestyle="--")
    if args.line in ("regression", "both"):
        if fit is None:
            print("No regression line: it needs three or more points that differ in x and in y.")
        else:
            ends = np.array([px.min(), px.max()])
            ax.plot(ends, fit.intercept + fit.slope * ends, color=PALETTE[1], linewidth=2)
    found = dict(summary)
    if args.annotate != "none" and "pearson_r" in found:
        text = {"r": f"r = {found['pearson_r']:.3f}", "r2": f"R² = {found['r_squared']:.3f}",
                "spearman": f"rho = {found['spearman_rho']:.3f}"}[args.annotate]
        ax.set_title(f"{text}, n = {len(px)}", fontsize=9, color=GREY, loc="right")

    try:
        x_lines = [float(v) for v in pieces(args.x_thresholds)]
        y_lines = [float(v) for v in pieces(args.y_thresholds)]
    except ValueError as e:
        sys.exit(f"Error: thresholds must be numbers ({e}).")
    for v in x_lines:
        ax.axvline(v, color=GREY, linewidth=0.8, linestyle=":")
    for v in y_lines:
        ax.axhline(v, color=GREY, linewidth=0.8, linestyle=":")
    if args.quadrants:
        x0, y0 = (x_lines or [0.0])[0], (y_lines or [0.0])[0]
        if not x_lines:
            ax.axvline(x0, color=GREY, linewidth=0.8, linestyle=":")
        if not y_lines:
            ax.axhline(y0, color=GREY, linewidth=0.8, linestyle=":")
        side_x = np.where(px > x0, "x_above", "x_at_or_below")
        side_y = np.where(py > y0, "y_above", "y_at_or_below")
        points["quadrant"] = [f"{a}, {b}" for a, b in zip(side_x, side_y)]
        corners = {("x_above", "y_above"): (0.98, 0.98, "right", "top"), ("x_at_or_below", "y_above"): (0.02, 0.98, "left", "top"),
                   ("x_at_or_below", "y_at_or_below"): (0.02, 0.02, "left", "bottom"), ("x_above", "y_at_or_below"): (0.98, 0.02, "right", "bottom")}
        rows = []
        for (a, b), (cx, cy, ha, va) in corners.items():
            count = int(((side_x == a) & (side_y == b)).sum())
            rows.append({"quadrant": f"{a}, {b}", "x_threshold": x0, "y_threshold": y0, "count": count,
                         "percent": round(100 * count / len(px), 2)})
            ax.text(cx, cy, f"n = {count}", transform=ax.transAxes, ha=ha, va=va, fontsize=9, color=INK)
        pd.DataFrame(rows).to_csv(out / "quadrant_counts.csv", index=False)
        print("Quadrants split at x = %g, y = %g: %s" % (x0, y0, "; ".join(f"{r['quadrant']}: {r['count']}" for r in rows)))

    wanted = pieces(args.label_ids)
    if wanted:
        if not ids:
            sys.exit(f"Error: --label_ids needs an identifier column, and the table has none of: {args.id_columns}.")
        hit = np.zeros(len(points), bool)
        text = points[ids[0]].astype(str).to_numpy()
        for c in ids:
            match = points[c].astype(str).isin(wanted).to_numpy()
            text = np.where(match & ~hit, points[c].astype(str).to_numpy(), text)
            hit |= match
        ax.scatter(px[hit], py[hit], s=30, facecolors="none", edgecolors=INK, linewidths=1)
        for xi, yi, t in zip(px[hit], py[hit], text[hit]):
            ax.annotate(t, (xi, yi), xytext=(4, 4), textcoords="offset points", fontsize=8, color=INK)
        points["labelled"] = hit
        missing = [w for w in wanted if not any(points[c].astype(str).eq(w).any() for c in ids)]
        print(f"Labelled {int(hit.sum())} points" + (f"; not found among the plotted points: {', '.join(missing)}" if missing else ""))

    ax.set_xlabel(x_label, color=GREY)
    ax.set_ylabel(y_label, color=GREY)
    if args.title:
        fig.suptitle(args.title, color=INK)
    fig.tight_layout()
    fig.savefig(out / "scatter_plot.png", dpi=200, bbox_inches="tight")
    points.to_csv(out / "scatter_points.csv", index=False)
    pd.DataFrame(summary, columns=["statistic", "value"]).to_csv(out / "scatter_summary.csv", index=False)
    if "pearson_r" in found:
        print(f"Pearson r = {found['pearson_r']:.4f}, Spearman rho = {found['spearman_rho']:.4f}, "
              f"line y = {found['intercept']:.4g} + {found['slope']:.4g} x")
    print("Wrote scatter_plot.png, scatter_points.csv, scatter_summary.csv" + (", quadrant_counts.csv" if args.quadrants else ""))


if __name__ == "__main__":
    main()
