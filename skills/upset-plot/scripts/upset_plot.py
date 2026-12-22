#!/usr/bin/env python3
"""UpSet plot (Lex et al. 2014, IEEE TVCG 20:1983) of the overlap of two or more sets, drawn with matplotlib;
or an area-proportional Venn diagram of two or three sets (matplotlib_venn).

The sets come from several list files, or from the columns of one matrix. Each bar of the UpSet plot is an
exclusive intersection: the identifiers that are in exactly the sets marked with a filled dot and in no other.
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

BLUE, INK, GREY, FAINT = "#257de0", "#191919", "#666666", "#dcdcdc"
PALETTE = ["#257de0", "#f47230", "#00b894"]


def read_table(path):
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def pieces(values):
    return [p.strip() for v in values or [] for p in str(v).split(",") if p.strip()]


def read_list(path, column, id_columns):
    """The identifiers of one set: the lines of a plain list, or one column of a table."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such file: {path}")
    plain = path.suffix.lower() not in (".csv", ".xlsx", ".xls")
    if plain:
        lines = [line.strip() for line in path.read_text(encoding="utf-8", errors="replace").splitlines()]
        lines = [line for line in lines if line and not line.startswith("#")]
        plain = not any("\t" in line for line in lines[:5])
        if plain:      # a header line is taken off only when it is named as the column
            return set(lines[1:] if lines and lines[0] in ([column] if column else id_columns) else lines)
    table = read_table(path)
    name = column or next((c for c in id_columns if c in table.columns), table.columns[0])
    if name not in table.columns:
        sys.exit(f"Error: {path.name} has no column '{name}'. Its columns: {', '.join(map(str, table.columns[:15]))}")
    return set(table[name].dropna().astype(str).str.strip()) - {""}


def sets_from_matrix(path, args, id_columns):
    """Sets from one matrix: an identifier is in a sample when its value is valid, in a group when valid in enough replicates."""
    if not Path(path).is_file():
        sys.exit(f"Error: no such file: {path}")
    table = read_table(path)
    print(f"{Path(path).name}: {len(table)} rows, {len(table.columns)} columns")
    key = args.list_column or next((c for c in id_columns if c in table.columns), None)
    if key is None or key not in table.columns:
        sys.exit(f"Error: the matrix has no identifier column ({args.list_column or ', '.join(id_columns)}). "
                 f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    names = table[key].astype(str)
    groups = None
    if args.group_dict:
        try:
            groups = {str(g): pieces(s if isinstance(s, list) else [s]) for g, s in json.loads(args.group_dict).items()}
        except (ValueError, AttributeError) as e:
            sys.exit(f"Error: --group_dict is not JSON of group -> list of sample columns ({e}).")
    columns = pieces(args.columns) or ([c for g in groups.values() for c in g] if groups else
                                       [c for c in table.columns if c not in id_columns and c != key and pd.api.types.is_numeric_dtype(table[c])])
    absent = [c for c in columns if c not in table.columns]
    if absent:
        sys.exit(f"Error: the matrix has no column {', '.join(repr(c) for c in absent)}. Its columns: {', '.join(map(str, table.columns[:15]))}")
    values = table[columns].apply(pd.to_numeric, errors="coerce")
    valid = values.notna() if args.zero_is_valid else values.notna() & (values != 0)
    if groups:
        short = [g for g, samples in groups.items() if len(samples) < args.min_valid]
        if short:
            sys.exit(f"Error: --min_valid is {args.min_valid}, but group {', '.join(short)} has fewer replicates than that.")
        print(f"In a group when valid in {args.min_valid} or more of its replicates")
        return {g: set(names[valid[samples].sum(axis=1) >= args.min_valid]) for g, samples in groups.items()}
    return {c: set(names[valid[c]]) for c in columns}


def draw_upset(sets, shown, title, path):
    names = list(sets)
    n_sets, n_bars = len(names), len(shown)
    width = max(6.0, 2.6 + 0.38 * n_bars)
    height = 3.2 + 0.36 * n_sets
    fig = plt.figure(figsize=(width, height))
    name_width = 0.085 * max(map(len, names)) + 0.3      # inches for the set names, between the set sizes and the dots
    fig.set_figwidth(width + name_width)
    grid = fig.add_gridspec(2, 3, width_ratios=[1.6, name_width, max(2.0, 0.38 * n_bars)], height_ratios=[3.0, 0.36 * n_sets + 0.2],
                            wspace=0.02, hspace=0.05)
    bars, dots, sizes, labels = (fig.add_subplot(grid[0, 2]), fig.add_subplot(grid[1, 2]), fig.add_subplot(grid[1, 0]),
                                 fig.add_subplot(grid[1, 1]))
    x = np.arange(n_bars)

    bars.bar(x, shown["size"], color=BLUE, width=0.6)
    for xi, size in zip(x, shown["size"]):
        bars.text(xi, size, str(size), ha="center", va="bottom", fontsize=8, color=INK)
    bars.set_xlim(-0.6, n_bars - 0.4)
    bars.set_xticks([])
    bars.set_ylabel("intersection size", color=GREY)
    bars.spines[["top", "right", "bottom"]].set_visible(False)
    bars.spines["left"].set_color("#c2c2c2")
    bars.tick_params(colors=GREY, labelsize=8)
    if title:
        bars.set_title(title, color=INK)

    rows = np.arange(n_sets)[::-1]      # first set on top
    inside = shown[names].to_numpy(bool)
    for row in rows[::2]:
        dots.axhspan(row - 0.5, row + 0.5, color="#f5f5f5", zorder=0)
    for j in range(n_bars):
        dots.scatter(np.full(n_sets, j), rows, s=70, color=np.where(inside[j], INK, FAINT), zorder=2)
        on = rows[inside[j]]
        if len(on) > 1:
            dots.plot([j, j], [on.min(), on.max()], color=INK, linewidth=2, zorder=1)
    dots.set_xlim(-0.6, n_bars - 0.4)
    dots.set_ylim(-0.5, n_sets - 0.5)
    dots.set_axis_off()

    totals = [len(sets[name]) for name in names]
    sizes.barh(rows, totals, color=GREY, height=0.55)
    for row, total in zip(rows, totals):
        sizes.text(total, row, f"{total} ", ha="right", va="center", fontsize=8, color=INK)
    sizes.set_ylim(-0.5, n_sets - 0.5)
    sizes.set_yticks([])
    labels.set_ylim(-0.5, n_sets - 0.5)
    labels.set_axis_off()
    for row, name in zip(rows, names):
        labels.text(0.5, row, name, ha="center", va="center", fontsize=9, color=INK)
    sizes.set_xticks([])
    sizes.set_xlabel("set size", color=GREY, fontsize=9)
    sizes.spines[["top", "right", "bottom", "left"]].set_visible(False)
    sizes.set_xlim(max(totals) * 1.35, 0)
    fig.savefig(path, dpi=200, bbox_inches="tight")


def draw_venn(sets, title, path):
    from matplotlib_venn import venn2, venn3
    names = list(sets)
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    if any(len(s) == 0 for s in sets.values()):
        sys.exit(f"Error: set {', '.join(n for n, s in sets.items() if not s)} is empty, and a circle of no area cannot be drawn.")
    venn = (venn2 if len(names) == 2 else venn3)([sets[n] for n in names], set_labels=[f"{n} ({len(sets[n])})" for n in names],
                                                  set_colors=PALETTE[:len(names)], alpha=0.55, ax=ax)
    for text in [*venn.set_labels, *venn.subset_labels]:
        if text is not None:
            text.set_color(INK)
            text.set_fontsize(10)
    if title:
        ax.set_title(title, color=INK)
    fig.savefig(path, dpi=200, bbox_inches="tight")


def main():
    parser = argparse.ArgumentParser(description="UpSet plot or proportional Venn diagram of the overlap of sets")
    parser.add_argument("--inputs", nargs="+", required=True, help="Two or more identifier lists (one set each), or one matrix")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--kind", default="upset", choices=["upset", "venn"])
    parser.add_argument("--labels", nargs="+", help="Names of the sets, in the order of the list files")
    parser.add_argument("--list_column", help="Column holding the identifiers in list files that are tables, or in the matrix")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--columns", nargs="+", help="Sample columns of the matrix to use as sets (default: all numeric columns)")
    parser.add_argument("--group_dict", help='JSON of group -> sample columns: the sets are the groups, not the samples')
    parser.add_argument("--min_valid", type=int, default=1, help="Replicates of a group an identifier must be valid in")
    parser.add_argument("--zero_is_valid", action="store_true", help="Count a zero in the matrix as a value")
    parser.add_argument("--sort_by", default="size", choices=["size", "degree"])
    parser.add_argument("--min_size", type=int, default=1, help="Leave out intersections with fewer identifiers than this")
    parser.add_argument("--max_intersections", type=int, default=30, help="Draw at most this many bars")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    paths = pieces(args.inputs)
    id_columns = args.id_columns.replace(",", " ").split()
    if args.min_valid < 1:
        sys.exit("Error: --min_valid must be 1 or more.")
    if len(paths) == 1:
        sets = sets_from_matrix(paths[0], args, id_columns)
    else:
        labels = pieces(args.labels) or [Path(p).stem for p in paths]
        if len(labels) != len(paths):
            sys.exit(f"Error: {len(labels)} labels for {len(paths)} list files; give one label per file.")
        if len(set(labels)) < len(labels):
            sys.exit(f"Error: two sets have the same name ({', '.join(labels)}); name them with --labels.")
        sets = {label: read_list(path, args.list_column, id_columns) for label, path in zip(labels, paths)}
    if len(sets) < 2:
        sys.exit(f"Error: an overlap needs two or more sets; found {len(sets)} ({', '.join(sets) or 'none'}).")
    for name, members in sets.items():
        print(f"  {name}: {len(members)}")

    names = list(sets)
    everything = sorted(set().union(*sets.values()))
    if not everything:
        sys.exit("Error: every set is empty.")
    membership = pd.DataFrame({name: [int(i in sets[name]) for i in everything] for name in names}, index=everything)
    membership.index.name = "identifier"
    membership["n_sets"] = membership[names].sum(axis=1)
    membership["intersection"] = [" & ".join(n for n, inside in zip(names, row) if inside) for row in membership[names].to_numpy()]

    found = membership.groupby(names, sort=False).size().rename("size").reset_index()
    found["degree"] = found[names].sum(axis=1)
    found["intersection"] = [" & ".join(n for n, inside in zip(names, row) if inside) for row in found[names].to_numpy()]
    if args.sort_by == "size":      # largest first; ties: fewer sets first
        found = found.sort_values(["size", "degree", "intersection"], ascending=[False, True, True])
    else:                           # single sets, then pairs, ...; largest first within each
        found = found.sort_values(["degree", "size", "intersection"], ascending=[True, False, True])
    found = found.reset_index(drop=True)
    found = found[["intersection", *names, "degree", "size"]]

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    found.to_csv(out / "intersections.csv", index=False)
    membership.to_csv(out / "membership.csv")
    print(f"{len(everything)} identifiers in {len(names)} sets, {len(found)} non-empty intersections; "
          f"in all sets: {int((membership['n_sets'] == len(names)).sum())}")

    if args.kind == "venn":
        if len(names) > 3:
            sys.exit(f"Error: a Venn diagram is drawn for two or three sets, and there are {len(names)}; use --kind upset. "
                     "The intersection and membership tables were written.")
        draw_venn(sets, args.title, out / "venn_diagram.png")
        picture = "venn_diagram.png"
    else:
        shown = found[found["size"] >= args.min_size].head(args.max_intersections)
        if shown.empty:
            sys.exit(f"Error: no intersection has {args.min_size} or more identifiers.")
        if len(shown) < len(found):
            print(f"Drawing {len(shown)} of {len(found)} intersections (--min_size {args.min_size}, --max_intersections {args.max_intersections}); all are in intersections.csv")
        draw_upset(sets, shown, args.title, out / "upset_plot.png")
        picture = "upset_plot.png"
    print(f"Wrote {picture}, intersections.csv, membership.csv")


if __name__ == "__main__":
    main()
