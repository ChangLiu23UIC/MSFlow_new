#!/usr/bin/env python3
"""Plots of an enrichment results table: bar chart of -log10 p, dot (bubble) plot, mirrored bars for
up and down, heatmap of -log10 p across comparisons. It draws what the table holds and computes no enrichment."""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUES = LinearSegmentedColormap.from_list("blues", ["#b6d5f8", "#257de0", "#0e3d7e"])
INK, GREY, GRID = "#191919", "#666666", "#e7e7e7"
UP, DOWN = "#f47230", "#257de0"

# Column names of the common enrichment tools (Enrichr / gseapy, clusterProfiler, DAVID, STRING, g:Profiler, Metascape), without case.
NAMES = {
    "term": ["Term", "Description", "Pathway", "term description", "term_name", "Term name", "Name", "GO term", "Gene Set", "ID"],
    "p": ["Adjusted P-value", "adj_p_value", "p.adjust", "padj", "FDR", "false discovery rate", "FDR q-val", "qvalue", "q_value",
          "q-value", "Benjamini", "adjusted_p_value", "P-value", "p_value", "pvalue", "PValue", "NOM p-val", "p"],
    "count": ["Count", "gene_count", "number_of_genes", "observed gene count", "intersection_size", "n_genes", "Overlap"],
    "ratio": ["GeneRatio", "gene_ratio", "Gene Ratio", "Rich factor", "RichFactor", "Fold Enrichment", "fold_enrichment",
              "Enrichment", "strength", "Odds Ratio", "NES", "Combined Score"],
    "direction": ["direction", "regulation", "Regulated"],
    "comparison": ["comparison", "Cluster", "contrast", "group", "condition"],
    "category": ["Gene_set", "Category", "ONTOLOGY", "source", "namespace"],
}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def fractions(series):
    """'5/120' -> (5, 5/120); plain numbers -> (number, NaN)."""
    text = series.astype(str).str.strip()
    parts = text.str.extract(r"^(\d+(?:\.\d+)?)\s*/\s*(\d+(?:\.\d+)?)$").astype(float)
    top = parts[0].where(parts[0].notna(), pd.to_numeric(series, errors="coerce"))
    return top, parts[0] / parts[1]


def shorten(text, limit):
    text = str(text)
    return text if len(text) <= limit else text[:limit - 1].rstrip() + "…"


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c2c2c2")
    ax.tick_params(colors=GREY, labelsize=9)
    ax.tick_params(axis="y", colors=INK)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def size_legend(ax, counts, scale):
    """Three grey dots that say what the dot sizes stand for."""
    low, high = counts.min(), counts.max()
    marks = sorted({int(round(v)) for v in (low, (low + high) / 2, high)})
    handles = [ax.scatter([], [], s=scale(v), color="#c2c2c2") for v in marks]
    ax.legend(handles, [str(v) for v in marks], title="count", fontsize=8, title_fontsize=8, frameon=False,
              loc="lower left", bbox_to_anchor=(1.01, 0), labelspacing=1.2)


def main():
    parser = argparse.ArgumentParser(description="Bar, dot, mirrored-bar or heatmap plot of an enrichment results table")
    parser.add_argument("--input", required=True, help="Enrichment results table: one row per enriched term")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--kind", default="dot", choices=["dot", "bar", "mirror", "heatmap"])
    parser.add_argument("--term_column")
    parser.add_argument("--p_column", help="p-value or FDR column to plot (default: an adjusted one when there is one)")
    parser.add_argument("--count_column", help="Number of genes in the term (sets the dot size)")
    parser.add_argument("--ratio_column", help="Gene ratio, fold enrichment or score (x axis of the dot plot)")
    parser.add_argument("--direction_column", help="Column saying up or down")
    parser.add_argument("--comparison_column", help="Column naming the comparison or cluster of each row")
    parser.add_argument("--category_column", help="Column naming the term's library (GO BP / CC / MF, KEGG): colours the bars")
    parser.add_argument("--comparison", help="Keep only the rows of this comparison")
    parser.add_argument("--up_value", default="up", help="How the direction column writes up (start of the word, any case)")
    parser.add_argument("--down_value", default="down", help="How the direction column writes down")
    parser.add_argument("--p_cutoff", type=float, default=0.05, help="Keep terms with p at or below this")
    parser.add_argument("--top_n", type=int, default=15, help="Terms shown, per comparison and direction")
    parser.add_argument("--max_label_length", type=int, default=55, help="Longer term names are cut")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    lower = {str(c).lower(): c for c in reversed(table.columns)}

    def column(key, needed=False):
        given = getattr(args, f"{key}_column")
        if given:
            if given not in table.columns:
                sys.exit(f"Error: the table has no column '{given}'. Its columns: {', '.join(map(str, table.columns[:15]))}")
            return given
        found = next((lower[n.lower()] for n in NAMES[key] if n.lower() in lower), None)
        if needed and not found:
            sys.exit(f"Error: no {key} column found (looked for: {', '.join(NAMES[key][:6])}, ...). Name it with --{key}_column. "
                     f"The table's columns: {', '.join(map(str, table.columns[:15]))}")
        return found

    term_c, p_c = column("term", True), column("p", True)
    count_c, ratio_c = column("count"), column("ratio")
    direction_c, comparison_c, category_c = column("direction"), column("comparison"), column("category")
    if args.top_n < 1:
        sys.exit("Error: --top_n must be 1 or more.")

    data = pd.DataFrame({"term": table[term_c].astype(str), "p": pd.to_numeric(table[p_c], errors="coerce")})
    if data["p"].notna().sum() == 0:
        sys.exit(f"Error: column '{p_c}' holds no numbers.")
    if ((data["p"] < 0) | (data["p"] > 1)).any():
        sys.exit(f"Error: column '{p_c}' has values outside 0 to 1, so it is not a p-value or FDR. Name the right one with --p_column.")
    ratio_name = ratio_c
    if count_c:
        data["count"], from_overlap = fractions(table[count_c])
        if not ratio_c and from_overlap.notna().any():      # '5/120' gives both the count and a ratio
            data["ratio"], ratio_name = from_overlap, f"{count_c} as a fraction"
    if ratio_c:
        ratio, as_fraction = fractions(table[ratio_c])
        data["ratio"] = as_fraction.where(as_fraction.notna(), ratio)
    if comparison_c:
        data["comparison"] = table[comparison_c].astype(str)
    if category_c:
        data["category"] = table[category_c].astype(str)
    if direction_c:
        raw = table[direction_c]
        if pd.api.types.is_numeric_dtype(raw):      # a signed score: above zero is up
            data["direction"] = np.where(raw > 0, "up", np.where(raw < 0, "down", ""))
        else:
            text = raw.astype(str).str.strip().str.lower()
            data["direction"] = np.where(text.str.startswith(args.up_value.lower()), "up",
                                         np.where(text.str.startswith(args.down_value.lower()), "down", ""))
    print(f"Columns used: term '{term_c}', p '{p_c}'" + "".join(
        f", {k} '{c}'" for k, c in (("count", count_c), ("ratio", ratio_name), ("direction", direction_c),
                                    ("comparison", comparison_c), ("category", category_c)) if c))

    data = data.dropna(subset=["p"])
    if args.comparison:
        if not comparison_c:
            sys.exit("Error: --comparison was given, but the table has no comparison column; name it with --comparison_column.")
        if args.comparison not in set(data["comparison"]):
            sys.exit(f"Error: no rows of comparison '{args.comparison}'. The comparisons are: {', '.join(sorted(set(data['comparison'])))}")
        data = data[data["comparison"] == args.comparison]
    several = comparison_c and data["comparison"].nunique() > 1
    passing = data[data["p"] <= args.p_cutoff]
    if passing.empty:
        sys.exit(f"Error: no term has {p_c} at or below {args.p_cutoff:g}; the smallest is {data['p'].min():.3g}. Raise --p_cutoff to plot it.")
    print(f"{len(passing)} of {len(data)} rows have {p_c} <= {args.p_cutoff:g}")
    data = passing.copy()
    if (data["p"] == 0).any():
        print("A p-value of exactly 0 has no logarithm; it is drawn as 1e-300.")
    data["neg_log10_p"] = -np.log10(data["p"].clip(lower=1e-300))
    p_label = f"-log10({p_c})"

    if args.kind == "mirror":
        if "direction" not in data:
            sys.exit("Error: mirrored bars need a column saying up or down; name it with --direction_column.")
        data = data[data["direction"] != ""]
        if data.empty:
            sys.exit(f"Error: no value of '{direction_c}' starts with '{args.up_value}' or '{args.down_value}' "
                     f"(it holds: {', '.join(map(str, table[direction_c].dropna().unique()[:6]))}). Set --up_value and --down_value.")
    if args.kind in ("bar", "mirror") and several:
        sys.exit(f"Error: the table holds {data['comparison'].nunique()} comparisons ({', '.join(sorted(set(data['comparison']))[:6])}). "
                 f"Give one with --comparison, or use --kind dot or heatmap to show them side by side.")
    has_direction = "direction" in data and data["direction"].ne("").any()
    if args.kind == "heatmap" and not (comparison_c or has_direction):
        sys.exit("Error: a heatmap needs a comparison column (or a direction column) to make its columns; name it with --comparison_column.")

    # The series a row belongs to: its comparison, its direction, or both. The top terms are taken within each.
    keys = (["comparison"] if several else []) + (["direction"] if has_direction else [])
    if args.kind == "heatmap" and not keys:
        keys = ["comparison"]
    data["series"] = data[keys].agg(lambda r: " ".join(v for v in r if v), axis=1) if keys else ""
    data = data.sort_values("p", kind="stable")
    if data.duplicated(["term", "series"]).any():
        print("Some terms appear more than once in a comparison; the row with the smallest p is kept.")
        data = data.drop_duplicates(["term", "series"])
    top = data.groupby("series", sort=False).head(args.top_n)
    grid = args.kind == "heatmap" or (args.kind == "dot" and several)
    if grid:      # a term in the top of one comparison is shown for every comparison where it passed
        top = data[data["term"].isin(set(top["term"]))]
    top = top.copy()
    top["label"] = [shorten(t, args.max_label_length) for t in top["term"]]

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    has_count = "count" in top and top["count"].notna().any()

    def scale(count):
        low, high = top["count"].min(), top["count"].max()
        if not high > low:
            return 120
        return 40 + 260 * (pd.Series(count).fillna(low) - low) / (high - low)      # a row with no count gets the smallest dot

    if grid:
        terms = list(dict.fromkeys(top.sort_values(["series", "p"], kind="stable")["term"]))
        series = list(dict.fromkeys(data.sort_values("series", kind="stable")["series"]))
        series = [s for s in series if s in set(top["series"])]
        labels = [shorten(t, args.max_label_length) for t in terms]
        fig, ax = plt.subplots(figsize=(3.6 + 0.085 * max(map(len, labels)) + 0.7 * len(series), max(3.4, 0.3 * len(terms) + 1.6)))
        y_of = {t: len(terms) - 1 - i for i, t in enumerate(terms)}
        x_of = {s: i for i, s in enumerate(series)}
        if args.kind == "heatmap":
            matrix = np.full((len(terms), len(series)), np.nan)
            for t, s, v in zip(top["term"], top["series"], top["neg_log10_p"]):
                matrix[len(terms) - 1 - y_of[t], x_of[s]] = v
            ax.set_facecolor("#f2f2f2")      # a grey cell: the term is not in that comparison's results at this cutoff
            drawn = ax.imshow(np.ma.masked_invalid(matrix), cmap=BLUES, aspect="auto", vmin=0)
            ax.set_yticks(range(len(terms)), labels, fontsize=8)
            ax.set_xticks(np.arange(-0.5, len(series)), minor=True)
            ax.set_yticks(np.arange(-0.5, len(terms)), minor=True)
            ax.grid(which="minor", color="white", linewidth=2)
            ax.tick_params(which="both", length=0)
            for side in ax.spines.values():
                side.set_visible(False)
        else:
            style(ax)
            ax.grid(axis="both", color=GRID, linewidth=0.6)
            drawn = ax.scatter([x_of[s] for s in top["series"]], [y_of[t] for t in top["term"]], c=top["neg_log10_p"], cmap=BLUES,
                               s=scale(top["count"]) if has_count else 120, edgecolors="white", linewidths=0.8)
            ax.set_yticks(range(len(terms) - 1, -1, -1), labels, fontsize=8)
            ax.set_xlim(-0.6, len(series) - 0.4)
            ax.set_ylim(-0.7, len(terms) - 0.3)
            if has_count:
                size_legend(ax, top["count"].dropna(), scale)
        ax.set_xticks(range(len(series)), series, fontsize=9, rotation=40 if max(map(len, series)) > 6 else 0,
                      ha="right" if max(map(len, series)) > 6 else "center")
        fig.colorbar(drawn, ax=ax, label=p_label, shrink=0.5, anchor=(0, 1), pad=0.03)
        top = top.sort_values(["series", "p"], kind="stable")
    elif args.kind == "mirror":
        up = top[top["direction"] == "up"].sort_values("p", kind="stable")
        down = top[top["direction"] == "down"].sort_values("p", kind="stable")
        top = pd.concat([up, down])
        top["signed_neg_log10_p"] = np.where(top["direction"] == "up", top["neg_log10_p"], -top["neg_log10_p"])
        fig, ax = plt.subplots(figsize=(8.6, max(3.0, 0.3 * len(top) + 1.6)))
        style(ax)
        y = np.arange(len(top))[::-1]
        ax.barh(y, top["signed_neg_log10_p"], color=np.where(top["direction"] == "up", UP, DOWN), height=0.7)
        reach = top["neg_log10_p"].max()
        for yi, value, label in zip(y, top["signed_neg_log10_p"], top["label"]):      # the name sits on the empty side of the bar
            ax.text(-0.02 * reach if value > 0 else 0.02 * reach, yi, label, ha="right" if value > 0 else "left", va="center", fontsize=8, color=INK)
        ax.axvline(0, color="#c2c2c2", linewidth=1)
        ax.set_xlim(-reach * 1.05 if len(down) else -reach * 1.6, reach * 1.05 if len(up) else reach * 1.6)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.xaxis.set_major_formatter(lambda v, _: f"{abs(v):g}")
        ax.set_xlabel(p_label, color=GREY)
        ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=UP, label=f"up ({len(up)})"), plt.Rectangle((0, 0), 1, 1, color=DOWN, label=f"down ({len(down)})")],
                  fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(0, 1), ncols=2)
    else:
        if "category" in top and args.kind == "bar":
            top = top.sort_values(["category", "p"], kind="stable")
        if top["label"].duplicated().any() or top["series"].ne("").any():      # the same term up and down: say which
            top["label"] = [f"{l} ({s})" if s else l for l, s in zip(top["label"], top["series"])]
        fig, ax = plt.subplots(figsize=(4.2 + 0.085 * top["label"].str.len().max(), max(3.4, 0.3 * len(top) + 1.4)))
        style(ax)
        y = np.arange(len(top))[::-1]
        if args.kind == "bar":
            colours = PALETTE[0]
            if "category" in top:
                kinds = list(dict.fromkeys(top["category"]))
                if len(kinds) <= len(PALETTE):
                    colours = [PALETTE[kinds.index(k)] for k in top["category"]]
                    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=PALETTE[i], label=k) for i, k in enumerate(kinds)],
                              fontsize=8, frameon=False, loc="lower right")
                else:
                    print(f"{len(kinds)} categories is more than can be told apart by colour; the bars are one colour.")
            ax.barh(y, top["neg_log10_p"], color=colours, height=0.7)
            if has_count:
                for yi, value, count in zip(y, top["neg_log10_p"], top["count"]):
                    if pd.notna(count):
                        ax.text(value, yi, f" {count:g}", va="center", fontsize=8, color=INK)
                ax.margins(x=0.08)
            ax.set_xlim(left=0)
            ax.set_xlabel(p_label + ("; number at the bar: gene count" if has_count else ""), color=GREY)
        else:
            x_is_ratio = "ratio" in top and top["ratio"].notna().all()
            x = top["ratio"] if x_is_ratio else top["neg_log10_p"]
            drawn = ax.scatter(x, y, c=top["neg_log10_p"], cmap=BLUES, s=scale(top["count"]) if has_count else 120,
                               edgecolors="white", linewidths=0.8, zorder=3)
            fig.colorbar(drawn, ax=ax, label=p_label, shrink=0.5, anchor=(0, 1), pad=0.03)
            ax.set_xlabel(ratio_name if x_is_ratio else p_label, color=GREY)
            ax.margins(x=0.12)
            ax.set_ylim(-0.7, len(top) - 0.3)
            if has_count:
                size_legend(ax, top["count"].dropna(), scale)
        ax.set_yticks(y, top["label"], fontsize=8)
    if args.title:
        ax.set_title(args.title, color=INK)
    fig.savefig(out / "enrichment_plot.png", dpi=200, bbox_inches="tight")
    keep = [c for c in ("term", "comparison", "direction", "category", "p", "neg_log10_p", "signed_neg_log10_p", "count", "ratio") if c in top]
    top[keep].rename(columns={"p": p_c}).to_csv(out / "enrichment_plot_data.csv", index=False)
    print(f"{args.kind} plot of {top['term'].nunique()} terms" + (f" in {top['series'].nunique()} series" if grid else ""))
    print("Wrote enrichment_plot.png, enrichment_plot_data.csv")


if __name__ == "__main__":
    main()
