#!/usr/bin/env python3
"""Gene set enrichment analysis on a ranked list, or one enrichment score per sample.

prerank  GSEA on a preranked list (Subramanian et al. 2005, PNAS 102:15545), as run by
         GSEAPreranked and fgsea: genes ranked by log2 fold change, signed -log10 p or t.
ssgsea   single-sample GSEA (Barbie et al. 2009, Nature 462:108): one score per set and sample.
gsva     GSVA (Hanzelmann et al. 2013, BMC Bioinformatics 14:7): one score per set and sample.

The enrichment statistics are gseapy's; this script prepares the ranking, reads the gene
sets from a GMT file, and writes the tables and plots.
"""

import argparse
import re
import sys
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
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def read_gmt(path):
    """A GMT file: one set per line, tab-separated: name, description, gene, gene, ..."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such gene-set file: {path}")
    sets = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = [p.strip() for p in line.split("\t")]
        if len(parts) >= 3 and parts[0]:
            sets[parts[0]] = list(dict.fromkeys(g for g in parts[2:] if g))
    if not sets:
        sys.exit(f"Error: {path.name} holds no gene sets. A GMT file has one set per line, tab-separated: "
                 "name, description, then the genes.")
    return sets


def column(table, name, what, path):
    if name not in table.columns:
        sys.exit(f"Error: {Path(path).name} has no column '{name}' for {what}. "
                 f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    return table[name]


def split_list(values):
    return [v for item in values or [] for v in str(item).split(",") if v.strip()]


def safe(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name)).strip("_")[:60] or "set"


def ranking(table, args):
    """One score per gene, highest first. A gene on several rows keeps its largest absolute score."""
    genes = column(table, args.gene_column, "the gene names", args.input).astype(str).str.strip()
    if args.rank_by == "log2FC":
        score = pd.to_numeric(column(table, args.logfc_column, "the log2 fold change", args.input), errors="coerce")
    elif args.rank_by == "t":
        score = pd.to_numeric(column(table, args.t_column, "the t statistic", args.input), errors="coerce")
    elif args.rank_by == "column":
        if not args.rank_column:
            sys.exit("Error: --rank_by column needs --rank_column, the name of the column to rank by.")
        score = pd.to_numeric(column(table, args.rank_column, "the ranking score", args.input), errors="coerce")
    else:   # signed_p: the sign of the fold change times -log10 p
        fold = pd.to_numeric(column(table, args.logfc_column, "the log2 fold change", args.input), errors="coerce")
        p = pd.to_numeric(column(table, args.p_column, "the p-value", args.input), errors="coerce")
        if ((p < 0) | (p > 1)).any():
            sys.exit(f"Error: column '{args.p_column}' has values outside 0 to 1, so it is not a p-value.")
        smallest = p[p > 0].min() if (p > 0).any() else 1e-300
        score = np.sign(fold) * -np.log10(p.clip(lower=smallest))    # p = 0 counts as the smallest p seen
    ranked = pd.DataFrame({"gene": genes, "score": score})
    ranked = ranked[ranked["score"].notna() & ~ranked["gene"].isin(["", "nan", "NaN", "None"])]
    ranked = ranked.reindex(ranked["score"].abs().sort_values(ascending=False, kind="stable").index)
    ranked = ranked.drop_duplicates("gene").sort_values("score", ascending=False, kind="stable")
    return ranked.set_index("gene")["score"]


def enrichment_plot(term, row, running, hits, scores, path):
    fig, (top, mid, low) = plt.subplots(3, 1, figsize=(6.5, 5.5), sharex=True, gridspec_kw={"height_ratios": [3, 0.6, 1.4], "hspace": 0.05})
    x = np.arange(len(running))
    top.plot(x, running, color="#2a7f3f", lw=1.6)
    top.axhline(0, color="grey", lw=0.6)
    top.set_ylabel("Running enrichment score")
    top.set_title(f"{term}\nNES {row['NES']:.2f}, p {row['p_value']:.3g}, FDR {row['adj_p_value']:.3g}", fontsize=10)
    mid.vlines(hits, 0, 1, color="black", lw=0.6)
    mid.set_yticks([])
    mid.set_ylabel("Hits", rotation=0, ha="right", va="center")
    low.fill_between(x, scores, color="#9a9a9a")
    low.set_ylabel("Ranking score")
    low.set_xlabel("Rank in the ordered gene list")
    low.set_xlim(0, len(running) - 1)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def nes_charts(results, args, out):
    """Bar chart (and dot plot, if asked) of the sets with the strongest NES in each direction."""
    half = max(1, args.top_n // 2)
    shown = pd.concat([results[results["NES"] > 0].nlargest(half, "NES"), results[results["NES"] < 0].nsmallest(half, "NES")])
    shown = shown.sort_values("NES")
    if shown.empty:
        return []
    shown.to_csv(out / "gsea_nes_barplot.csv", index=False)
    height = max(3, 0.3 * len(shown) + 1.2)
    fig, ax = plt.subplots(figsize=(8, height))
    passed = shown["adj_p_value"] <= args.fdr_threshold
    colours = np.where(shown["NES"] > 0, "#c0392b", "#2c6fb0")
    bars = ax.barh(range(len(shown)), shown["NES"], color=colours)
    for bar, ok in zip(bars, passed):
        bar.set_alpha(1.0 if ok else 0.35)
    ax.set_yticks(range(len(shown)), shown["Term"], fontsize=8)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel(f"Normalised enrichment score (solid: FDR <= {args.fdr_threshold:g})")
    fig.savefig(out / "gsea_nes_barplot.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    written = ["gsea_nes_barplot.png", "gsea_nes_barplot.csv"]
    if args.create_dot_plot:
        fig, ax = plt.subplots(figsize=(8, height))
        strength = -np.log10(shown["adj_p_value"].clip(lower=1e-10))
        dots = ax.scatter(shown["NES"], range(len(shown)), s=20 + 6 * shown["matched_size"].clip(upper=60), c=strength, cmap="viridis", edgecolor="black", lw=0.4)
        ax.set_yticks(range(len(shown)), shown["Term"], fontsize=8)
        ax.axvline(0, color="grey", lw=0.6)
        ax.set_xlabel("Normalised enrichment score (dot size: genes of the set in the list)")
        fig.colorbar(dots, ax=ax, label="-log10 FDR")
        fig.savefig(out / "gsea_dot_plot.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        written.append("gsea_dot_plot.png")
    return written


def run_prerank(gp, table, sets, args, out):
    ranked = ranking(table, args)
    if len(ranked) < 10:
        sys.exit(f"Error: only {len(ranked)} genes have a ranking score; GSEA needs a ranked list of all measured genes.")
    print(f"Ranked {len(ranked)} genes by {args.rank_by} (from {len(table)} rows)")
    ranked.rename("score").rename_axis("gene").to_csv(out / "ranked_list.csv")
    in_list = {name: len(set(genes) & set(ranked.index)) for name, genes in sets.items()}
    kept = sum(args.min_size <= n <= args.max_size for n in in_list.values())
    if not kept:
        sys.exit(f"Error: no gene set has between {args.min_size} and {args.max_size} genes in the ranked list "
                 f"(the largest overlap is {max(in_list.values())}). Check that column '{args.gene_column}' uses the same "
                 "kind of gene name as the gene-set file, or lower --min_size.")
    done = gp.prerank(ranked, sets, min_size=args.min_size, max_size=args.max_size, permutation_num=args.permutations,
                      weight=1.0 if args.weight is None else args.weight, seed=args.seed, threads=args.threads, outdir=None, no_plot=True)
    raw = done.res2d
    results = pd.DataFrame({
        "Term": raw["Term"].astype(str),
        "ES": pd.to_numeric(raw["ES"]), "NES": pd.to_numeric(raw["NES"]),
        "p_value": pd.to_numeric(raw["NOM p-val"]), "adj_p_value": pd.to_numeric(raw["FDR q-val"]),
        "fwer_p_value": pd.to_numeric(raw["FWER p-val"]),
    })
    results["set_size"] = results["Term"].map(lambda t: len(sets[t]))
    results["matched_size"] = results["Term"].map(in_list)
    results["leading_edge_size"] = raw["Lead_genes"].map(lambda g: len([x for x in str(g).split(";") if x])).values
    results["leading_edge_genes"] = raw["Lead_genes"].values
    results["significant"] = results["adj_p_value"] <= args.fdr_threshold
    results["direction"] = np.where(results["NES"] > 0, "Up", "Down")
    results = results.sort_values(["adj_p_value", "p_value"], kind="stable").reset_index(drop=True)
    results.to_csv(out / "gsea_results.csv", index=False)
    written = ["gsea_results.csv", "ranked_list.csv"] + nes_charts(results, args, out)
    for _, row in results.reindex(results["NES"].abs().sort_values(ascending=False).index).head(args.n_enrichment_plots).iterrows():
        detail = done.results[row["Term"]]
        hits = np.zeros(len(ranked), dtype=bool)
        hits[detail["hits"]] = True
        pd.DataFrame({"rank": np.arange(1, len(ranked) + 1), "gene": ranked.index, "score": ranked.values,
                      "in_set": hits, "running_es": detail["RES"]}).to_csv(out / f"enrichment_{safe(row['Term'])}.csv", index=False)
        enrichment_plot(row["Term"], row, np.asarray(detail["RES"]), detail["hits"], ranked.values, out / f"enrichment_{safe(row['Term'])}.png")
        written += [f"enrichment_{safe(row['Term'])}.png", f"enrichment_{safe(row['Term'])}.csv"]
    print(f"Tested {len(results)} gene sets ({len(sets) - len(results)} outside {args.min_size}-{args.max_size} genes), "
          f"{args.permutations} permutations: {int(results['significant'].sum())} with FDR <= {args.fdr_threshold:g}")
    return written


def run_per_sample(gp, table, sets, args, out):
    genes = column(table, args.gene_column, "the gene names", args.input).astype(str).str.strip()
    ids = set(args.id_columns.split()) | {args.gene_column}
    samples = split_list(args.sample_columns) or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
    missing = [s for s in samples if s not in table.columns]
    if missing:
        sys.exit(f"Error: {Path(args.input).name} has no sample column(s) {', '.join(missing)}. "
                 f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    if not samples:
        sys.exit(f"Error: {Path(args.input).name} has no numeric sample columns besides {', '.join(sorted(ids))}.")
    matrix = table[samples].apply(pd.to_numeric, errors="coerce")
    matrix.index = genes
    matrix = matrix[~matrix.index.isin(["", "nan", "NaN", "None"])]
    with_gaps = int(matrix.isna().any(axis=1).sum())
    matrix = matrix.dropna().groupby(level=0, sort=False).mean()     # a gene on several rows: the mean of its rows
    print(f"{len(matrix)} genes x {len(samples)} samples ({with_gaps} rows with missing values left out)")
    in_data = {name: len(set(g) & set(matrix.index)) for name, g in sets.items()}
    if not any(args.min_size <= n <= args.max_size for n in in_data.values()):
        sys.exit(f"Error: no gene set has between {args.min_size} and {args.max_size} genes in the matrix "
                 f"(the largest overlap is {max(in_data.values())}). Check the gene names, or lower --min_size.")
    if args.method == "ssgsea":
        done = gp.ssgsea(matrix, sets, sample_norm_method=args.sample_norm, min_size=args.min_size, max_size=args.max_size,
                         weight=0.25 if args.weight is None else args.weight, seed=args.seed, threads=args.threads, outdir=None, no_plot=True)
        raw = done.res2d.assign(ES=lambda d: pd.to_numeric(d["ES"]), NES=lambda d: pd.to_numeric(d["NES"]))
        scores = raw.pivot(index="Term", columns="Name", values="NES")[samples]
        raw.pivot(index="Term", columns="Name", values="ES")[samples].to_csv(out / "ssgsea_raw_scores.csv")
        name, written = "ssgsea_scores", ["ssgsea_scores.csv", "ssgsea_raw_scores.csv"]
    else:
        done = gp.gsva(matrix, sets, kcdf=args.kcdf, min_size=args.min_size, max_size=args.max_size, seed=args.seed, threads=args.threads, outdir=None)
        raw = done.res2d.assign(ES=lambda d: pd.to_numeric(d["ES"]))
        scores = raw.pivot(index="Term", columns="Name", values="ES")[samples]
        name, written = "gsva_scores", ["gsva_scores.csv"]
    scores.columns.name = None
    scores.to_csv(out / f"{name}.csv")

    spread = scores.var(axis=1).sort_values(ascending=False)
    shown = scores.loc[spread.index[:args.top_n]]
    centred = shown.sub(shown.mean(axis=1), axis=0).div(shown.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0)
    centred.to_csv(out / f"{name}_heatmap.csv")
    fig, ax = plt.subplots(figsize=(max(5, 0.45 * len(samples) + 4), max(3, 0.28 * len(shown) + 1.5)))
    limit = max(1e-9, float(np.abs(centred.values).max()))
    image = ax.imshow(centred.values, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
    ax.set_xticks(range(len(samples)), samples, rotation=90, fontsize=8)
    ax.set_yticks(range(len(shown)), shown.index, fontsize=8)
    fig.colorbar(image, ax=ax, label="Score, z-scored per gene set")
    fig.savefig(out / f"{name}_heatmap.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Scored {len(scores)} gene sets in {len(samples)} samples with {args.method}")
    return written + [f"{name}_heatmap.png", f"{name}_heatmap.csv"]


def main():
    parser = argparse.ArgumentParser(description="Preranked GSEA, single-sample GSEA or GSVA against a local gene-set file")
    parser.add_argument("--input", required=True, help="Results table (prerank) or matrix of genes x samples (ssgsea, gsva)")
    parser.add_argument("--input_gmt", help="Gene sets as a GMT file")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--method", default="prerank", choices=["prerank", "ssgsea", "gsva"])
    parser.add_argument("--gene_column", default="Gene", help="Column of gene names, as written in the gene sets")
    parser.add_argument("--rank_by", default="log2FC", choices=["log2FC", "signed_p", "t", "column"])
    parser.add_argument("--logfc_column", default="log2FC")
    parser.add_argument("--p_column", default="p_value")
    parser.add_argument("--t_column", default="t_statistic")
    parser.add_argument("--rank_column", help="Any numeric column to rank by, with --rank_by column")
    parser.add_argument("--sample_columns", nargs="+", help="Sample columns for ssgsea/gsva (default: every numeric column)")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns of the matrix, space-separated")
    parser.add_argument("--min_size", type=int, default=15, help="Fewest genes of a set that must be in the data")
    parser.add_argument("--max_size", type=int, default=500)
    parser.add_argument("--permutations", type=int, default=1000, help="Gene-set permutations for prerank")
    parser.add_argument("--weight", type=float, default=None, help="Exponent on the ranking score (default 1 for prerank, 0.25 for ssgsea)")
    parser.add_argument("--sample_norm", default="rank", choices=["rank", "log", "log_rank", "custom"])
    parser.add_argument("--kcdf", default="Gaussian", choices=["Gaussian", "Poisson", "none"])
    parser.add_argument("--fdr_threshold", type=float, default=0.25)
    parser.add_argument("--top_n", type=int, default=20, help="Gene sets shown in the bar chart or heatmap")
    parser.add_argument("--n_enrichment_plots", type=int, default=5)
    parser.add_argument("--create_dot_plot", action="store_true")
    parser.add_argument("--enrichr_library", help="Name of an Enrichr library to download instead of a GMT file (needs network)")
    parser.add_argument("--organism", default="human", help="Organism of the Enrichr library")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    if not args.input_gmt and not args.enrichr_library:
        sys.exit("Error: no gene sets. Give a GMT file as --input_gmt (or name an Enrichr library with --enrichr_library, which downloads it).")
    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    import gseapy as gp      # slow to load, so only once the inputs are known to be there
    if args.input_gmt:
        sets = read_gmt(args.input_gmt)
        print(f"{Path(args.input_gmt).name}: {len(sets)} gene sets")
    else:
        try:
            sets = gp.get_library(args.enrichr_library, organism=args.organism)
        except Exception as error:
            sys.exit(f"Error: could not download the Enrichr library '{args.enrichr_library}': {error}")
        print(f"Enrichr library {args.enrichr_library}: {len(sets)} gene sets (downloaded)")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = (run_prerank if args.method == "prerank" else run_per_sample)(gp, table, sets, args, out)
    print(f"Wrote to {out}: {', '.join(written)}")


if __name__ == "__main__":
    main()
