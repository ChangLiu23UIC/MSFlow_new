#!/usr/bin/env python3
"""Metaproteomics: lowest common ancestor per peptide and biomass share per taxon.

A peptide that matches several lineages is assigned to their lowest common ancestor (LCA), the deepest
rank at which all its lineages agree (as in Unipept, Mesuere et al., J. Proteome Res. 2012;11:5773, and
MetaLab). At each rank, the intensities of the peptides assigned at that rank or deeper are summed per
taxon and sample; a taxon's share of that sum is its biomass estimate (summed taxon-specific peptide
intensity, as in Kleiner et al., Nat. Commun. 2017;8:1558 for proteins, and MetaLab for peptides).
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLANK = {"", "nan", "none", "na", "n/a", "unassigned", "unclassified", "-"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def listed(values, columns):
    """Names given as separate values, as one comma-separated value, or as one space-separated value."""
    out = []
    for item in (v.strip() for value in values or [] for v in str(value).split(",")):
        if item and item not in columns and all(w in columns for w in item.split()):
            out += item.split()
        elif item:
            out.append(item)
    return out


def need(table, columns, what, name="the table"):
    missing = [c for c in columns if c not in table.columns]
    if missing:
        sys.exit(f"Error: {name} has no column '{missing[0]}' ({what}). It has: {', '.join(map(str, table.columns[:20]))}")


def cut(names):
    """A lineage ends at its first blank rank."""
    out = []
    for name in names:
        name = str(name).strip()
        if name.lower() in BLANK:
            break
        out.append(name)
    return tuple(out)


def lineages_of(table, args, rank_columns):
    """For each row, the list of lineages it names (each a tuple of taxon names, highest rank first)."""
    if rank_columns:
        return [[cut(row)] for row in table[rank_columns].itertuples(index=False)]
    need(table, [args.taxon_column], "the taxon or lineage of each row")
    found = []
    for cell in table[args.taxon_column].astype(str):
        options = cell.split(args.alternatives_separator) if args.alternatives_separator else [cell]
        found.append([cut(option.split(args.lineage_separator) if args.lineage_separator else [option]) for option in options])
    return found


def common_ancestor(lineages):
    lineages = [l for l in lineages if l]
    if not lineages:
        return ()
    depth = 0
    while all(len(l) > depth for l in lineages) and len({l[depth] for l in lineages}) == 1:
        depth += 1
    return lineages[0][:depth]


def main():
    parser = argparse.ArgumentParser(description="Lowest common ancestor per peptide and summed intensity per taxon")
    parser.add_argument("--input", required=True, help="Peptide or protein table with sample intensity columns")
    parser.add_argument("--input_lineage", default="", help="Peptide-to-lineage table; several rows per peptide are allowed")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Intensity columns; default every numeric column")
    parser.add_argument("--peptide_column", default="Peptide", help="Key shared with the lineage table")
    parser.add_argument("--taxon_column", default="Taxon", help="Column with a taxon name or a lineage string")
    parser.add_argument("--rank_columns", nargs="+", default=None, help="One column per rank, highest first, instead of a lineage string")
    parser.add_argument("--ranks", nargs="+", default=["superkingdom", "phylum", "class", "order", "family", "genus", "species"])
    parser.add_argument("--lineage_separator", default=";", help="Between the ranks of one lineage")
    parser.add_argument("--alternatives_separator", default="|", help="Between the lineages one peptide matches")
    parser.add_argument("--function_column", default="", help="Function (COG, KEGG, GO) of each row")
    parser.add_argument("--share_of", default="assigned", choices=["assigned", "all"])
    parser.add_argument("--min_peptides", type=int, default=1, help="Rows a taxon needs to be reported")
    parser.add_argument("--plot_rank", default="", help="Rank drawn; default the deepest rank holding at least half of the intensity")
    parser.add_argument("--top_n", type=int, default=15, help="Taxa drawn; the rest become 'Other'")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    source = table
    if args.input_lineage:
        source = read_table(args.input_lineage)
        print(f"Read {Path(args.input_lineage).name}: {len(source)} lineage rows")
        need(table, [args.peptide_column], "the key shared with the lineage table")
        need(source, [args.peptide_column], "the key shared with the peptide table", "the lineage table")
    rank_columns = listed(args.rank_columns, source.columns)
    need(source, rank_columns, "a rank column", "the lineage table" if args.input_lineage else "the table")
    per_row = lineages_of(source, args, rank_columns)
    if args.input_lineage:          # gather every lineage a peptide has, over all its rows
        by_key = {}
        for key, found in zip(source[args.peptide_column], per_row):
            by_key.setdefault(key, []).extend(found)
        per_row = [by_key.get(key, []) for key in table[args.peptide_column]]
    lca = [common_ancestor(found) for found in per_row]
    ranks = list(rank_columns) if rank_columns else [w for item in args.ranks for w in str(item).replace(",", " ").split()]
    deepest = max((len(l) for l in lca), default=0)
    if deepest == 0:
        sys.exit("Error: no row could be given a taxon. Check --taxon_column, --lineage_separator and --alternatives_separator "
                 f"(first value read: {source[rank_columns[0] if rank_columns else args.taxon_column].iat[0]}).")
    if deepest > len(ranks):
        sys.exit(f"Error: a lineage has {deepest} levels but --ranks names {len(ranks)} ({', '.join(ranks)}). Give one rank name per level.")

    taken = set(rank_columns) | {args.peptide_column, args.taxon_column, args.function_column}
    samples = listed(args.sample_columns, table.columns) or [c for c in table.columns if c not in taken and pd.api.types.is_numeric_dtype(table[c])]
    need(table, samples, "a sample column")
    if not samples:
        sys.exit("Error: the table has no numeric sample columns; name them with --sample_columns.")
    values = table[samples].apply(pd.to_numeric, errors="coerce").fillna(0)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    keep = [c for c in (args.peptide_column,) if c in table.columns] or [table.columns[0]]
    assigned = table[keep].copy()
    assigned["n_lineages"] = [len({l for l in found if l}) for found in per_row]
    assigned["lca_rank"] = [ranks[len(l) - 1] if l else "" for l in lca]
    assigned["lca_taxon"] = [l[-1] if l else "" for l in lca]
    assigned["lca_lineage"] = [args.lineage_separator.join(l) or "" for l in lca] if args.lineage_separator else assigned["lca_taxon"]
    assigned.to_csv(out / "peptide_taxonomy.csv", index=False)
    wrote = ["peptide_taxonomy.csv"]

    depth = np.array([len(l) for l in lca])
    total = values.sum()
    intensity, share = [], []
    for level, rank in enumerate(ranks[:deepest]):
        at = depth > level                       # specific at this rank: the LCA is this rank or a deeper one
        names = pd.Series([l[level] if len(l) > level else None for l in lca], index=table.index)
        summed = values[at].groupby(names[at]).sum()
        count = names[at].value_counts().reindex(summed.index)
        summed = summed[(count >= args.min_peptides).values]
        base = summed.sum() if args.share_of == "assigned" else total
        head = pd.DataFrame({"rank": rank, "taxon": summed.index, "n_peptides": count[summed.index].values})
        intensity.append(pd.concat([head, summed.reset_index(drop=True)], axis=1))
        share.append(pd.concat([head, (100 * summed / base.where(base > 0)).reset_index(drop=True)], axis=1))
        print(f"{rank}: {len(summed)} taxa, {100 * values[at].values.sum() / max(total.sum(), 1e-300):.1f}% of the intensity is specific at this rank")
    intensity, share = pd.concat(intensity, ignore_index=True), pd.concat(share, ignore_index=True)
    intensity.to_csv(out / "taxon_intensity.csv", index=False)
    share.to_csv(out / "taxon_share.csv", index=False)
    wrote += ["taxon_intensity.csv", "taxon_share.csv"]

    plot_rank = args.plot_rank
    if not plot_rank:
        holding = [r for level, r in enumerate(ranks[:deepest]) if values[depth > level].values.sum() >= 0.5 * total.sum()]
        plot_rank = holding[-1] if holding else ranks[0]
    if plot_rank not in ranks[:deepest]:
        sys.exit(f"Error: --plot_rank '{plot_rank}' is not a rank with assigned peptides. Ranks with data: {', '.join(ranks[:deepest])}")
    drawn = share[share["rank"] == plot_rank].set_index("taxon")[samples]
    if drawn.empty:
        sys.exit(f"Error: no taxon at rank '{plot_rank}' has {args.min_peptides} or more peptides.")
    drawn = drawn.loc[drawn.mean(axis=1).sort_values(ascending=False).index]
    if len(drawn) > args.top_n:
        drawn = pd.concat([drawn.iloc[:args.top_n], drawn.iloc[args.top_n:].sum().to_frame("Other").T])
    drawn.rename_axis("taxon").reset_index().to_csv(out / "taxonomy_stacked_bar.csv", index=False)
    fig, ax = plt.subplots(figsize=(max(5, 0.5 * len(samples) + 3.5), 4.8))
    bottom = np.zeros(len(samples))
    colours = list(plt.cm.tab20.colors)
    for n, (taxon, row) in enumerate(drawn.iterrows()):
        ax.bar(samples, row.values, bottom=bottom, label=str(taxon), color="#b0b0b0" if taxon == "Other" else colours[n % 20], width=0.8)
        bottom += np.nan_to_num(row.values)
    ax.set_ylabel(f"Share of {'assigned' if args.share_of == 'assigned' else 'all'} peptide intensity (%)")
    ax.set_title(args.title or f"Biomass by {plot_rank}")
    ax.tick_params(axis="x", rotation=60)
    ax.legend(fontsize=7, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(out / "taxonomy_stacked_bar.png", dpi=200)
    wrote += ["taxonomy_stacked_bar.png", "taxonomy_stacked_bar.csv"]

    if args.function_column:
        need(table, [args.function_column], "the function of each row")
        level = ranks.index(plot_rank)
        at = (depth > level) & table[args.function_column].notna().values
        names = pd.Series([l[level] if len(l) > level else None for l in lca], index=table.index)
        by = values[at].groupby([names[at].rename("taxon"), table.loc[at, args.function_column].rename("function")]).sum().reset_index()
        by.insert(0, "rank", plot_rank)
        by.to_csv(out / "taxon_function.csv", index=False)
        wrote.append("taxon_function.csv")
        print(f"{len(by)} taxon-function pairs at rank {plot_rank}")
    print(f"{int((depth > 0).sum())} of {len(table)} rows have a taxon; {int((np.array(assigned['n_lineages']) > 1).sum())} matched several lineages")
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
