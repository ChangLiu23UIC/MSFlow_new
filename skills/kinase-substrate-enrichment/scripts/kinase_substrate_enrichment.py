#!/usr/bin/env python3
"""Kinase-substrate enrichment analysis (KSEA): kinase activity inferred from its substrates' phosphosites.

Casado et al. 2013 (Sci Signal 6:rs6) scored a kinase by the mean change of its known substrate
sites against all sites. The z-score here is that of the KSEA App (Wiredja et al. 2017,
Bioinformatics 33:3489):

    z = (mean log2FC of the kinase's substrate sites - mean log2FC of all sites) * sqrt(m) / SD

with m the number of substrate sites found and SD the standard deviation of log2FC over all sites.
The p-value is from the standard normal distribution, corrected over kinases by Benjamini-Hochberg.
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
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

THREE_LETTER = {"SER": "S", "THR": "T", "TYR": "Y", "HIS": "H", "LYS": "K", "ARG": "R", "ASP": "D", "CYS": "C"}


def read_table(path, header_word=None):
    """A table. `header_word` finds the header line of a text file that starts with a few lines of
    notes, as the PhosphoSitePlus downloads do."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    skip = 0
    if header_word:
        with open(path, encoding="utf-8", errors="replace") as lines:
            for n, line in enumerate(lines):
                if n >= 20:
                    break
                if header_word in line.lower() and sep in line:
                    skip = n
                    break
    return pd.read_csv(path, sep=sep, skiprows=skip, encoding="utf-8", encoding_errors="replace")


def split_list(values):
    return [v for item in values or [] for v in str(item).split(",") if v.strip()]


def site_name(text):
    """'S15', 's15', 'Ser15', 'S15-p', 'pS15', 'AKT1_S473' -> 'S15' ... 'S473'. Empty if no residue and position can be read."""
    text = str(text).strip()
    three = re.search(r"(?i)\b(ser|thr|tyr|his|lys|arg|asp|cys)[\s-]?(\d+)", text)
    if three:
        return THREE_LETTER[three.group(1).upper()] + three.group(2)
    one = re.findall(r"([A-Za-z])(\d+)", text)
    return one[-1][0].upper() + one[-1][1] if one else ""


def read_links(path, organism):
    """Kinase-substrate pairs as columns kinase, substrate (gene, upper case), site."""
    table = read_table(path, header_word="kinase")
    lower = {str(c).strip().lower(): c for c in table.columns}
    if {"kinase", "sub_gene", "sub_mod_rsd"} <= set(lower):       # PhosphoSitePlus Kinase_Substrate_Dataset
        if organism:
            for col in ("kin_organism", "sub_organism"):
                if col in lower:
                    table = table[table[lower[col]].astype(str).str.lower() == organism.lower()]
            if table.empty:
                sys.exit(f"Error: {Path(path).name} has no kinase-substrate pairs for organism '{organism}'.")
        kinase = table[lower["gene"]] if "gene" in lower else table[lower["kinase"]]     # GENE is the kinase's gene symbol
        links = pd.DataFrame({"kinase": kinase, "substrate": table[lower["sub_gene"]], "site": table[lower["sub_mod_rsd"]]})
    elif {"kinase", "substrate", "site"} <= set(lower):
        links = pd.DataFrame({"kinase": table[lower["kinase"]], "substrate": table[lower["substrate"]], "site": table[lower["site"]]})
    else:
        sys.exit(f"Error: {Path(path).name} is not a kinase-substrate table. It needs columns kinase, substrate, site, or the "
                 f"PhosphoSitePlus columns GENE, KINASE, SUB_GENE, SUB_MOD_RSD. Its columns: {', '.join(map(str, table.columns[:15]))}")
    links = links.dropna().astype(str)
    links["kinase"] = links["kinase"].str.strip()
    links["substrate"] = links["substrate"].str.strip().str.upper()
    links["site"] = links["site"].map(site_name)
    return links[(links["site"] != "") & (links["kinase"] != "")].drop_duplicates()


def need(table, name, what, path):
    if name not in table.columns:
        sys.exit(f"Error: {Path(path).name} has no column '{name}' for {what}. "
                 f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    return table[name]


def read_sites(args, value_columns):
    """One row per gene and site, with the mean of each value column over the rows that report it."""
    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows")
    gene = need(table, args.gene_column, "the substrate gene", args.input).astype(str).str.split(";").str[0].str.strip().str.upper()
    if args.residue_column or args.position_column:
        if not (args.residue_column and args.position_column):
            sys.exit("Error: give both --residue_column and --position_column, or one --site_column such as S15.")
        position = pd.to_numeric(need(table, args.position_column, "the site position", args.input), errors="coerce")
        residue = need(table, args.residue_column, "the modified residue", args.input).astype(str).str.strip()
        site = (residue + position.astype("Int64").astype(str)).where(position.notna(), "")
    else:
        site = need(table, args.site_column, "the site (residue and position, such as S15)", args.input).astype(str)
    for name in value_columns:
        need(table, name, "the values", args.input)
    sites = pd.DataFrame({"gene": gene, "site": site}).join(table[value_columns].apply(pd.to_numeric, errors="coerce"))
    sites["site"] = sites["site"].str.split(r"[;,|]")              # a row for a peptide with two sites counts for both
    sites = sites.explode("site")
    sites["site"] = sites["site"].map(site_name)
    sites = sites[(sites["site"] != "") & ~sites["gene"].isin(["", "NAN", "NONE"])]
    if sites.empty:
        sys.exit(f"Error: no site could be read from {Path(args.input).name}. A site is a residue letter and a position, such as S15 or Y204.")
    return sites.groupby(["gene", "site"], as_index=False)[value_columns].mean()


def ksea(values, links, min_substrates, tail):
    """z-score per kinase for one column of values, indexed by (gene, site)."""
    values = values.dropna()
    mean_all, sd_all = values.mean(), values.std(ddof=1)
    found = links.join(values.rename("value"), on=["substrate", "site"], how="inner")
    rows = []
    for kinase, group in found.groupby("kinase"):
        m = len(group)
        if m < min_substrates:
            continue
        mean_sub = group["value"].mean()
        z = (mean_sub - mean_all) * np.sqrt(m) / sd_all
        p = norm.sf(abs(z)) * (2 if tail == "two-sided" else 1)
        rows.append({"Kinase": kinase, "n_substrates": m, "mean_log2FC": mean_sub, "enrichment": mean_sub - mean_all,
                     "z_score": z, "p_value": p,
                     "substrates": ";".join(sorted(group["substrate"] + "_" + group["site"]))})
    return pd.DataFrame(rows), found, mean_all, sd_all


def main():
    parser = argparse.ArgumentParser(description="KSEA: kinase z-scores from phosphosite fold changes and a kinase-substrate table")
    parser.add_argument("--input", required=True, help="Phosphosite results table: gene, site, log2 fold change")
    parser.add_argument("--input_kinase_substrate", required=True, help="Kinase-substrate table (PhosphoSitePlus Kinase_Substrate_Dataset, or kinase,substrate,site)")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--gene_column", default="Gene", help="Gene symbol of the phosphoprotein")
    parser.add_argument("--site_column", default="Site", help="Residue and position in one column, such as S15")
    parser.add_argument("--residue_column", help="Residue letter, when it is in a column of its own")
    parser.add_argument("--position_column", help="Position in the protein, when it is in a column of its own")
    parser.add_argument("--logfc_column", default="log2FC")
    parser.add_argument("--organism", help="Keep only pairs of this organism in a PhosphoSitePlus table, such as human")
    parser.add_argument("--min_substrates", type=int, default=5, help="Fewest substrate sites found in the data for a kinase to be scored")
    parser.add_argument("--tail", default="two-sided", choices=["two-sided", "one-sided"])
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--top_n", type=int, default=30, help="Kinases in the bar chart, by absolute z-score")
    parser.add_argument("--sample_columns", nargs="+", help="Also score each of these columns (log2 ratios per sample)")
    parser.add_argument("--center_rows", action="store_true", help="Subtract each site's mean over the sample columns first (for log2 intensities)")
    args = parser.parse_args()

    samples = split_list(args.sample_columns)
    links = read_links(args.input_kinase_substrate, args.organism)
    print(f"{Path(args.input_kinase_substrate).name}: {len(links)} kinase-substrate site pairs, {links['kinase'].nunique()} kinases")
    sites = read_sites(args, [args.logfc_column] + samples).set_index(["gene", "site"])
    fold = sites[args.logfc_column].dropna()
    if len(fold) < 3 or fold.std(ddof=1) == 0:
        sys.exit(f"Error: column '{args.logfc_column}' has {len(fold)} sites with a number and no spread, so no z-score can be computed.")

    results, found, mean_all, sd_all = ksea(fold, links, args.min_substrates, args.tail)
    print(f"{len(fold)} sites with a log2FC (mean {mean_all:.3f}, SD {sd_all:.3f}); {found[['substrate', 'site']].drop_duplicates().shape[0]} "
          f"of them are substrates of {found['kinase'].nunique()} kinases")
    if results.empty:
        most = found.groupby("kinase").size().max() if len(found) else 0
        sys.exit(f"Error: no kinase has {args.min_substrates} or more substrate sites in the data (the most is {most}). Check that "
                 f"'{args.gene_column}' holds gene symbols of the same organism as the kinase-substrate table, or lower --min_substrates.")
    results["adj_p_value"] = multipletests(results["p_value"], method="fdr_bh")[1]
    results["significant"] = results["adj_p_value"] <= args.padj_threshold
    results["direction"] = np.where(results["z_score"] > 0, "Up", "Down")
    columns = ["Kinase", "n_substrates", "mean_log2FC", "enrichment", "z_score", "p_value", "adj_p_value", "significant", "direction", "substrates"]
    results = results[columns].sort_values("z_score", ascending=False).reset_index(drop=True)

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out / "ksea_results.csv", index=False)
    found.rename(columns={"kinase": "Kinase", "substrate": "Gene", "site": "Site", "value": "log2FC"}).sort_values(
        ["Kinase", "Gene", "Site"]).to_csv(out / "ksea_kinase_substrate_links.csv", index=False)
    written = ["ksea_results.csv", "ksea_kinase_substrate_links.csv"]

    shown = results.reindex(results["z_score"].abs().sort_values(ascending=False).index).head(args.top_n).sort_values("z_score")
    shown.drop(columns="substrates").to_csv(out / "ksea_barplot.csv", index=False)
    fig, ax = plt.subplots(figsize=(6.5, max(2.5, 0.26 * len(shown) + 1.2)))
    colours = np.where(~shown["significant"], "#b5b5b5", np.where(shown["z_score"] > 0, "#c0392b", "#2c6fb0"))
    ax.barh(range(len(shown)), shown["z_score"], color=colours)
    ax.set_yticks(range(len(shown)), [f"{k} ({m})" for k, m in zip(shown["Kinase"], shown["n_substrates"])], fontsize=8)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel(f"Kinase z-score (coloured: adjusted p <= {args.padj_threshold:g}; substrates in brackets)")
    fig.savefig(out / "ksea_barplot.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    written += ["ksea_barplot.png", "ksea_barplot.csv"]

    if samples:
        per_sample = sites[samples]
        if args.center_rows:
            per_sample = per_sample.sub(per_sample.mean(axis=1), axis=0)
        scores = {}
        for name in samples:
            one = ksea(per_sample[name], links, args.min_substrates, args.tail)[0]
            scores[name] = one.set_index("Kinase")["z_score"] if len(one) else pd.Series(dtype=float)
        scores = pd.DataFrame(scores).rename_axis("Kinase").sort_index()
        scores.to_csv(out / "ksea_sample_scores.csv")
        spread = scores.abs().max(axis=1).sort_values(ascending=False)
        top = scores.loc[spread.index[:args.top_n]]
        limit = max(1e-9, float(np.nanmax(np.abs(top.values)))) if top.size else 1
        fig, ax = plt.subplots(figsize=(max(4, 0.45 * len(samples) + 2.5), max(2.5, 0.26 * len(top) + 1.5)))
        image = ax.imshow(top.values, aspect="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
        ax.set_xticks(range(len(samples)), samples, rotation=90, fontsize=8)
        ax.set_yticks(range(len(top)), top.index, fontsize=8)
        fig.colorbar(image, ax=ax, label="Kinase z-score")
        fig.savefig(out / "ksea_sample_scores.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        written += ["ksea_sample_scores.csv", "ksea_sample_scores.png"]
        print(f"Scored {len(scores)} kinases in each of {len(samples)} sample columns")

    print(f"Scored {len(results)} kinases with {args.min_substrates} or more substrate sites: "
          f"{int(results['significant'].sum())} with adjusted p <= {args.padj_threshold:g} ({args.tail})")
    print(f"Wrote to {out}: {', '.join(written)}")


if __name__ == "__main__":
    main()
