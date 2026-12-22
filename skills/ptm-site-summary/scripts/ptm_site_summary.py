#!/usr/bin/env python3
"""Count PTM sites, modified peptides and proteins, and describe how the sites are spread.

Reads a site table (one row per site) or a modified-peptide table (one row per peptide or PSM,
with the modifications written inside the sequence in brackets). Localisation classes follow
Olsen et al., Cell 2006 (class I: probability > 0.75; class II: 0.5 to 0.75; class III: below).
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
from scipy.stats import fisher_exact

CLOSING = {"(": ")", "[": "]", "{": "}"}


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


def need(table, column, what):
    if column not in table.columns:
        sys.exit(f"Error: no column '{column}' ({what}). The table has: {', '.join(map(str, table.columns[:20]))}")


def parse_mods(text):
    """'_AAS(Phospho (STY))PM[15.99]K_' -> ('AASPMK', [(3, 'S', 'Phospho (STY)'), (5, 'M', '15.99')]).
    Position 0 with residue 'N-term' is a modification written before the first residue."""
    text, plain, mods, i = str(text), [], [], 0
    while i < len(text):
        ch = text[i]
        if ch in CLOSING:
            depth, j = 1, i + 1
            while j < len(text) and depth:
                depth += (text[j] == ch) - (text[j] == CLOSING[ch])
                j += 1
            mods.append((len(plain), plain[-1] if plain else "N-term", text[i + 1:j - 1]))
            i = j
            continue
        if "A" <= ch <= "Z":
            plain.append(ch)
        i += 1
    return "".join(plain), mods


def from_peptides(table, args, samples):
    """One row per modified site and one row per peptide, from a modified-peptide table."""
    need(table, args.modified_sequence_column, "the peptide sequence with its modifications in brackets")
    wanted, second = args.modification.lower(), args.modification2.lower()
    start = args.peptide_start_column if args.peptide_start_column in table.columns else None
    has_protein = args.protein_column in table.columns
    peptides, sites = [], []
    for row, text in enumerate(table[args.modified_sequence_column]):
        plain, mods = parse_mods(text)
        first = [m for m in mods if wanted in m[2].lower()]
        protein = table[args.protein_column].iat[row] if has_protein else ""
        peptides.append({"row": row, "peptide": str(text).strip("_"), "protein": protein, "n_mod": len(first),
                         "n_mod2": sum(second in m[2].lower() for m in mods) if second else 0})
        for position, residue, _ in first:
            # Without the peptide's start in the protein, a site is known only by its peptide: the same
            # residue seen on two overlapping peptides then counts twice.
            where = f"{residue}{int(table[start].iat[row]) + position - 1}" if start and position else f"{plain}:{residue}{position}"
            sites.append({"row": row, "protein": protein, "site": f"{protein}_{where}", "residue": residue})
    return pd.DataFrame(sites, columns=["row", "protein", "site", "residue"]), pd.DataFrame(peptides)


def from_sites(table, args):
    """One row per site, from a site table."""
    sites = pd.DataFrame({"row": range(len(table))})
    sites["protein"] = table[args.protein_column].values if args.protein_column in table.columns else ""
    label = table[args.site_column].astype(str) if args.site_column in table.columns else None
    if args.residue_column in table.columns:
        sites["residue"] = table[args.residue_column].astype(str).str.strip().values
    elif label is not None:
        found = label.str.extract(r".*?([A-Z])(\d+)[^A-Z]*$")[0]      # the letter before the last number: 'P1_S15' -> S
        if found.isna().all():
            sys.exit(f"Error: no residue letter could be read from '{args.site_column}' (first value: {label.iat[0]}). "
                     "Name the column of residues with --residue_column.")
        sites["residue"] = found.values
    else:
        sys.exit(f"Error: neither a residue column '{args.residue_column}' nor a site column '{args.site_column}' "
                 f"is in the table. It has: {', '.join(map(str, table.columns[:20]))}")
    if label is not None:
        sites["site"] = (sites["protein"].astype(str) + "_" + label.values).values
    elif args.position_column in table.columns:
        sites["site"] = sites["protein"].astype(str) + "_" + sites["residue"].astype(str) + table[args.position_column].astype(str).values
    else:
        sites["site"] = [f"row{n}" for n in range(len(table))]
    return sites


def main():
    parser = argparse.ArgumentParser(description="PTM site, peptide and protein counts and their distribution")
    parser.add_argument("--input", required=True, help="Site table or modified-peptide table")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--table_type", default="site", choices=["site", "peptide"])
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Intensity columns, one per sample")
    parser.add_argument("--protein_column", default="Protein")
    parser.add_argument("--site_column", default="Site", help="Site label such as S15 or P12345_S15 (site table)")
    parser.add_argument("--residue_column", default="Amino acid", help="Modified residue letter (site table)")
    parser.add_argument("--position_column", default="Position", help="Position in the protein (site table)")
    parser.add_argument("--modified_sequence_column", default="Modified sequence", help="Peptide table: sequence with bracketed modifications")
    parser.add_argument("--peptide_start_column", default="Start", help="Peptide table: position of the peptide's first residue in the protein")
    parser.add_argument("--modification", default="", help="Text that names the PTM inside the brackets; empty counts every modification")
    parser.add_argument("--modification2", default="", help="A second PTM, for co-modification on the same peptide")
    parser.add_argument("--localization_column", default="Localization prob")
    parser.add_argument("--class1_threshold", type=float, default=0.75)
    parser.add_argument("--class2_threshold", type=float, default=0.5)
    parser.add_argument("--class1_only", action="store_true", help="Count only class I sites")
    parser.add_argument("--multiplicity_column", default="", help="Number of modifications on the peptide (site table)")
    parser.add_argument("--plot_type", default="pie", choices=["pie", "bar"], help="How the residue distribution is drawn")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    samples = listed(args.sample_columns, table.columns)
    for s in samples:
        need(table, s, "a sample column")
    present = table[samples].apply(pd.to_numeric, errors="coerce").fillna(0) if samples else pd.DataFrame(index=table.index)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    wrote = []

    def write(frame, name):
        frame.to_csv(out / name, index=False)
        wrote.append(name)

    if args.table_type == "peptide":
        sites, peptides = from_peptides(table, args, samples)
    else:
        sites, peptides = from_sites(table, args), None
    if sites.empty:
        sys.exit("Error: the table has no rows." if args.table_type == "site" or table.empty else
                 f"Error: no modified site found. With --modification '{args.modification}' nothing in "
                 f"'{args.modified_sequence_column}' matched; its first value is {table[args.modified_sequence_column].iat[0]}")

    # Localisation classes, by the best probability seen for each site.
    if args.localization_column in table.columns:
        prob = pd.to_numeric(table[args.localization_column], errors="coerce")
        sites["probability"] = sites["row"].map(prob)
        best = sites.groupby("site")["probability"].max()
        classes = pd.cut(best, [-np.inf, args.class2_threshold, args.class1_threshold, np.inf], labels=["III", "II", "I"]).astype(object)
        classes[best == args.class2_threshold] = "II"          # pd.cut closes on the right: 0.5 itself is class II, 0.75 itself is class II
        counts = classes.value_counts().reindex(["I", "II", "III"], fill_value=0)
        frame = pd.DataFrame({"class": counts.index, "rule": [f"> {args.class1_threshold:g}", f"{args.class2_threshold:g} to {args.class1_threshold:g}",
                              f"< {args.class2_threshold:g}"], "n_sites": counts.values})
        frame["percent"] = 100 * frame["n_sites"] / max(frame["n_sites"].sum(), 1)
        write(frame, "localization_classes.csv")
        if args.class1_only:
            sites = sites[sites["site"].map(best) > args.class1_threshold]
            print(f"Kept {sites['site'].nunique()} class I sites (probability > {args.class1_threshold:g})")
            if sites.empty:
                sys.exit(f"Error: no site has a probability above {args.class1_threshold:g} in '{args.localization_column}'.")
    elif args.class1_only:
        sys.exit(f"Error: --class1_only needs the column '{args.localization_column}', which is not in the table.")

    # Counts per sample and overall. A site, peptide or protein counts in a sample when its value there is above 0.
    modified = peptides[peptides["n_mod"] > 0] if peptides is not None else None

    def count(rows, name):
        s = sites if rows is None else sites[sites["row"].isin(rows)]
        line = {"sample": name, "n_sites": s["site"].nunique(), "n_proteins": s["protein"].nunique()}
        if modified is not None:
            line["n_modified_peptides"] = (modified if rows is None else modified[modified["row"].isin(rows)])["peptide"].nunique()
        return line

    counts = pd.DataFrame([count(set(present.index[present[s] > 0]), s) for s in samples] + [count(None, "overall")])
    write(counts, "site_counts.csv")

    unique = sites.drop_duplicates("site")
    residues = unique["residue"].value_counts().rename_axis("residue").reset_index(name="n_sites")
    residues["percent"] = 100 * residues["n_sites"] / residues["n_sites"].sum()
    write(residues, "residue_distribution.csv")

    per_protein = unique.groupby("protein").size().sort_values(ascending=False).rename_axis("protein").reset_index(name="n_sites")
    write(per_protein, "sites_per_protein.csv")
    write(per_protein["n_sites"].value_counts().sort_index().rename_axis("n_sites").reset_index(name="n_proteins"),
          "sites_per_protein_distribution.csv")

    if modified is not None:
        number = modified.drop_duplicates("peptide")["n_mod"]
    elif args.multiplicity_column:
        need(table, args.multiplicity_column, "the number of modifications on the peptide")
        number = pd.to_numeric(table.loc[sites["row"], args.multiplicity_column], errors="coerce").dropna().astype(int)
    else:
        number = None
    if number is not None:
        frame = number.value_counts().sort_index().rename_axis("multiplicity").reset_index(name="n")
        frame["percent"] = 100 * frame["n"] / frame["n"].sum()
        write(frame, "multiplicity.csv")

    if peptides is not None:
        # Enrichment efficiency: the share of all peptides that carry the modification, by count and by intensity.
        is_mod = (peptides["n_mod"] > 0).values
        lines = []
        for s in samples:
            seen = (present[s] > 0).values
            total = present[s].sum()
            lines.append({"sample": s, "n_peptides": peptides["peptide"][seen].nunique(),
                          "n_modified_peptides": peptides["peptide"][seen & is_mod].nunique(),
                          "percent_by_intensity": 100 * present[s][is_mod].sum() / total if total else np.nan})
        lines.append({"sample": "overall", "n_peptides": peptides["peptide"].nunique(), "n_modified_peptides": peptides["peptide"][is_mod].nunique(),
                      "percent_by_intensity": 100 * present.values[is_mod].sum() / present.values.sum() if samples and present.values.sum() else np.nan})
        frame = pd.DataFrame(lines)
        frame.insert(3, "percent_by_count", 100 * frame["n_modified_peptides"] / frame["n_peptides"].replace(0, np.nan))
        write(frame, "enrichment_efficiency.csv")

        if args.modification2:
            one = peptides.drop_duplicates("peptide")
            a, b = one["n_mod"] > 0, one["n_mod2"] > 0
            square = [[int((a & b).sum()), int((a & ~b).sum())], [int((~a & b).sum()), int((~a & ~b).sum())]]
            odds, p = fisher_exact(square)
            write(pd.DataFrame([{"modification": args.modification, "modification2": args.modification2, "both": square[0][0],
                                 "only_modification": square[0][1], "only_modification2": square[1][0], "neither": square[1][1],
                                 "percent_of_modification_with_modification2": 100 * square[0][0] / max(int(a.sum()), 1),
                                 "odds_ratio": odds, "fisher_p_value": p}]), "co_modification.csv")
    elif args.modification2:
        print("Co-modification and enrichment efficiency need --table_type peptide: a site table does not list whole peptides.")

    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
    if samples:
        left.bar(counts["sample"][:-1], counts["n_sites"][:-1], color="#4878a8")
        left.set_ylabel("Sites")
        left.tick_params(axis="x", rotation=60)
    else:
        kinds = [c for c in counts.columns if c != "sample"]
        left.bar([c.replace("n_", "").replace("_", " ") for c in kinds], [counts[c].iat[-1] for c in kinds], color="#4878a8")
        left.set_ylabel("Count")
    left.set_title(args.title or "Identified sites")
    names = [f"{r} ({n}, {p:.1f}%)" for r, n, p in residues.itertuples(index=False)]
    if args.plot_type == "pie":
        right.pie(residues["n_sites"], labels=names, startangle=90, counterclock=False)
    else:
        right.bar(residues["residue"], residues["n_sites"], color="#c06030")
        right.set_ylabel("Sites")
    right.set_title("Sites by residue")
    fig.tight_layout()
    fig.savefig(out / "ptm_site_summary.png", dpi=200)
    wrote.append("ptm_site_summary.png")

    overall = counts.iloc[-1]
    print(f"{overall['n_sites']} sites on {overall['n_proteins']} proteins"
          + (f", {overall['n_modified_peptides']} modified peptides" if "n_modified_peptides" in counts else "")
          + "; by residue: " + ", ".join(f"{r} {n}" for r, n, _ in residues.itertuples(index=False)))
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
