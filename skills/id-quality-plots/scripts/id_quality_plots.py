#!/usr/bin/env python3
"""Identification quality plots from a peptide or PSM table and/or a protein table.

Each panel is drawn only when the columns it needs are there; the rest are reported as skipped.

GRAVY is the mean Kyte-Doolittle hydropathy of the residues (Kyte & Doolittle 1982, J Mol Biol 157:105).
The isoelectric point is the pH at which the Henderson-Hasselbalch net charge is zero, with the
pK values of Bjellqvist et al. 1993 (Electrophoresis 14:1023): N-terminus 7.5, C-terminus 3.55,
K 10.0, R 12.0, H 5.98, D 4.05, E 4.45, C 9.0, Y 10.0. One pK per group: the residue-specific
terminal values that ExPASy Compute pI applies are not used.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cbook

BLUE, ORANGE, INK, GREY, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e7e7e7"
PALETTE = [BLUE, ORANGE, "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STEPS = ["#cce3fd", "#84b9f3", "#257de0", "#0e3d7e"]      # 0, 1, 2, 3+ missed cleavages, light to dark

PANELS = ["peptide_length", "missed_cleavages", "mass_error", "charge", "peptides_per_protein",
          "coverage", "molecular_weight", "cv", "gravy", "pi"]

# Column names the common programs use (FragPipe, MaxQuant, Proteome Discoverer, DIA-NN, Spectronaut), compared without case.
NAMES = {
    "sequence": ["Peptide", "Sequence", "Stripped.Sequence", "Stripped Sequence", "Peptide Sequence", "PeptideSequence",
                 "Base Sequence", "Annotated Sequence", "PEP.StrippedSequence", "Modified Peptide", "Modified sequence"],
    "protein": ["Protein", "Protein ID", "Proteins", "Leading razor protein", "Protein.Group", "Protein Group",
                "Master Protein Accessions", "Protein Accessions", "PG.ProteinGroups", "Accession"],
    "sample": ["Spectrum File", "Raw file", "Run", "File.Name", "File Name", "Experiment", "Sample", "R.FileName", "Spectrum File Name"],
    "missed_cleavage": ["Number of Missed Cleavages", "Missed cleavages", "Missed Cleavages", "# Missed Cleavages", "missed_cleavages"],
    "mass_error": ["Mass error [ppm]", "Precursor mass error [ppm]", "DeltaM [ppm]", "Delta Mass [ppm]", "Mass error (ppm)", "ppm",
                   "mass_error_ppm", "Mass error [Da]", "Delta Mass", "DeltaM [Da]", "Mass error"],
    "charge": ["Charge", "Precursor.Charge", "Precursor Charge", "z", "FG.Charge"],
    "peptide_count": ["Total Peptides", "Peptides", "# Peptides", "Number of Peptides", "Peptide count", "Combined Total Peptides",
                      "Razor + unique peptides", "Unique Peptides", "# Unique Peptides"],
    "coverage": ["Coverage", "Sequence coverage [%]", "Coverage [%]", "Sequence Coverage", "Protein Coverage", "Sequence Coverage [%]"],
    "mw": ["Mol. weight [kDa]", "MW [kDa]", "Molecular Weight", "Molecular weight", "Mol. weight", "MW", "Protein Mass", "Mass [kDa]"],
}

HYDROPATHY = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
              "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
PK_POSITIVE = {"K": 10.0, "R": 12.0, "H": 5.98}
PK_NEGATIVE = {"D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0}
PK_N_TERMINUS, PK_C_TERMINUS = 7.5, 3.55
CLEAVAGE = {"trypsin": r"[KR](?=[^P])", "trypsin_p": r"[KR](?=.)", "lysc": r"K(?=.)", "argc": r"R(?=.)"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t", low_memory=False)


def pieces(values):
    return [p.strip() for v in values or [] for p in str(v).split(",") if p.strip()]


def bare(sequence):
    """The amino acid letters of a peptide: 'n[42]PEPT[80]IDE', '_PEPM(ox)TIDE_', '[K].PEPTIDER.[S]' -> letters only."""
    return re.sub(r"[^A-Z]", "", re.sub(r"\[[^\]]*\]|\([^)]*\)", "", str(sequence)))


def gravy(sequence):
    return sum(HYDROPATHY[a] for a in sequence) / len(sequence)


def isoelectric_points(sequences):
    """pI of each sequence, by bisection on the net charge for all sequences at once."""
    count = {a: np.array([s.count(a) for s in sequences], float) for a in (*PK_POSITIVE, *PK_NEGATIVE)}

    def charge(ph):
        positive = 1 / (1 + 10 ** (ph - PK_N_TERMINUS)) + sum(count[a] / (1 + 10 ** (ph - pk)) for a, pk in PK_POSITIVE.items())
        negative = 1 / (1 + 10 ** (PK_C_TERMINUS - ph)) + sum(count[a] / (1 + 10 ** (pk - ph)) for a, pk in PK_NEGATIVE.items())
        return positive - negative

    low, high = np.zeros(len(sequences)), np.full(len(sequences), 14.0)
    for _ in range(40):      # 14 / 2^40: far finer than the pK values are known
        middle = (low + high) / 2
        above = charge(middle) > 0      # still positive: the pI is higher
        low, high = np.where(above, middle, low), np.where(above, high, middle)
    return (low + high) / 2


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c2c2c2")
    ax.tick_params(colors=GREY, labelsize=9)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def histogram(values, edges, x_label, y_label, out, name, note=""):
    """Histogram on fixed edges, saved with its bins. Values outside the edges are not counted and are said so."""
    counts = np.histogram(values, bins=edges)[0]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    style(ax)
    ax.bar(edges[:-1], counts, width=np.diff(edges), align="edge", color=BLUE, edgecolor="white", linewidth=0.4)
    ax.axvline(np.median(values), color=INK, linewidth=1, linestyle="--")
    ax.set_title(f"median {np.median(values):.3g}, n = {len(values)}{note}", fontsize=9, color=GREY, loc="right")
    ax.set_xlabel(x_label, color=GREY)
    ax.set_ylabel(y_label, color=GREY)
    save(fig, out, name)
    bins = pd.DataFrame({"bin_left": edges[:-1], "bin_right": edges[1:], "count": counts})
    bins.to_csv(out / f"{name}.csv", index=False)
    return bins


def bars(labels, counts, x_label, y_label, out, name):
    fig, ax = plt.subplots(figsize=(max(5.0, 0.36 * len(labels) + 1.5), 4.2))
    style(ax)
    ax.bar(range(len(labels)), counts, color=BLUE, width=0.8)
    ax.set_xticks(range(len(labels)), labels, fontsize=8)
    ax.set_xlabel(x_label, color=GREY)
    ax.set_ylabel(y_label, color=GREY)
    save(fig, out, name)


def main():
    parser = argparse.ArgumentParser(description="Identification quality plots from peptide/PSM and protein tables")
    parser.add_argument("--input", required=True, help="Peptide or PSM table (or the protein table, when that is all there is)")
    parser.add_argument("--input_protein", help="Protein table, when both are given")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--panels", nargs="+", help="Panels to draw (default: all that the columns allow)")
    parser.add_argument("--sequence_column")
    parser.add_argument("--protein_column")
    parser.add_argument("--sample_column")
    parser.add_argument("--missed_cleavage_column")
    parser.add_argument("--mass_error_column")
    parser.add_argument("--charge_column")
    parser.add_argument("--peptide_count_column")
    parser.add_argument("--coverage_column")
    parser.add_argument("--mw_column")
    parser.add_argument("--cleavage_rule", default="trypsin", choices=list(CLEAVAGE))
    parser.add_argument("--group_dict", help='JSON of group -> replicate sample columns, for the coefficient of variation')
    parser.add_argument("--cv_log2_input", action="store_true", help="The sample columns are log2 values: undo the log before the CV")
    parser.add_argument("--cv_min_values", type=int, default=2, help="Replicates with a value needed to give a CV")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns kept in the CV table, space-separated")
    args = parser.parse_args()

    tables = [(Path(args.input).name, read_table(args.input))]
    if args.input_protein:
        tables.append((Path(args.input_protein).name, read_table(args.input_protein)))
    for name, table in tables:
        print(f"{name}: {len(table)} rows, {len(table.columns)} columns")
    wanted = pieces(args.panels) or PANELS
    unknown = [p for p in wanted if p not in PANELS]
    if unknown:
        sys.exit(f"Error: no such panel: {', '.join(unknown)}. The panels are: {', '.join(PANELS)}")
    if args.cv_min_values < 2:
        sys.exit("Error: --cv_min_values must be 2 or more; one value has no spread.")

    def find(key, same_table_as=None):
        """(table, column) for a kind of column: the one named by its option, or the first known name found."""
        given = getattr(args, f"{key}_column")
        search = [t for _, t in tables if same_table_as is None or t is same_table_as]
        if key in ("peptide_count", "coverage", "mw"):
            search.reverse()      # protein-level columns: the protein table first
        if given:
            for table in search:
                if given in table.columns:
                    return table, given
            if same_table_as is not None:
                return None, None
            sys.exit(f"Error: --{key}_column '{given}' is in no table given. Columns: "
                     + " | ".join(", ".join(map(str, t.columns[:15])) for _, t in tables))
        for table in search:
            lower = {str(c).lower(): c for c in reversed(table.columns)}
            for candidate in NAMES[key]:
                if candidate.lower() in lower:
                    return table, lower[candidate.lower()]
        return None, None

    def looked_for(key):
        return f"no {key.replace('_', ' ')} column (looked for: {', '.join(NAMES[key][:5])}, ...; name it with --{key}_column)"

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    # One row per peptide sequence (and sample), the base of the sequence panels.
    peptide_table, sequence_column = find("sequence")
    peptides = sample_column = None
    if sequence_column:
        _, sample_column = find("sample", peptide_table)
        peptides = pd.DataFrame({"sequence": peptide_table[sequence_column].map(bare)})
        peptides["sample"] = peptide_table[sample_column].astype(str) if sample_column else "all"
        peptides = peptides[peptides["sequence"].str.len() > 0]
        unique = pd.DataFrame({"sequence": peptides["sequence"].drop_duplicates()})
        unique["length"] = unique["sequence"].str.len()
        unique["missed_cleavages"] = unique["sequence"].map(lambda s: len(re.findall(CLEAVAGE[args.cleavage_rule], s)))
        standard = unique["sequence"].map(lambda s: set(s) <= set(HYDROPATHY))
        unique["gravy"] = unique["sequence"].where(standard).map(gravy, na_action="ignore")
        unique["pi"] = np.nan
        unique.loc[standard, "pi"] = isoelectric_points(list(unique.loc[standard, "sequence"]))
        unique.to_csv(out / "peptide_properties.csv", index=False)
        odd = int((~standard).sum())
        print(f"Sequences from '{sequence_column}': {len(peptides)} rows, {len(unique)} different peptides"
              + (f"; {odd} hold letters other than the 20 amino acids and get no GRAVY or pI" if odd else ""))

    def peptide_length():
        if peptides is None:
            return looked_for("sequence")
        counts = unique["length"].value_counts().sort_index()
        counts = counts.reindex(range(counts.index.min(), counts.index.max() + 1), fill_value=0)
        bars(list(counts.index), counts.to_numpy(), "peptide length (residues)", "different peptides", out, "peptide_length")
        result = pd.DataFrame({"length": counts.index, "n_peptides": counts.to_numpy(), "percent": (100 * counts / counts.sum()).round(2).to_numpy()})
        return result, f"{len(unique)} peptides, median length {int(unique['length'].median())}"

    def missed_cleavages():
        table, column = find("missed_cleavage")
        if column:
            frame = pd.DataFrame({"missed": pd.to_numeric(table[column], errors="coerce")})
            _, sample = find("sample", table)
            frame["sample"] = table[sample].astype(str) if sample else "all"
            _, seq = find("sequence", table)
            if seq:      # a peptide seen in many spectra of a sample counts once
                frame = frame[~pd.DataFrame({"s": frame["sample"], "q": table[seq]}).duplicated()]
            frame = frame.dropna().copy()
            how = f"column '{column}'"
        elif peptides is not None:
            frame = peptides.drop_duplicates().merge(unique[["sequence", "missed_cleavages"]], on="sequence")
            frame = frame.rename(columns={"missed_cleavages": "missed"})
            how = f"counted from the sequences, rule {args.cleavage_rule}"
        else:
            return looked_for("missed_cleavage") + ", and no sequence column to count them from"
        if frame.empty:
            return "no rows with a missed cleavage number"
        frame["class"] = np.where(frame["missed"] >= 3, "3+", frame["missed"].astype(int).astype(str))
        counts = frame.groupby(["sample", "class"], sort=False).size().unstack(fill_value=0)
        counts = counts.reindex(columns=["0", "1", "2", "3+"], fill_value=0).sort_index()
        share = 100 * counts.div(counts.sum(axis=1), axis=0)
        fig, ax = plt.subplots(figsize=(6.6, max(2.2, 0.34 * len(counts) + 1.4)))
        style(ax)
        ax.grid(False)
        left = np.zeros(len(share))
        y = np.arange(len(share))[::-1]
        for label, colour in zip(share.columns, STEPS):
            ax.barh(y, share[label], left=left, color=colour, edgecolor="white", linewidth=1, label=label, height=0.7)
            left += share[label].to_numpy()
        for yi, zero in zip(y, share["0"]):
            ax.text(1, yi, f"{zero:.1f}%", va="center", fontsize=8, color=INK)
        ax.set_yticks(y, share.index, fontsize=8)
        ax.set_xlim(0, 100)
        ax.set_xlabel("percent of peptides", color=GREY)
        ax.legend(title="missed cleavages", ncols=4, fontsize=8, title_fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(0, 1))
        save(fig, out, "missed_cleavages")
        result = counts.stack().rename("n_peptides").reset_index().rename(columns={"class": "missed_cleavages"})
        result["percent"] = share.stack().round(2).to_numpy()
        return result, f"{how}; {100 * counts['0'].sum() / counts.to_numpy().sum():.1f}% of peptides fully cleaved"

    def mass_error():
        table, column = find("mass_error")
        if not column:
            return looked_for("mass_error")
        values = pd.to_numeric(table[column], errors="coerce").dropna().to_numpy()
        if len(values) == 0:
            return f"column '{column}' holds no numbers"
        low, high = np.percentile(values, [0.5, 99.5])      # the plot covers the middle 99%: a few wild values would flatten it
        if high <= low:
            low, high = values.min() - 0.5, values.max() + 0.5
        outside = int(((values < low) | (values > high)).sum())
        result = histogram(values, np.linspace(low, high, 61), column, "rows", out, "mass_error",
                           f", {outside} outside the range shown" if outside else "")
        return result, f"column '{column}': median {np.median(values):.4g}, mean {values.mean():.4g}, SD {values.std(ddof=1) if len(values) > 1 else 0:.4g}"

    def charge():
        table, column = find("charge")
        if not column:
            return looked_for("charge")
        counts = pd.to_numeric(table[column], errors="coerce").dropna().astype(int).value_counts().sort_index()
        if counts.empty:
            return f"column '{column}' holds no numbers"
        bars([f"{z}+" for z in counts.index], counts.to_numpy(), "charge state", "rows", out, "charge")
        result = pd.DataFrame({"charge": counts.index, "n_rows": counts.to_numpy(), "percent": (100 * counts / counts.sum()).round(2).to_numpy()})
        return result, f"column '{column}': most common {counts.idxmax()}+"

    def peptides_per_protein():
        table, column = find("peptide_count")
        if column:
            per_protein = pd.to_numeric(table[column], errors="coerce").dropna()
            how = f"column '{column}'"
        else:
            _, protein = find("protein", peptide_table) if peptides is not None else (None, None)
            if not protein:
                return looked_for("peptide_count") + "; or a sequence column and a protein column in one table to count them"
            pairs = pd.DataFrame({"protein": peptide_table[protein], "sequence": peptide_table[sequence_column].map(bare)}).dropna()
            per_protein = pairs.drop_duplicates().groupby("protein").size()
            how = f"different sequences per '{protein}'"
        per_protein = per_protein[per_protein > 0].astype(int)
        if per_protein.empty:
            return "no protein has a peptide count above zero"
        top = 20
        counts = per_protein.clip(upper=top + 1).value_counts().reindex(range(1, top + 2), fill_value=0)
        labels = [str(n) for n in range(1, top + 1)] + [f">{top}"]
        cumulative = 100 * counts.cumsum() / counts.sum()
        # Two panels sharing the x axis, not two scales on one panel.
        fig, (ax, below) = plt.subplots(2, 1, figsize=(7.0, 5.6), sharex=True, height_ratios=[3, 2])
        style(ax)
        style(below)
        ax.bar(range(len(labels)), counts, color=BLUE, width=0.8)
        ax.set_ylabel("proteins", color=GREY)
        below.plot(range(len(labels)), cumulative, color=BLUE, linewidth=2, marker="o", markersize=4)
        below.set_ylim(0, 105)
        below.set_ylabel("cumulative % of proteins", color=GREY)
        below.set_xticks(range(len(labels)), labels, fontsize=8)
        below.set_xlabel("peptides per protein", color=GREY)
        save(fig, out, "peptides_per_protein")
        result = pd.DataFrame({"peptides": labels, "n_proteins": counts.to_numpy(), "percent": (100 * counts / counts.sum()).round(2).to_numpy(),
                               "cumulative_percent": cumulative.round(2).to_numpy()})
        return result, f"{how}; {len(per_protein)} proteins, median {per_protein.median():g}, {100 * (per_protein == 1).mean():.1f}% with one peptide"

    def coverage():
        table, column = find("coverage")
        if not column:
            return looked_for("coverage")
        values = pd.to_numeric(table[column], errors="coerce").dropna().to_numpy()
        if len(values) == 0:
            return f"column '{column}' holds no numbers"
        note = ""
        if values.max() <= 1:
            values, note = values * 100, "; values were fractions and are shown as percent"
        result = histogram(values, np.arange(0, 105, 5.0), "sequence coverage (%)", "proteins", out, "coverage")
        return result, f"column '{column}': median {np.median(values):.1f}%{note}"

    def molecular_weight():
        table, column = find("mw")
        if not column:
            return looked_for("mw")
        values = pd.to_numeric(table[column], errors="coerce").dropna().to_numpy()
        values = values[values > 0]
        if len(values) == 0:
            return f"column '{column}' holds no numbers above zero"
        note = ""
        if np.median(values) > 1000:
            values, note = values / 1000, "; values were in Da and are shown in kDa"
        edges = np.append(np.arange(0, 210, 10.0), np.inf)
        counts = np.histogram(values, bins=edges)[0]
        labels = [f"{int(a)}-{int(b)}" for a, b in zip(edges[:-2], edges[1:-1])] + [">=200"]
        fig, ax = plt.subplots(figsize=(7.4, 4.2))
        style(ax)
        ax.bar(range(len(labels)), counts, color=BLUE, width=0.85)
        ax.set_xticks(range(len(labels)), labels, fontsize=8, rotation=60, ha="right")
        ax.set_xlabel("molecular weight (kDa)", color=GREY)
        ax.set_ylabel("proteins", color=GREY)
        ax.set_title(f"median {np.median(values):.3g} kDa, n = {len(values)}", fontsize=9, color=GREY, loc="right")
        save(fig, out, "molecular_weight")
        result = pd.DataFrame({"kDa": labels, "n_proteins": counts, "percent": (100 * counts / counts.sum()).round(2)})
        return result, f"column '{column}': median {np.median(values):.1f} kDa{note}"

    def cv():
        if not args.group_dict:
            return "no --group_dict naming the replicate columns of each group"
        try:
            groups = {str(g): pieces(s if isinstance(s, list) else [s]) for g, s in json.loads(args.group_dict).items()}
        except (ValueError, AttributeError) as e:
            sys.exit(f"Error: --group_dict is not JSON of group -> list of sample columns ({e}).")
        samples = [s for g in groups.values() for s in g]
        table = next((t for _, t in reversed(tables) if all(s in t.columns for s in samples)), None)
        if table is None:
            absent = [s for s in samples if not any(s in t.columns for _, t in tables)]
            return f"the sample columns of --group_dict are not all in one table (not found: {', '.join(absent) or 'spread over both tables'})"
        ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
        result, rows, boxes = table[ids].copy(), [], []
        for group, columns in groups.items():
            values = table[columns].apply(pd.to_numeric, errors="coerce")
            values = 2 ** values if args.cv_log2_input else values.where(values > 0)      # a zero intensity is a missing value
            enough = values.notna().sum(axis=1) >= args.cv_min_values
            percent = (100 * values.std(axis=1, ddof=1) / values.mean(axis=1)).where(enough)
            result[f"CV_{group}"] = percent
            found = percent.dropna().to_numpy()
            if len(found):
                boxes.append((group, found))
                rows.append({"group": group, "n_replicates": len(columns), "n_with_cv": len(found), "median_cv_percent": np.median(found),
                             "mean_cv_percent": found.mean(), "percent_below_20": 100 * (found < 20).mean()})
        if not boxes:
            return f"no row has {args.cv_min_values} or more values in the replicates of any group"
        fig, ax = plt.subplots(figsize=(max(4.2, 1.1 * len(boxes) + 2), 4.4))
        style(ax)
        drawn = ax.bxp(cbook.boxplot_stats([v for _, v in boxes], labels=[g for g, _ in boxes]), patch_artist=True, showfliers=False,
                       medianprops={"color": INK}, boxprops={"linewidth": 0})
        for n, (patch, (_, values)) in enumerate(zip(drawn["boxes"], boxes)):
            patch.set_facecolor(PALETTE[n] if len(boxes) <= len(PALETTE) else BLUE)
            ax.text(n + 1.3, np.median(values), f"{np.median(values):.1f}%", ha="left", va="center", fontsize=8, color=INK)
        ax.set_ylabel("coefficient of variation (%)", color=GREY)
        ax.set_ylim(bottom=0)
        save(fig, out, "cv")
        pd.DataFrame(rows).to_csv(out / "cv_summary.csv", index=False)
        return result, "; ".join(f"{r['group']}: median {r['median_cv_percent']:.1f}% (n = {r['n_with_cv']})" for r in rows)

    def property_panel(column, edges, label):
        if peptides is None:
            return looked_for("sequence")
        values = unique[column].dropna().to_numpy()
        if len(values) == 0:
            return "no sequence is made of the 20 amino acid letters only"
        return histogram(values, edges, label, "different peptides", out, column), f"{len(values)} sequences, median {np.median(values):.2f}"

    draw = {"peptide_length": peptide_length, "missed_cleavages": missed_cleavages, "mass_error": mass_error, "charge": charge,
            "peptides_per_protein": peptides_per_protein, "coverage": coverage, "molecular_weight": molecular_weight, "cv": cv,
            "gravy": lambda: property_panel("gravy", np.arange(-4.5, 4.75, 0.25), "GRAVY (mean Kyte-Doolittle hydropathy)"),
            "pi": lambda: property_panel("pi", np.arange(0, 14.25, 0.25), "isoelectric point (pH)")}
    report = []
    for panel in wanted:
        made = draw[panel]()
        if isinstance(made, str):
            report.append({"panel": panel, "status": "skipped", "detail": made})
            print(f"skipped  {panel}: {made}")
            continue
        result, detail = made
        if panel not in ("mass_error", "coverage", "gravy", "pi"):      # the histogram panels have written their bins
            result.to_csv(out / f"{panel}.csv", index=False)
        report.append({"panel": panel, "status": "drawn", "detail": detail})
        print(f"drawn    {panel}: {detail}")
    pd.DataFrame(report).to_csv(out / "panels_report.csv", index=False)
    drawn = [r["panel"] for r in report if r["status"] == "drawn"]
    if not drawn:
        sys.exit("Error: no panel could be drawn from the columns of the table(s) given: "
                 + " | ".join(", ".join(map(str, t.columns[:15])) for _, t in tables) + ". See the reasons above.")
    print(f"Wrote {len(drawn)} panels (a .png and a .csv each) and panels_report.csv")


if __name__ == "__main__":
    main()
