#!/usr/bin/env python3
"""Sequence logos of aligned windows around a site, a comparison against a background, and motif counts.

Information content per position follows Schneider & Stephens 1990 (Nucleic Acids Res 18:6097),
as in WebLogo (Crooks et al. 2004): log2(alphabet size) - entropy - small-sample correction, with
each letter drawn at frequency x information. The comparison is in the manner of iceLogo
(Colaert et al. 2009, Nat Methods 6:786) and dagLogo: for each position and residue the difference
in percentage between the two sets, drawn only where a test finds it significant.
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
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from scipy import stats
from statsmodels.stats.multitest import multipletests

ALPHABETS = {"protein": "ACDEFGHIKLMNPQRSTVWY", "dna": "ACGT", "rna": "ACGU"}
COLOURS = {**dict.fromkeys("DE", "#cc0000"), **dict.fromkeys("KRH", "#0000cc"), **dict.fromkeys("QN", "#990099"),
           **dict.fromkeys("GSTYC", "#008800"), **dict.fromkeys("AVLIPWFM", "#222222")}
NUCLEOTIDE_COLOURS = {"A": "#008800", "C": "#0000cc", "G": "#e69f00", "T": "#cc0000", "U": "#cc0000"}
FONT = FontProperties(family="DejaVu Sans", weight="bold")


def read_table(path, header="infer"):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such file: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path, header=0 if header == "infer" else None)
    return pd.read_csv(path, sep="," if path.suffix.lower() == ".csv" else "\t", header=header)


def read_fasta(path):
    """Sequences by every name a table might use (the whole first word, the accession, the entry name),
    and the list of all sequences."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such FASTA file: {path}")
    sequences, entries, names, parts = {}, [], [], []
    def keep():
        if names:
            entries.append("".join(parts).upper())
            for name in names:
                sequences.setdefault(name, entries[-1])
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            keep()
            word = line[1:].split()[0] if line[1:].split() else ""
            names, parts = [word] + [p for p in word.split("|") if p], []
        else:
            parts.append(line.strip())
    keep()
    if not sequences:
        sys.exit(f"Error: {path.name} holds no FASTA entries (lines starting with '>').")
    return sequences, entries


def read_windows(path, column):
    """Aligned sequences from a table column, or from a file with one sequence per line."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such file: {path}")
    if path.suffix.lower() not in (".xlsx", ".xls"):
        lines = [x.strip() for x in path.read_text(encoding="utf-8", errors="replace").splitlines() if x.strip()]
        if any(x.startswith(">") for x in lines):                       # a FASTA of aligned windows
            return [x for x in lines if not x.startswith(">")]
    table = read_table(path)
    if column in table.columns:
        return [str(v).strip() for v in table[column].dropna()]
    if len(table.columns) == 1:                                         # a bare list: its first line is a sequence too
        return [str(v).strip() for v in read_table(path, header=None)[0].dropna()]
    sys.exit(f"Error: {path.name} has no column '{column}' with the sequence windows. "
             f"Its columns: {', '.join(map(str, table.columns[:15]))}")


def cut_windows(args, fasta):
    """Windows around each site of the input table, cut from the FASTA and padded with '_' at the protein ends."""
    table = read_table(args.input)
    for name, what in ((args.protein_column, "the protein identifier"), (args.position_column, "the site position")):
        if name not in table.columns:
            sys.exit(f"Error: {Path(args.input).name} has no column '{name}' for {what}. "
                     f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    flank = 7 if args.flank is None else args.flank
    windows, unknown, outside = [], 0, 0
    positions = pd.to_numeric(table[args.position_column].astype(str).str.split(";").str[0], errors="coerce")
    for protein, position in zip(table[args.protein_column].astype(str), positions):
        protein = protein.split(";")[0].strip()
        sequence = fasta.get(protein) or next((fasta[p] for p in protein.split("|") if p in fasta), None)
        if sequence is None:
            unknown += 1
            continue
        if pd.isna(position) or not 1 <= int(position) <= len(sequence):
            outside += 1
            continue
        at = int(position) - 1                                          # index of the residue named by the position
        start, end = {"residue": (at - flank, at + flank + 1), "bond_before": (at - flank, at + flank),
                      "bond_after": (at + 1 - flank, at + 1 + flank)}[args.site_type]
        padded = "_" * flank + sequence + "_" * (flank + 1)
        windows.append(padded[start + flank:end + flank])
    print(f"Cut {len(windows)} windows of {2 * flank + (args.site_type == 'residue')} residues from {Path(args.input_fasta).name} "
          f"({unknown} sites with a protein not in the FASTA, {outside} with a position outside the protein)")
    if not windows:
        sys.exit(f"Error: no site of {Path(args.input).name} was found in {Path(args.input_fasta).name}. Column '{args.protein_column}' "
                 f"holds for example '{table[args.protein_column].iloc[0]}'; the FASTA names look like '{next(iter(fasta))}'.")
    return windows


def aligned(windows, flank, what):
    windows = [w.upper() for w in windows if w and w.lower() != "nan"]
    if not windows:
        sys.exit(f"Error: no sequences in {what}.")
    lengths = pd.Series([len(w) for w in windows]).value_counts()
    if len(lengths) > 1:
        sys.exit(f"Error: the sequences in {what} are not all the same length, so they are not aligned windows. "
                 f"Lengths found: {', '.join(f'{n} ({c} sequences)' for n, c in lengths.items())}.")
    length = len(windows[0])
    if flank is not None and length > 2 * flank + length % 2:           # keep `flank` residues each side of the centre
        drop = (length - (2 * flank + length % 2)) // 2
        windows = [w[drop:length - drop] for w in windows]
    return windows


def position_labels(length):
    """-k..0..+k around a central residue; for an even length the centre is a bond: -k..-1, +1..+k."""
    half = length // 2
    return list(range(-half, half + 1)) if length % 2 else [p for p in range(-half, half + 1) if p != 0]


def counts(windows, alphabet):
    letters = np.array([list(w) for w in windows])
    return pd.DataFrame({a: (letters == a).sum(axis=0) for a in alphabet}, index=position_labels(letters.shape[1]))


def information(count):
    """Bits per position (Schneider & Stephens): log2(A) - entropy - (A - 1) / (2 ln2 n), not below zero."""
    n = count.sum(axis=1)
    freq = count.div(n.replace(0, np.nan), axis=0).fillna(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -(freq * np.log2(freq.where(freq > 0, 1))).sum(axis=1)
    size = count.shape[1]
    bits = (np.log2(size) - entropy - (size - 1) / (2 * np.log(2) * n.replace(0, np.nan))).clip(lower=0).fillna(0)
    return freq, bits


def draw_letter(ax, letter, x, bottom, height, colour, width=0.92):
    if height <= 0:
        return
    path = TextPath((0, 0), letter, size=1, prop=FONT)
    box = path.get_extents()
    shape = Affine2D().translate(-box.x0, -box.y0).scale(width / box.width, height / box.height).translate(x - width / 2, bottom)
    ax.add_patch(PathPatch(shape.transform_path(path), facecolor=colour, linewidth=0))


def draw_logo(heights, ylabel, title, path, colours):
    """A stack of letters per position: positive heights upward from zero, negative ones downward."""
    fig, ax = plt.subplots(figsize=(max(4, 0.5 * len(heights) + 1.5), 3.4))
    top = low = 0.0
    for x, (_, row) in enumerate(heights.iterrows()):
        up = 0.0
        for letter, h in row[row > 0].sort_values().items():
            draw_letter(ax, letter, x, up, h, colours.get(letter, "#555555"))
            up += h
        down = 0.0
        for letter, h in row[row < 0].sort_values(ascending=False).items():
            down += h
            draw_letter(ax, letter, x, down, -h, colours.get(letter, "#555555"))
        top, low = max(top, up), min(low, down)
    ax.set_xlim(-0.6, len(heights) - 0.4)
    ax.set_ylim((low * 1.05, top * 1.05) if top > low else (0, 1))
    ax.set_xticks(range(len(heights)), [f"{p:+d}" if p else "0" for p in heights.index])
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel("Position")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def difference_p(k1, n1, k2, n2, test):
    """p for a residue seen k1 times in n1 sequences against k2 in n2."""
    p1, p2 = k1 / n1, k2 / n2
    if test == "fisher":
        return stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1]
    if test == "z-test":                                                # iceLogo: the background frequency gives the spread
        spread = np.sqrt(p2 * (1 - p2) / n1)
        return float(p1 == p2) if spread == 0 else 2 * stats.norm.sf(abs(p1 - p2) / spread)
    if n1 < 2 or n2 < 2:
        return np.nan
    s1, s2 = np.sqrt(p1 * (1 - p1) * n1 / (n1 - 1)), np.sqrt(p2 * (1 - p2) * n2 / (n2 - 1))
    if s1 == 0 and s2 == 0:
        return float(p1 == p2)
    return stats.ttest_ind_from_stats(p1, s1, n1, p2, s2, n2, equal_var=False).pvalue   # Welch t on present/absent


def compare(fore, back, args):
    rows = []
    n1, n2 = fore.sum(axis=1), back.sum(axis=1)
    for position in fore.index:
        for residue in fore.columns:
            k1, k2 = int(fore.loc[position, residue]), int(back.loc[position, residue])
            if n1[position] == 0 or n2[position] == 0 or k1 + k2 == 0:
                continue
            pct1, pct2 = 100 * k1 / n1[position], 100 * k2 / n2[position]
            rows.append({"position": position, "residue": residue, "count": k1, "n": int(n1[position]), "percent": pct1,
                         "background_count": k2, "background_n": int(n2[position]), "background_percent": pct2,
                         "difference": pct1 - pct2, "p_value": difference_p(k1, int(n1[position]), k2, int(n2[position]), args.test)})
    table = pd.DataFrame(rows)
    table["adj_p_value"] = np.nan
    tested = table["p_value"].notna()
    table.loc[tested, "adj_p_value"] = multipletests(table.loc[tested, "p_value"], method="fdr_bh")[1]
    table["significant"] = (table["adj_p_value"] if args.adjust_p else table["p_value"]) <= args.p_threshold
    return table


def parse_motif(text, alphabet):
    """'S/T-P', '[ST]P', 'R-x-x-S/T*' -> (list of allowed-letter sets, index of the element at the centre).
    x is any residue; the element followed by * sits at the centre, the first element if none is marked."""
    compact = re.sub(r"[\s-]", "", text)
    tokens = re.findall(r"(\[[A-Za-z]+\]|[A-Za-z](?:/[A-Za-z])*)(\*?)", compact)
    if not tokens or "".join(a + b for a, b in tokens) != compact:
        sys.exit(f"Error: cannot read the motif '{text}'. Write one element per position, separated by '-': a residue, "
                 "alternatives as S/T or [ST], x for any residue, and * after the element at the centre (for example R-x-x-S/T*).")
    elements, centre = [], 0
    for n, (element, star) in enumerate(tokens):
        letters = set(re.sub(r"[\[\]/]", "", element))
        elements.append(set(alphabet) if letters & {"x", "X"} else {x.upper() for x in letters})
        if star:
            centre = n
    return elements, centre


def motif_hits(windows, elements, centre, text):
    length = len(windows[0])
    start = length // 2 - centre
    if start < 0 or start + len(elements) > length:
        sys.exit(f"Error: the motif '{text}' reaches beyond the windows, which have {length} positions "
                 f"({length // 2} before the centre).")
    return np.array([all(w[start + i] in allowed for i, allowed in enumerate(elements)) for w in windows])


def main():
    parser = argparse.ArgumentParser(description="Sequence logos, a comparison against a background and motif counts for aligned windows")
    parser.add_argument("--input", required=True, help="Table with a column of aligned windows, a list of sequences, or a table of sites (with --input_fasta)")
    parser.add_argument("--input_background", help="Background windows for the comparison, same length")
    parser.add_argument("--input_fasta", help="Protein FASTA to cut windows from, given protein and position columns")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--sequence_column", default="Sequence window", help="Column with the aligned windows")
    parser.add_argument("--background_column", help="Window column of the background table (default: as sequence_column)")
    parser.add_argument("--protein_column", default="Protein", help="Protein identifier, to cut windows from the FASTA")
    parser.add_argument("--position_column", default="Position", help="Position of the site in the protein, counted from 1")
    parser.add_argument("--site_type", default="residue", choices=["residue", "bond_before", "bond_after"])
    parser.add_argument("--flank", type=int, default=None, help="Residues each side of the centre (default 7 when cutting; given windows are trimmed to it)")
    parser.add_argument("--alphabet", default="protein", choices=["protein", "dna", "rna"])
    parser.add_argument("--deduplicate", action="store_true", help="Count each distinct window once")
    parser.add_argument("--test", default="fisher", choices=["fisher", "t-test", "z-test"])
    parser.add_argument("--p_threshold", type=float, default=0.05)
    parser.add_argument("--adjust_p", action="store_true", help="Apply the threshold to Benjamini-Hochberg adjusted p")
    parser.add_argument("--fasta_background", action="store_true", help="Compare against the residue composition of the FASTA")
    parser.add_argument("--motifs", nargs="+", help="Motif patterns to count, such as S/T-P or R-x-x-S/T*")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    alphabet = ALPHABETS[args.alphabet]
    colours = COLOURS if args.alphabet == "protein" else NUCLEOTIDE_COLOURS
    fasta, entries = read_fasta(args.input_fasta) if args.input_fasta else (None, [])
    if fasta and args.sequence_column not in read_table(args.input).columns:      # sites to cut, not ready-made windows
        windows = aligned(cut_windows(args, fasta), None, Path(args.input).name)
    else:
        windows = aligned(read_windows(args.input, args.sequence_column), args.flank, Path(args.input).name)
    read = len(windows)
    if args.deduplicate:
        windows = list(dict.fromkeys(windows))
    fore = counts(windows, alphabet)
    other = sum(len(w) for w in windows) - int(fore.values.sum())
    print(f"{Path(args.input).name}: {read} windows of {len(windows[0])} positions" + (f", {len(windows)} distinct" if args.deduplicate else "")
          + f"; {other} characters outside the {args.alphabet} alphabet (padding, X) not counted")
    if fore.values.sum() == 0:
        sys.exit(f"Error: no {args.alphabet} letters in the sequences of {Path(args.input).name}; the first is '{windows[0]}'.")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    freq, bits = information(fore)
    long = fore.rename_axis("position").reset_index().melt("position", var_name="residue", value_name="count")
    long["n"] = long["position"].map(fore.sum(axis=1))
    long["frequency"] = [freq.loc[p, r] for p, r in zip(long["position"], long["residue"])]
    long["information_bits"] = long["position"].map(bits)
    long["height_bits"] = long["frequency"] * long["information_bits"]
    long.sort_values(["position", "residue"]).to_csv(out / "position_frequencies.csv", index=False)
    title = args.title or f"{len(windows)} sequences"
    draw_logo(freq, "Frequency", title, out / "logo_frequency.png", colours)
    draw_logo(freq.mul(bits, axis=0), "Information (bits)", title, out / "logo_information.png", colours)
    written = ["position_frequencies.csv", "logo_frequency.png", "logo_information.png"]

    background = back = None
    if args.input_background:
        background = aligned(read_windows(args.input_background, args.background_column or args.sequence_column), args.flank, Path(args.input_background).name)
        if len(background[0]) != len(windows[0]):
            sys.exit(f"Error: the background windows have {len(background[0])} positions and the input windows {len(windows[0])}; "
                     "they must be the same length (use --flank to trim both).")
        if args.deduplicate:
            background = list(dict.fromkeys(background))
        back = counts(background, alphabet)
        print(f"{Path(args.input_background).name}: {len(background)} background windows")
    elif args.fasta_background:
        if not fasta:
            sys.exit("Error: --fasta_background needs --input_fasta.")
        letters = pd.Series(list("".join(entries))).value_counts()
        back = pd.DataFrame([[int(letters.get(a, 0)) for a in alphabet]] * len(fore), index=fore.index, columns=list(alphabet))
        print(f"Background: residue composition of {Path(args.input_fasta).name} ({int(back.iloc[0].sum())} residues), the same at every position")
    if back is not None:
        table = compare(fore, back, args)
        table.to_csv(out / "position_differences.csv", index=False)
        drawn = table[table["significant"]].pivot(index="position", columns="residue", values="difference").reindex(fore.index).fillna(0)
        which = "adjusted p" if args.adjust_p else "p"
        draw_logo(drawn, "Difference in % (input - background)", f"{title} vs background, {args.test} {which} <= {args.p_threshold:g}",
                  out / "logo_difference.png", colours)
        written += ["position_differences.csv", "logo_difference.png"]
        print(f"Compared {len(table)} position-residue pairs by {args.test}: {int(table['significant'].sum())} significant "
              f"({int((table['significant'] & (table['difference'] > 0)).sum())} over-represented)")

    listing = pd.DataFrame({"window": windows})
    motifs = [m.strip() for item in args.motifs or [] for m in item.split(",") if m.strip()]
    rows = []
    for text in motifs:
        elements, centre = parse_motif(text, alphabet)
        hits = motif_hits(windows, elements, centre, text)
        listing[f"motif_{text}"] = hits
        row = {"motif": text, "n_sequences": len(windows), "n_matching": int(hits.sum()), "fraction": hits.mean()}
        if background:
            behind = motif_hits(background, elements, centre, text)
            row.update({"background_n_sequences": len(background), "background_n_matching": int(behind.sum()), "background_fraction": behind.mean(),
                        "p_value": stats.fisher_exact([[hits.sum(), (~hits).sum()], [behind.sum(), (~behind).sum()]])[1]})
        rows.append(row)
        print(f"Motif {text}: {int(hits.sum())} of {len(windows)} sequences ({100 * hits.mean():.1f}%)")
    listing.to_csv(out / "windows.csv", index=False)
    written.append("windows.csv")
    if rows:
        pd.DataFrame(rows).to_csv(out / "motif_matches.csv", index=False)
        written.append("motif_matches.csv")
    print(f"Wrote to {out}: {', '.join(written)}")


if __name__ == "__main__":
    main()
