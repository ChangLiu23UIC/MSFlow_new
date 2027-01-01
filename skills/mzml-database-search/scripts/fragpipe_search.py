#!/usr/bin/env python3
"""Database search with FragPipe (MSFragger, MSBooster, Percolator, ProteinProphet, and
IonQuant or TMT-Integrator for quantification), run without its window.

The step's settings are written into a copy of one of FragPipe's own workflow files, so
everything the step does not set keeps FragPipe's default for that kind of experiment.

Where the programs are comes from tools.yaml, as MSFLOW_TOOL_FRAGPIPE and friends.

Two optional files next to the spectra say which file is which sample:
  samples.tsv        file <tab> experiment <tab> replicate   (one line per spectrum file)
  *annotation.txt    channel <space> sample                  (isobaric labels, one line per channel)
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

SPECTRA = (".mzml", ".raw", ".d", ".mgf")
DECOY_TAGS = ("rev_", "DECOY_", "REV_", "decoy_", "XXX_", "##")

# quantification -> (FragPipe workflow, channel set, label mass in that workflow, label mass wanted)
KINDS = {
    "none": ("Basic-Search", None, None, None),
    "lfq": ("LFQ-MBR", None, None, None),
    "tmt6": ("TMT10", "TMT-6", None, None),
    "tmt10": ("TMT10", "TMT-10", None, None),
    "tmt11": ("TMT10", "TMT-11", None, None),
    "tmt16": ("TMT16", "TMT-16", None, None),
    "tmt18": ("TMT16", "TMT-18", None, None),
    "itraq4": ("iTRAQ4", "iTRAQ-4", None, None),
    "itraq8": ("iTRAQ4", "iTRAQ-8", "144.10207", "304.20536"),
}
CHANNELS = {
    "TMT-6": "126 127N 128C 129N 130C 131N",
    "TMT-10": "126 127N 127C 128N 128C 129N 129C 130N 130C 131N",
    "TMT-11": "126 127N 127C 128N 128C 129N 129C 130N 130C 131N 131C",
    "TMT-16": "126 127N 127C 128N 128C 129N 129C 130N 130C 131N 131C 132N 132C 133N 133C 134N",
    "TMT-18": "126 127N 127C 128N 128C 129N 129C 130N 130C 131N 131C 132N 132C 133N 133C 134N 134C 135N",
    "iTRAQ-4": "114 115 116 117",
    "iTRAQ-8": "113 114 115 116 117 118 119 121",
}
LABEL_MASSES = {"229.16293", "304.20715", "144.10207", "304.20536"}

# enzyme -> (MSFragger name, cuts after, but not before, cut side, enzymatic ends)
ENZYMES = {
    "trypsin": ("stricttrypsin", "KR", "", "C", 2),
    "trypsin/p": ("stricttrypsin", "KR", "", "C", 2),
    "stricttrypsin": ("stricttrypsin", "KR", "", "C", 2),
    "trypsin-no-p": ("trypsin", "KR", "P", "C", 2),
    "lysc": ("lysc", "K", "P", "C", 2),
    "lys-c": ("lysc", "K", "P", "C", 2),
    "lysn": ("lysn", "K", "", "N", 2),
    "argc": ("argc", "R", "P", "C", 2),
    "arg-c": ("argc", "R", "P", "C", 2),
    "gluc": ("gluc", "DE", "P", "C", 2),
    "glu-c": ("gluc", "DE", "P", "C", 2),
    "aspn": ("aspn", "DE", "", "N", 2),
    "asp-n": ("aspn", "DE", "", "N", 2),
    "chymotrypsin": ("chymotrypsin", "FLWY", "P", "C", 2),
    "none": ("nonspecific", "@", "", "C", 0),
    "nonspecific": ("nonspecific", "@", "", "C", 0),
    "unspecific": ("nonspecific", "@", "", "C", 0),
}

# modification name (lower case, no spaces) -> mass
MASSES = {
    "carbamidomethyl": 57.02146, "carbamidomethylation": 57.02146, "iodoacetamide": 57.02146,
    "oxidation": 15.9949, "acetyl": 42.0106, "acetylation": 42.0106,
    "phospho": 79.96633, "phosphorylation": 79.96633,
    "deamidated": 0.98402, "deamidation": 0.98402,
    "methyl": 14.01565, "dimethyl": 28.0313, "trimethyl": 42.04695,
    "glygly": 114.04293, "gg": 114.04293, "digly": 114.04293, "ubiquitin": 114.04293, "ubiquitination": 114.04293, "ubiquitylation": 114.04293,
    "carbamyl": 43.00581, "carbamylation": 43.00581, "nem": 125.04768, "n-ethylmaleimide": 125.04768,
    "propionamide": 71.03711, "methylthio": 45.98772, "mmts": 45.98772,
    "tmt": 229.16293, "tmt6plex": 229.16293, "tmt10plex": 229.16293, "tmt11plex": 229.16293, "tmt6": 229.16293,
    "tmt10": 229.16293, "tmt11": 229.16293, "tmtpro": 304.20715, "tmt16plex": 304.20715, "tmt18plex": 304.20715,
    "tmt16": 304.20715, "tmt18": 304.20715, "itraq": 144.10207, "itraq4plex": 144.10207, "itraq8plex": 304.20536,
    "silac-k8": 8.014199, "silac-r10": 10.008269, "label:13c(6)15n(2)": 8.014199, "label:13c(6)15n(4)": 10.008269,
    "gln->pyro-glu": -17.0265, "glu->pyro-glu": -18.0106, "pyro-glu": -17.0265,
    "hydroxylation": 15.9949, "citrullination": 0.98402,
    "succinyl": 100.016044, "succinylation": 100.016044, "malonyl": 86.000394, "malonylation": 86.000394,
    "lactyl": 72.021129, "lactylation": 72.021129, "hexnac": 203.079373, "o-glcnac": 203.079373,
    "biotin": 226.077598, "biotinylation": 226.077598,
}
RESIDUES = {"G": "glycine", "A": "alanine", "S": "serine", "P": "proline", "V": "valine", "T": "threonine",
            "C": "cysteine", "L": "leucine", "I": "isoleucine", "N": "asparagine", "D": "aspartic acid",
            "Q": "glutamine", "K": "lysine", "E": "glutamic acid", "M": "methionine", "H": "histidine",
            "F": "phenylalanine", "R": "arginine", "Y": "tyrosine", "W": "tryptophan"}


def fail(message):
    print("Error: " + message)
    sys.exit(1)


def number(text, what):
    found = re.search(r"-?\d+(\.\d+)?", str(text))
    if not found:
        fail(f"{what} should be a number, but is '{text}'.")
    return float(found.group())


def tolerance(text, what, da_below):
    """(value, unit code) with 1 = ppm and 0 = Da. A value with no unit is Da if below `da_below`."""
    value = abs(number(text, what))
    lowered = str(text).lower()
    if "ppm" in lowered:
        return value, 1
    if "da" in lowered or "th" in lowered or "mmu" in lowered:
        return (value / 1000 if "mda" in lowered or "mmu" in lowered else value), 0
    return value, (0 if value < da_below else 1)


def parse_mods(text):
    """'Oxidation (M), Acetyl (Protein N-term)' -> [(mass, site text, name)]. Unknown ones are reported."""
    mods, unknown = [], []
    for piece in re.split(r"[,;](?![^()]*\))", text or ""):
        piece = piece.strip()
        if not piece or piece.lower() in ("none", "no", "n/a", "-"):
            continue
        found = re.fullmatch(r"(.+?)\s*[(\[]\s*(.+?)\s*[)\]]", piece)
        name, site = (found.group(1), found.group(2)) if found else (piece, "")
        key = re.sub(r"\s+", "", name.lower())
        mass = MASSES.get(key)
        if mass is None and re.fullmatch(r"[+-]?\d+\.\d+", key):
            mass = float(key)
        if mass is None or not site:
            unknown.append(piece)
            continue
        mods.append((mass, site, name))
    return mods, unknown


def site_code(site, variable):
    """A site as MSFragger writes it. Returns (code, residues) where one of the two is set."""
    s = site.lower().replace(" ", "").replace("-", "")
    protein = "protein" in s or "prot" in s
    if "nterm" in s:
        rest = re.sub(r"protein|prot|peptide|any|nterm", "", s).upper()
        if rest and not protein and all(ch in RESIDUES for ch in rest):
            return "n" + rest, ""           # 'N-term Q': a peptide N-terminus that is this residue
        return ("[^" if protein else "n^"), ""
    if "cterm" in s:
        return ("]^" if protein else "c^"), ""
    residues = "".join(ch for ch in site.upper() if ch in RESIDUES)
    return "", residues


def set_mods(settings, fixed, variable, label_mass, notes):
    """Rewrite the two modification tables. Label entries from FragPipe's workflow are kept."""
    if fixed is not None:
        entries = [e.strip() for e in settings["msfragger.table.fix-mods"].split(";")]
        masses = {}
        for entry in entries:
            mass, name = entry.split(",")[:2]
            masses[name.strip()] = mass if mass in LABEL_MASSES else "0.0"
        for mass, site, name in fixed:
            code, residues = site_code(site, False)
            targets = ([{"n^": "N-Term Peptide", "c^": "C-Term Peptide", "[^": "N-Term Protein", "]^": "C-Term Protein"}[code]]
                       if code else [f"{r} ({RESIDUES[r]})" for r in residues])
            for target in targets:
                if target in masses:
                    if masses[target] == "0.0":      # a label already there stays
                        masses[target] = str(mass)
        settings["msfragger.table.fix-mods"] = "; ".join(
            f"{masses[e.split(',')[1].strip()]},{e.split(',')[1]},true,-1" for e in entries)
    if variable is not None:
        old = [e.strip().split(",") for e in settings["msfragger.table.var-mods"].split(";")]
        rows = [e for e in old if e[0] in LABEL_MASSES and e[2] == "true"]
        fixed_label_on_nterm = any(m in (229.16293, 304.20715, 144.10207, 304.20536) and site_code(s, False)[0] == "n^"
                                   for m, s, _ in (fixed or []))
        if fixed_label_on_nterm:   # the paper fixes the label on the peptide N-term: not also a variable one
            rows = [e for e in rows if e[1] != "n^"]
        for mass, site, name in variable:
            code, residues = site_code(site, True)
            where = code or residues
            if not where or any(abs(float(e[0]) - mass) < 1e-4 and e[1] == where for e in rows):
                continue
            rows.append([str(mass), where, "true", "1" if code else "3"])
        if len(rows) > 16:
            notes.append(f"Only the first 16 variable modifications are used; {len(rows) - 16} were left out.")
            rows = rows[:16]
        rows += [["0.0", f"site_{n:02d}", "false", "1"] for n in range(len(rows) + 1, 17)]
        settings["msfragger.table.var-mods"] = "; ".join(",".join(r) for r in rows)


def read_workflow(path):
    """A FragPipe workflow file as {key: value}, keeping the order. Values stay as written."""
    settings = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#") and "=" in line:
            key, value = line.split("=", 1)
            settings[key] = value
    return settings


def spectra_in(path):
    path = Path(path)
    if path.is_file():
        return [path] if path.suffix.lower() in SPECTRA else []
    found = sorted(p for p in path.rglob("*") if p.suffix.lower() in SPECTRA and "_fragpipe" not in p.parts
                   and not p.stem.endswith(("_uncalibrated", "_calibrated")))    # MSFragger's own copies from an earlier run
    mzml = [p for p in found if p.suffix.lower() == ".mzml"]
    return mzml or found          # converted files win over the raw ones beside them


def decoy_tag(fasta):
    """The decoy prefix the database uses, or None if it has no decoys."""
    counts, total = {}, 0
    with open(fasta, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                total += 1
                for tag in DECOY_TAGS:
                    if line[1:].startswith(tag):
                        counts[tag] = counts.get(tag, 0) + 1
    if not total:
        fail(f"{fasta} has no protein entries.")
    tag = max(counts, key=counts.get) if counts else None
    return (tag if tag and counts[tag] >= 0.2 * total else None), total


def add_decoys(fasta, out):
    """Write the database again with each protein reversed and marked rev_."""
    with open(fasta, encoding="utf-8", errors="replace") as src, open(out, "w", encoding="utf-8") as dst:
        header, seq, entries = None, [], []
        for line in list(src) + [">"]:
            if line.startswith(">"):
                if header:
                    entries.append((header, "".join(seq)))
                header, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
        for header, sequence in entries:
            dst.write(f">{header}\n{sequence}\n")
        for header, sequence in entries:
            dst.write(f">rev_{header}\n{sequence[::-1]}\n")


def samples(files, kind):
    """(experiment, replicate) for each file: from samples.tsv beside them, or a default."""
    table = {}
    for folder in {f.parent for f in files}:
        listed = folder / "samples.tsv"
        if listed.is_file():
            for row in csv.reader(listed.open(encoding="utf-8-sig"), delimiter="\t"):
                if len(row) >= 2 and row[0].strip().lower() not in ("file", "filename", "file name"):
                    table[Path(row[0].strip()).stem.lower()] = (row[1].strip(), row[2].strip() if len(row) > 2 else "")
    out = []
    for f in files:
        if f.stem.lower() in table:
            out.append(table[f.stem.lower()])
        elif kind in ("lfq", "dia"):   # each file is a sample of its own unless samples.tsv says otherwise
            out.append((re.sub(r"[^A-Za-z0-9_]+", "_", f.stem), ""))
        elif kind == "none":
            out.append(("", ""))
        else:
            out.append(("plex1", ""))
    return out, bool(table)


def write_annotations(files, channel_set, notes):
    """Isobaric labels need a channel-to-sample file beside the spectra. Write a plain one if none is there."""
    for folder in sorted({f.parent for f in files}):
        if list(folder.glob("*annotation.txt")):
            notes.append(f"Channel names were read from {next(folder.glob('*annotation.txt')).name}.")
            continue
        lines = [f"{c} channel_{c}" for c in CHANNELS[channel_set].split()]
        (folder / "msflow_annotation.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        notes.append("No annotation file was beside the spectra, so each channel is named after itself "
                     f"(channel_{CHANNELS[channel_set].split()[0]}, ...). To name the samples, put a file ending annotation.txt beside the spectra.")


def table(path):
    with open(path, encoding="utf-8", errors="replace", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    return (rows[0], rows[1:]) if rows else ([], [])


def gather(work, out, kind, notes):
    """Copy the result tables to the step's folder and write the protein matrix. Returns counts."""
    counts = {}
    for name, target in (("psm.tsv", "psm_search_results.tsv"), ("peptide.tsv", "peptides.tsv"), ("protein.tsv", "proteins.tsv")):
        found = sorted(work.rglob(name))
        if not found:
            continue
        # A peptide or protein seen in several samples has a row in each sample's table: count it once.
        header, total, key, seen = None, 0, None, set()
        with open(out / target, "w", encoding="utf-8", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t")
            for path in found:
                head, rows = table(path)
                several = len(found) > 1
                if header is None:
                    header = head
                    writer.writerow((["Experiment"] if several else []) + head)
                    if name != "psm.tsv":
                        key = next((head.index(h) for h in ("Peptide", "Protein ID", "Protein") if h in head), None)
                if head != header:
                    continue
                for row in rows:
                    writer.writerow(([path.parent.name] if several else []) + row)
                    if key is not None and len(row) > key:
                        seen.add(row[key])
                total += len(rows)
        counts[name.split(".")[0]] = total if key is None else len(seen)

    matrix = out / "protein_matrix.csv"
    tmt = next(iter(sorted(work.rglob("abundance_protein_MD.tsv"))), None) or next(iter(sorted(work.rglob("abundance_protein_*.tsv"))), None)
    combined = work / "combined_protein.tsv"
    diann = next(iter(sorted(work.rglob("*pg_matrix.tsv"))), None)
    single = next(iter(sorted(work.rglob("protein.tsv"))), None)
    if tmt:
        head, rows = table(tmt)
        skip = {"NumberPSM", "MaxPepProb", "ReferenceIntensity", "ProteinID", "Protein ID", "Entry Name", "Gene", "Index",
                "Protein", "Protein Description", "Organism", "Indistinguishable Proteins"}
        keep = [i for i, h in enumerate(head) if h not in skip]
        first = [head.index(h) for h in ("Index", "Gene") if h in head]
        with open(matrix, "w", encoding="utf-8", newline="") as dst:
            writer = csv.writer(dst)
            writer.writerow(["Protein", "Gene"][:len(first)] + [head[i] for i in keep])
            for row in rows:
                writer.writerow([row[i] for i in first] + ["" if row[i] == "NA" else row[i] for i in keep])
        notes.append(f"protein_matrix.csv holds TMT-Integrator's protein abundances ({tmt.name}): "
                     "log2 values, already normalized. Do not log-transform them again.")
    elif diann:
        head, rows = table(diann)
        first = [head.index(h) for h in ("Protein.Group", "Genes") if h in head]
        keep = [i for i, h in enumerate(head) if re.search(r"\.(mzml|raw|d|dia)$", h, re.I)]
        with open(matrix, "w", encoding="utf-8", newline="") as dst:
            writer = csv.writer(dst)
            writer.writerow(["Protein", "Gene"][:len(first)] + [re.sub(r"_(un)?calibrated$", "", re.split(r"[\\/]", head[i])[-1].rsplit(".", 1)[0]) for i in keep])
            for row in rows:
                writer.writerow([row[i] for i in first] + [row[i] for i in keep])
        counts["protein"] = len(rows)
        notes.append(f"protein_matrix.csv holds DIA-NN's protein quantities ({diann.name}): raw scale, empty where not measured.")
    elif combined.is_file():
        head, rows = table(combined)
        ending = " MaxLFQ Intensity" if any(h.endswith(" MaxLFQ Intensity") for h in head) else " Intensity"
        keep = [i for i, h in enumerate(head) if h.endswith(ending) and not (ending == " Intensity" and h.endswith("MaxLFQ Intensity"))]
        first = [head.index(h) for h in ("Protein ID", "Gene") if h in head]
        with open(matrix, "w", encoding="utf-8", newline="") as dst:
            writer = csv.writer(dst)
            writer.writerow(["Protein", "Gene"][:len(first)] + [head[i][:-len(ending)] for i in keep])
            for row in rows:
                writer.writerow([row[i] for i in first] + [row[i] for i in keep])
        notes.append(f"protein_matrix.csv holds the{ending} column of each sample: raw intensities, 0 where not measured.")
    elif single:
        head, rows = table(single)
        def measured(column):
            return column in head and any(float(r[head.index(column)] or 0) > 0 for r in rows)
        value = next((h for h in ("Razor Intensity", "Total Intensity", "Total Spectral Count") if measured(h)), None)
        first = [head.index(h) for h in ("Protein ID", "Gene") if h in head]
        if value and first:
            with open(matrix, "w", encoding="utf-8", newline="") as dst:
                writer = csv.writer(dst)
                writer.writerow(["Protein", "Gene"][:len(first)] + [value])
                for row in rows:
                    writer.writerow([row[i] for i in first] + [row[head.index(value)].strip()])
            notes.append(f"protein_matrix.csv holds one column, {value}: the files were searched as one sample"
                         + (", and nothing was quantified." if "Count" in value else "."))
    return counts


def main():
    parser = argparse.ArgumentParser(description="Search spectra against a protein database with FragPipe")
    parser.add_argument("--mzml_input", required=True, help="A spectrum file or a folder of them (mzML or raw)")
    parser.add_argument("--fasta_db", required=True, help="Protein database (decoys are added if it has none)")
    parser.add_argument("--output_dir", required=True, help="Folder for the results")
    parser.add_argument("--search_type", default="dda", choices=["dda", "dia"])
    parser.add_argument("--quantification", default="none", choices=sorted(KINDS))
    parser.add_argument("--enzyme", default="trypsin")
    parser.add_argument("--missed_cleavages", default="2")
    parser.add_argument("--fixed_mods", default=None)
    parser.add_argument("--variable_mods", default=None)
    parser.add_argument("--precursor_tolerance", default=None, help="e.g. '20 ppm'")
    parser.add_argument("--fragment_tolerance", default=None, help="e.g. '20 ppm' or '0.02 Da'")
    parser.add_argument("--fdr_threshold", default="0.01")
    parser.add_argument("--dry_run", action="store_true", help="Write the settings and stop before the search")
    args = parser.parse_args()

    launcher = os.environ.get("MSFLOW_TOOL_FRAGPIPE", "")
    if not launcher or not Path(launcher).is_file():
        fail("FragPipe was not found. Set programs: fragpipe in tools.yaml to FragPipe's bin/fragpipe.bat.")
    home = Path(launcher).resolve().parent.parent
    out = Path(args.output_dir).resolve()
    work = out / "_fragpipe"
    work.mkdir(parents=True, exist_ok=True)
    notes = []

    files = spectra_in(args.mzml_input)
    if not files:
        fail(f"No spectrum files (mzML or raw) in {args.mzml_input}.")
    fasta = Path(args.fasta_db).resolve()
    if not fasta.is_file():
        fail(f"The protein database {fasta} does not exist.")

    kind = args.quantification.lower()
    if args.search_type == "dia":
        base, channel_set, swap_from, swap_to = "DIA_SpecLib_Quant", None, None, None
        kind = "dia"
    else:
        base, channel_set, swap_from, swap_to = KINDS[kind]
    base_file = home / "workflows" / f"{base}.workflow"
    if not base_file.is_file():
        fail(f"FragPipe's workflow file {base_file} is missing.")
    settings = read_workflow(base_file)
    if swap_from:
        for key in ("msfragger.table.fix-mods", "msfragger.table.var-mods"):
            settings[key] = settings[key].replace(swap_from, swap_to)

    tag, proteins = decoy_tag(fasta)
    if not tag:
        with_decoys = out / "_fragpipe" / (fasta.stem + "_with_decoys.fasta")
        add_decoys(fasta, with_decoys)
        fasta, tag = with_decoys, "rev_"
        notes.append("The database had no decoys, so reversed ones (rev_) were added for the search.")
    settings["database.db-path"] = fasta.as_posix().replace(":", "\\:")
    settings["database.decoy-tag"] = tag

    enzyme = ENZYMES.get(args.enzyme.lower().replace(" ", ""))
    if not enzyme:
        fail(f"Enzyme '{args.enzyme}' is not one of: {', '.join(sorted(ENZYMES))}.")
    if kind != "dia" or args.enzyme.lower() not in ("trypsin", "stricttrypsin"):
        name, cut, nocut, sense, ends = enzyme
        settings.update({"msfragger.search_enzyme_name_1": name, "msfragger.search_enzyme_cut_1": cut,
                         "msfragger.search_enzyme_nocut_1": nocut, "msfragger.search_enzyme_sense_1": sense,
                         "msfragger.misc.fragger.enzyme-dropdown-1": name, "msfragger.num_enzyme_termini": str(ends)})
    settings["msfragger.allowed_missed_cleavage_1"] = str(int(number(args.missed_cleavages, "missed_cleavages")))

    if args.precursor_tolerance:
        value, unit = tolerance(args.precursor_tolerance, "precursor_tolerance", da_below=1)
        settings.update({"msfragger.precursor_mass_lower": f"{-value:g}", "msfragger.precursor_mass_upper": f"{value:g}",
                         "msfragger.precursor_mass_units": str(unit), "msfragger.precursor_true_tolerance": f"{value:g}",
                         "msfragger.precursor_true_units": str(unit)})
        notes.append(f"Precursor tolerance: {value:g} {'ppm' if unit else 'Da'}.")
    if args.fragment_tolerance:
        value, unit = tolerance(args.fragment_tolerance, "fragment_tolerance", da_below=5)
        settings.update({"msfragger.fragment_mass_tolerance": f"{value:g}", "msfragger.fragment_mass_units": str(unit)})
        notes.append(f"Fragment tolerance: {value:g} {'ppm' if unit else 'Da'}.")

    fixed, bad_fixed = parse_mods(args.fixed_mods) if args.fixed_mods is not None else (None, [])
    variable, bad_variable = parse_mods(args.variable_mods) if args.variable_mods is not None else (None, [])
    if bad_fixed or bad_variable:
        fail("These modifications are not known to this script: " + "; ".join(bad_fixed + bad_variable) +
             ". Write them as 'Name (site)', for example 'Phospho (STY)', or give the mass as the name: '79.96633 (STY)'.")
    set_mods(settings, fixed, variable, None, notes)

    fdr = number(args.fdr_threshold, "fdr_threshold")
    if fdr > 1:
        fdr /= 100            # written as a percentage
    if abs(fdr - 0.01) > 1e-9 and "phi-report.filter" in settings:
        settings["phi-report.filter"] = f"--sequential --picked --prot {fdr:g} --pep {fdr:g} --psm {fdr:g} --ion {fdr:g}"
    if channel_set:
        settings["tmtintegrator.channel_num"] = channel_set
        write_annotations(files, channel_set, notes)

    workflow_file = out / "_fragpipe" / "msflow.workflow"
    workflow_file.write_text("\n".join(f"{k}={v}" for k, v in settings.items()) + "\n", encoding="utf-8", newline="\n")
    named, from_table = samples(files, kind)
    if kind in ("lfq", "dia") and not from_table and len(files) > 1:
        notes.append("Each spectrum file was treated as one sample. If several files are fractions of one sample, "
                     "say so in samples.tsv beside the spectra (file, experiment, replicate).")
    data_type = "DIA" if kind == "dia" else "DDA"
    manifest = out / "_fragpipe" / "msflow.fp-manifest"
    manifest.write_text("".join(f"{f.resolve().as_posix()}\t{exp}\t{rep}\t{data_type}\n" for f, (exp, rep) in zip(files, named)),
                        encoding="utf-8", newline="\n")

    results = work / "results"
    command = [launcher, "--headless", "--workflow", str(workflow_file), "--manifest", str(manifest), "--workdir", str(results),
               "--config-tools-folder", str(home / "tools")]
    diann = os.environ.get("MSFLOW_TOOL_DIANN", "")
    if diann and Path(diann).is_file():
        command += ["--config-diann", diann]
    if (home / "python").is_dir():
        command += ["--config-python", str(home / "python")]
    if os.environ.get("MSFLOW_THREADS", "").isdigit():
        command += ["--threads", os.environ["MSFLOW_THREADS"]]
    if os.environ.get("MSFLOW_MEMORY_GB", "").isdigit():
        command += ["--ram", os.environ["MSFLOW_MEMORY_GB"]]
    if args.dry_run:
        command.append("--dry-run")

    print(f"Searching {len(files)} file(s) against {fasta.name} ({proteins} entries, decoys marked {tag})")
    print(f"FragPipe workflow: {base}" + (f", channels {channel_set}" if channel_set else ""))
    print(" ".join(command), flush=True)
    if results.exists():
        shutil.rmtree(results)          # FragPipe refuses a folder with an old run in it
    results.mkdir(parents=True)
    done = subprocess.run(command, stdin=subprocess.DEVNULL)
    if args.dry_run:
        print("Dry run: settings written to", workflow_file)
        (out / "search_summary.txt").write_text("Dry run only.\n", encoding="utf-8")
        return
    counts = gather(results, out, kind, notes)
    if not counts.get("psm"):
        fail(f"FragPipe ended with code {done.returncode} and wrote no PSM table. Its messages are above.")
    if done.returncode != 0:
        notes.append(f"FragPipe ended with code {done.returncode} after the identification tables were written: "
                     "a later stage (often quantification) failed. See the messages in the step log.")

    summary = [f"Spectrum files: {len(files)}", f"Database: {fasta.name} ({proteins} entries)", f"FragPipe workflow: {base}",
               f"Enzyme: {settings['msfragger.search_enzyme_name_1']}, missed cleavages {settings['msfragger.allowed_missed_cleavage_1']}",
               f"FDR: {fdr:g}", f"PSMs: {counts.get('psm', 0)}", f"Peptides: {counts.get('peptide', 0)}",
               f"Proteins: {counts.get('protein', 0)}", "", *notes, "", f"Everything FragPipe wrote is in {results}"]
    (out / "search_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))
    if done.returncode != 0 and not (out / "protein_matrix.csv").is_file():
        sys.exit(1)


if __name__ == "__main__":
    main()
