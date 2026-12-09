#!/usr/bin/env python3
"""A FragPipe workflow (MSFragger + MSBooster + Percolator) from an extract.py record.

The base is a FragPipe 24 built-in workflow (fragpipe_templates/), chosen by
the project's acquisition and label: DIA -> DIA_SpecLib_Quant, TMT -> TMT10 /
TMT16, iTRAQ -> iTRAQ4, SILAC -> SILAC3, otherwise LFQ-MBR. On top of it the
record's effective values are written: tolerances, enzyme and missed
cleavages, peptide length, fixed / variable modifications, max variable mods,
the isobaric plex. MSFragger, MSBooster and Percolator are always on
(PeptideProphet off). The FASTA is not part of a workflow: the species and
their UniProt proteome URLs are in the header comment, and serve.py's
/fasta/<PXD> gives them as one file.

Usage:
    python fragpipe_export.py record.json [-o PXD000164.workflow]
    python extract.py PXD000164 --no-model | python fragpipe_export.py - -o PXD000164.workflow
"""
import argparse
import json
import re
import sys
from pathlib import Path

import unimod

ROOT = Path(__file__).parent
TEMPLATES = ROOT / "fragpipe_templates"
FRAGPIPE_VERSION = "24.0"

# extract.py enzyme name -> FragPipe / MSFragger built-in enzyme (enzyme-defs-supported.txt)
ENZYMES = {  # name: (cut, nocut, sense)
    "trypsin": ("KR", "P", "C"), "stricttrypsin": ("KR", "", "C"), "argc": ("R", "P", "C"),
    "aspn": ("D", "", "N"), "chymotrypsin": ("FLWY", "P", "C"), "elastase": ("AGILV", "P", "C"),
    "gluc": ("DE", "P", "C"), "lysc": ("K", "P", "C"), "lysc-p": ("K", "", "C"), "lysn": ("K", "", "N"),
    "nonspecific": ("@", "", "C"), "trypsin/chymotrypsin": ("FYWLKR", "P", "C"),
    "trypsin_gluc": ("DEKR", "P", "C"),
    "pepsin": ("FL", "", "C"),  # not a FragPipe built-in: a custom enzyme (pepsin A, pH > 2)
}
ENZYME_OF = {"trypsin": "trypsin", "trypsin/p": "stricttrypsin", "arg-c": "argc", "asp-n": "aspn",
             "chymotrypsin": "chymotrypsin", "elastase": "elastase", "glu-c": "gluc", "lys-c": "lysc",
             "lys-c/p": "lysc-p", "lys-n": "lysn", "pepsin": "pepsin", "unspecific": "nonspecific"}
ENZYME_PAIRS = {frozenset({"trypsin", "chymotrypsin"}): "trypsin/chymotrypsin",
                frozenset({"stricttrypsin", "chymotrypsin"}): "trypsin/chymotrypsin",
                frozenset({"trypsin", "gluc"}): "trypsin_gluc", frozenset({"stricttrypsin", "gluc"}): "trypsin_gluc"}

# FragPipe's fixed-mod table: every row, in its order (the label is how FragPipe matches a row)
FIX_ROWS = ["C-Term Peptide", "N-Term Peptide", "C-Term Protein", "N-Term Protein",
            "G (glycine)", "A (alanine)", "S (serine)", "P (proline)", "V (valine)", "T (threonine)",
            "C (cysteine)", "L (leucine)", "I (isoleucine)", "N (asparagine)", "D (aspartic acid)",
            "Q (glutamine)", "K (lysine)", "E (glutamic acid)", "M (methionine)", "H (histidine)",
            "F (phenylalanine)", "R (arginine)", "Y (tyrosine)", "W (tryptophan)", "B ", "J", "O", "U", "X", "Z"]
FIX_TERM = {"Any C-term": "C-Term Peptide", "Any N-term": "N-Term Peptide", "N-term": "N-Term Peptide",
            "C-term": "C-Term Peptide", "Peptide N-term": "N-Term Peptide", "Peptide C-term": "C-Term Peptide",
            "Protein C-term": "C-Term Protein", "Protein N-term": "N-Term Protein"}
VAR_TERM = {"Any N-term": "n", "N-term": "n", "Peptide N-term": "n", "Any C-term": "c", "C-term": "c",
            "Peptide C-term": "c", "Protein N-term": "[", "Protein C-term": "]"}
VAR_ROWS = 16  # MSFragger's variable-mod slots
MAX_VAR_PER_PEPTIDE = 5  # MSFragger's limit for max_variable_mods_per_peptide
CHANNELS = {("TMT", 2): "TMT-2", ("TMT", 6): "TMT-6", ("TMT", 10): "TMT-10", ("TMT", 11): "TMT-11",
            ("TMT", 16): "TMT-16", ("TMT", 18): "TMT-18", ("TMT", 35): "TMT-35",
            ("iTRAQ", 4): "iTRAQ-4", ("iTRAQ", 8): "iTRAQ-8"}
ISOBARIC = {"TMT6plex", "TMT2plex", "TMTpro", "iTRAQ4plex", "iTRAQ8plex"}
# SILAC labels when none were extracted: the common Lys8 / Arg10 heavy (and Lys4 / Arg6 medium)
SILAC_MEDIUM = [("Label:2H(4)", "UNIMOD:481", "K"), ("Label:13C(6)", "UNIMOD:188", "R")]
SILAC_HEAVY = [("Label:13C(6)15N(2)", "UNIMOD:259", "K"), ("Label:13C(6)15N(4)", "UNIMOD:267", "R")]


def effective(rec, field):
    return (rec["parameters"].get(field) or {}).get("effective_value") or {}


def choose_template(rec):
    acq = effective(rec, "acquisition_method").get("value")
    label = effective(rec, "label")
    t, plex = label.get("type"), label.get("plex")
    if acq == "DIA":
        return "DIA_SpecLib_Quant"
    if t == "TMT":
        return "TMT16" if (plex or 0) >= 16 or any(
            m.get("name") == "TMTpro" for m in all_mods(rec)) else "TMT10"
    if t == "iTRAQ":
        return "iTRAQ4"
    if t == "SILAC":
        return "SILAC3"
    return "LFQ-MBR"


def all_mods(rec):
    m = effective(rec, "modifications")
    return (m.get("fixed") or []) + (m.get("variable") or [])


def read_template(name):
    """[(key or None, line)] keeping comments and order."""
    out = []
    for line in (TEMPLATES / f"{name}.workflow").read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.lstrip().startswith("#") or "=" not in line:
            out.append((None, line))
        else:
            out.append((line.split("=", 1)[0], line))
    return out


def esc(value):
    """Java-properties value escaping, as FragPipe writes it."""
    return str(value).replace("\\", "\\\\").replace(":", "\\:").replace("=", "\\=").replace("\n", " ")


def num(x):
    return f"{float(x):g}" if float(x) != int(float(x)) else str(int(float(x)))


def mod_mass(m):
    u = unimod.resolve(m.get("unimod")) or unimod.resolve(m.get("name"))
    return (u or {}).get("mono_mass")


def sites(m):
    """Residue letters only: a site such as "N-term" is a position, not a residue."""
    return [s.strip() for s in str(m.get("site") or "").split(",") if re.fullmatch(r"[A-Z]", s.strip())]


def var_site(m):
    """MSFragger site string: STY, n^ (peptide N-term), [^ (protein N-term), nQ, [M, c^ ..."""
    res, pos = sites(m), m.get("position") or "Anywhere"
    if pos == "Anywhere":
        return "".join(res) or None
    term = VAR_TERM.get(pos)
    if not term:
        return None
    return "".join(term + r for r in res) if res else term + "^"


def mod_tables(m, notes):
    """{"fixed": [...], "variable": [...]} -> (fix-mods table, var-mods table) as FragPipe writes them."""
    fixed = {row: 0.0 for row in FIX_ROWS}
    var = []
    for mod in m.get("fixed") or []:
        mass = mod_mass(mod)
        if mass is None:
            notes.append(f"fixed {mod.get('name')}: no Unimod mass, left out")
            continue
        res, pos = sites(mod), mod.get("position") or "Anywhere"
        if pos == "Anywhere" and res:
            rows = [next(r for r in FIX_ROWS if r.split(" ")[0] == s) for s in res if
                    any(r.split(" ")[0] == s for r in FIX_ROWS)]
        elif not res and pos in FIX_TERM:
            rows = [FIX_TERM[pos]]
        else:  # residue at a terminus (e.g. N-term Q): MSFragger cannot fix it, search it as variable
            notes.append(f"fixed {mod.get('name')} ({mod.get('site')} at {pos}) searched as variable: "
                         "MSFragger fixes residues or termini only")
            var.append(mod)
            continue
        for r in rows:
            if fixed[r]:
                notes.append(f"two fixed mods on {r}: masses added")
            fixed[r] += mass
    var += m.get("variable") or []
    var_rows = []
    for mod in var:
        mass, site = mod_mass(mod), var_site(mod)
        if mass is None or not site:
            notes.append(f"variable {mod.get('name')} ({mod.get('site')}, {mod.get('position')}) left out: "
                         + ("no Unimod mass" if mass is None else "no site"))
            continue
        max_occ = 1 if (mod.get("position") or "Anywhere") != "Anywhere" else 3
        row = f"{mass:.6f},{site},true,{max_occ}"
        if row not in var_rows:
            var_rows.append(row)
    if len(var_rows) > VAR_ROWS:
        notes.append(f"{len(var_rows)} variable mods: only the first {VAR_ROWS} fit MSFragger")
        var_rows = var_rows[:VAR_ROWS]
    var_rows += [f"0.0,site_{i:02d},false,1" for i in range(len(var_rows) + 1, VAR_ROWS + 1)]
    fix_table = "; ".join(f"{mass_str(fixed[r])},{r},true,-1" for r in FIX_ROWS)
    return fix_table, "; ".join(var_rows)


def mass_str(x):
    """0.0, 57.021464, 229.162932 (FragPipe's table style)."""
    s = f"{x:.6f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def enzyme_settings(rec, notes):
    e = effective(rec, "enzyme")
    names = [n.strip() for n in str(e.get("name") or "Trypsin").split("+")]
    keys = []
    for n in names:
        k = ENZYME_OF.get(n.lower())
        if not k:
            notes.append(f"enzyme {n}: no FragPipe enzyme, left out")
        elif k not in keys and not ({k, *keys} >= {"trypsin", "stricttrypsin"}):  # Trypsin + Trypsin/P: one
            keys.append(k)
    termini = 2
    if "nonspecific" in keys and len(keys) > 1:  # "Trypsin + Unspecific": semi-specific search
        keys.remove("nonspecific")
        termini = 1
        notes.append("specific + unspecific digestion: searched semi-specific (num_enzyme_termini = 1)")
    if not keys:
        keys = ["stricttrypsin"]
    if len(keys) == 2 and frozenset(keys) in ENZYME_PAIRS:
        keys = [ENZYME_PAIRS[frozenset(keys)]]
    if len(keys) > 2:
        notes.append(f"{len(keys)} enzymes ({', '.join(keys)}): only the first two are set; if these were "
                     "separate digests, search each digest with its own enzyme")
        keys = keys[:2]
    elif len(keys) == 2:
        notes.append(f"two enzymes ({' + '.join(keys)}) set as a combined digest; if they were separate "
                     "digests, search each with its own enzyme")
    if keys[0] == "nonspecific":
        termini = 0
    mc = e.get("missed_cleavages")
    out = {"msfragger.num_enzyme_termini": termini}
    for i in (1, 2):
        k = keys[i - 1] if i <= len(keys) else None
        cut, nocut, sense = ENZYMES[k] if k else ("", "", "C")
        builtin = k if k and k != "pepsin" else ("custom" if k else "null")
        out.update({f"msfragger.search_enzyme_name_{i}": k or "null",
                    f"msfragger.misc.fragger.enzyme-dropdown-{i}": builtin,
                    f"msfragger.search_enzyme_cut_{i}": cut, f"msfragger.search_enzyme_nocut_{i}": nocut,
                    f"msfragger.search_enzyme_sense_{i}": sense})
        if mc is not None:
            out[f"msfragger.allowed_missed_cleavage_{i}"] = min(int(mc), 5)
    if mc is not None and int(mc) > 5:
        notes.append(f"{mc} missed cleavages: MSFragger allows at most 5")
    return out


def tolerance(rec, field, notes):
    t = effective(rec, field)
    v, unit = t.get("value"), str(t.get("unit") or "ppm")
    if v is None:
        return None
    units = {"ppm": 1, "da": 0, "th": 0, "mmu": 0}.get(unit.lower())
    if units is None:
        notes.append(f"{field}: unit {unit} unknown, taken as ppm")
        units = 1
    if unit.lower() == "mmu":
        v = float(v) / 1000
    return float(v), units


def settings(rec):
    """-> (template name, {key: value}, notes)"""
    notes = []
    tmpl = choose_template(rec)
    s = {"msfragger.run-msfragger": "true", "msbooster.run-msbooster": "true",
         "percolator.run-percolator": "true", "peptide-prophet.run-peptide-prophet": "false"}
    pt = tolerance(rec, "precursor_tolerance", notes)
    if pt:
        v, u = pt
        s.update({"msfragger.precursor_mass_lower": num(-v), "msfragger.precursor_mass_upper": num(v),
                  "msfragger.precursor_mass_units": u, "msfragger.precursor_true_tolerance": num(v),
                  "msfragger.precursor_true_units": u})
    ft = tolerance(rec, "fragment_tolerance", notes)
    if ft:
        v, u = ft
        s.update({"msfragger.fragment_mass_tolerance": num(v), "msfragger.fragment_mass_units": u})
    s.update(enzyme_settings(rec, notes))
    pl = effective(rec, "peptide_length")
    if pl.get("min"):
        s["msfragger.digest_min_length"] = int(pl["min"])
    if pl.get("max"):
        s["msfragger.digest_max_length"] = int(pl["max"])
    mods = label_mods(rec, notes)
    mx = mods.get("max_variable_mods")
    if mx is not None:
        if int(mx) > MAX_VAR_PER_PEPTIDE:
            notes.append(f"max {mx} variable mods per peptide: MSFragger allows at most {MAX_VAR_PER_PEPTIDE}")
        s["msfragger.max_variable_mods_per_peptide"] = min(int(mx), MAX_VAR_PER_PEPTIDE)
    s["msfragger.table.fix-mods"], s["msfragger.table.var-mods"] = mod_tables(mods, notes)
    label = effective(rec, "label")
    if label.get("type") in ("TMT", "iTRAQ"):
        ch = CHANNELS.get((label["type"], label.get("plex")))
        if ch:
            s["tmtintegrator.channel_num"] = ch
        else:
            notes.append(f"{label['type']} plex {label.get('plex')}: set the TMT-Integrator channel count by hand")
    if label.get("type") == "SILAC":
        s.update(silac_labels(mods))
    if label.get("type") in ("Dimethyl", "18O"):
        notes.append(f"{label['type']} labelling: the search uses the extracted mods; set the IonQuant "
                     "label masses by hand for quantification")
    mz = effective(rec, "mz_range")
    if mz and set((rec["parameters"]["mz_range"].get("source") or {}).values()) != {"default"}:
        notes.append(f"m/z range {mz.get('min')}-{mz.get('max')} not set: MSFragger has no precursor m/z filter")
    return tmpl, s, notes


def label_mods(rec, notes):
    """The extracted mods, plus the label's own mods when the extraction has none:
    an isobaric tag (fixed on K, variable on the peptide N-term, as FragPipe's
    TMT workflows) or the SILAC heavy (and medium) K / R labels (variable)."""
    m = dict(effective(rec, "modifications"))
    m["fixed"], m["variable"] = list(m.get("fixed") or []), list(m.get("variable") or [])
    label = effective(rec, "label")
    t, plex = label.get("type"), label.get("plex")
    names = {x.get("name") for x in m["fixed"] + m["variable"]}
    if t in ("TMT", "iTRAQ") and not names & ISOBARIC:
        tag = {"TMT": "TMTpro" if (plex or 0) >= 16 else "TMT6plex",
               "iTRAQ": "iTRAQ8plex" if plex == 8 else "iTRAQ4plex"}[t]
        u = unimod.resolve(tag)
        m["fixed"].append({"name": tag, "unimod": u["accession"], "site": "K", "position": "Anywhere"})
        m["variable"].append({"name": tag, "unimod": u["accession"], "site": None, "position": "Any N-term"})
        notes.append(f"{t} label without a tag mod in the extraction: {tag} added (fixed K, variable peptide N-term)")
    if t == "SILAC" and not any(str(n).startswith("Label:") for n in names):
        added = SILAC_HEAVY + (SILAC_MEDIUM if (plex or 3) >= 3 else [])
        for name, acc, site in added:
            m["variable"].append({"name": name, "unimod": acc, "site": site, "position": "Anywhere"})
        notes.append(f"SILAC{f' {plex}-plex' if plex else ''} without label mods in the extraction: "
                     f"{', '.join(n for n, _, _ in added)} assumed (variable); check the labels used")
    return m


def silac_labels(mods):
    """IonQuant light / medium / heavy from the K and R label masses."""
    by = {"K": set(), "R": set()}
    for m in mods["fixed"] + mods["variable"]:
        if str(m.get("name", "")).startswith("Label:"):
            mass = mod_mass(m)
            for r in sites(m):
                if r in by and mass:
                    by[r].add(round(mass, 6))
    levels = max(len(by["K"]), len(by["R"]))
    pick = lambda r, i: sorted(by[r])[i] if len(by[r]) > i else None
    fmt = lambda i: ";".join(f"{r}{pick(r, i)}" for r in "KR" if pick(r, i) is not None)
    out = {"ionquant.light": "K0;R0", "ionquant.use-labeling": "true", "ionquant.use-lfq": "false"}
    if levels >= 2:
        out["ionquant.medium"], out["ionquant.heavy"] = fmt(0), fmt(1)
    else:
        out["ionquant.medium"], out["ionquant.heavy"] = "", fmt(0)
    return out


def species_lines(rec):
    sp = rec["parameters"].get("species") or {}
    lines = []
    for f in sp.get("fasta") or []:
        lines.append(f"#   {f['species']} (taxid {f.get('taxid')}, proteome {f.get('proteome') or '-'}"
                     f"{', Swiss-Prot only' if f.get('reviewed_only') else ''}): {f['url']}")
    return lines


def workflow(rec):
    """-> (workflow text, template name, notes)"""
    tmpl, s, notes = settings(rec)
    acc = rec["accession"]
    desc = (f"{acc}: search parameters extracted from the PRIDE record (Paper_model), base workflow "
            f"{tmpl} of FragPipe {FRAGPIPE_VERSION}. MSFragger + MSBooster + Percolator.")
    s["workflow.description"] = desc
    head = [f"# Workflow: {acc} (from {tmpl})",
            f"# Generated by Paper_model fragpipe_export.py for {acc}. Load in FragPipe: Workflow tab > Load.",
            "# Database: not part of a workflow. Species and UniProt FASTA:"] + (species_lines(rec) or ["#   (none)"]) + \
           ["# Add decoys and contaminants in FragPipe's Database tab after loading the FASTA."]
    for n in notes:
        head.append(f"# NOTE: {n}")
    lines, seen = [], set()
    for key, line in read_template(tmpl):
        if key is None:
            if not line.startswith("# Workflow:"):
                lines.append(line)
            continue
        if key in s:
            seen.add(key)
            v = s[key]
            lines.append(f"{key}={esc(v) if key == 'workflow.description' else v}")
        else:
            lines.append(line)
    lines += [f"{k}={v}" for k, v in s.items() if k not in seen]
    return "\n".join(head + lines) + "\n", tmpl, notes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("record", help="extract.py JSON record (one object or a JSONL line); - = stdin")
    ap.add_argument("-o", "--out", default="-")
    args = ap.parse_args()
    text = sys.stdin.read() if args.record == "-" else Path(args.record).read_text(encoding="utf-8")
    try:
        rec = json.loads(text)
    except json.JSONDecodeError:  # JSONL: the first record
        rec = json.loads(text.strip().splitlines()[0])
    out, tmpl, notes = workflow(rec)
    if args.out == "-":
        sys.stdout.write(out)
    else:
        Path(args.out).write_text(out, encoding="utf-8")
        print(f"{args.out}: from {tmpl}, {len(notes)} notes", file=sys.stderr)


if __name__ == "__main__":
    main()
