#!/usr/bin/env python3
"""Unimod (https://www.unimod.org) as the vocabulary of available modifications.

Loads the official full-database export (unimod.xml: the same entries as
https://www.unimod.org/modifications_list.php, with names, synonyms, masses and
allowed sites), downloading it to data/unimod/unimod.xml on first use.

    resolve("Phosphorylation")      -> Phospho (UNIMOD:21)
    resolve("biotinylated")         -> Biotin (UNIMOD:3)
    resolve("Oxidation (M)")        -> Oxidation (UNIMOD:35)
    allowed_sites(mod)              -> {"S", "T", "Y", ...}
    text_patterns()                 -> [(regex, mod)] for finding mods in prose
"""
import re
import urllib.request
import xml.etree.ElementTree as ET
from functools import lru_cache
from pathlib import Path

URL = "https://www.unimod.org/xml/unimod.xml"
PATH = Path(__file__).parent / "data" / "unimod" / "unimod.xml"
NS = {"u": "http://www.unimod.org/xmlns/schema/unimod_2"}
TERMINI = {"Any N-term", "Any C-term", "Protein N-term", "Protein C-term"}


def _key(s):
    return re.sub(r"[\s_\-]+", "", str(s or "")).lower()


@lru_cache(maxsize=1)
def mods():
    """{record_id: {"id", "accession", "title", "full_name", "alt_names", "mono_mass", "specificities"}}"""
    if not PATH.exists():
        PATH.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(URL, PATH)
    raw = PATH.read_bytes()
    if b"<!ENTITY" in raw:  # the official export has no entity declarations; refuse anything that does
        raise ValueError(f"{PATH} declares XML entities; refusing to parse")
    out = {}
    for m in ET.fromstring(raw).iterfind("u:modifications/u:mod", NS):
        delta = m.find("u:delta", NS)
        rid = int(m.get("record_id"))
        out[rid] = {
            "id": rid, "accession": f"UNIMOD:{rid}", "title": m.get("title"), "full_name": m.get("full_name") or "",
            "alt_names": [a.text for a in m.iterfind("u:alt_name", NS) if a.text],
            "mono_mass": float(delta.get("mono_mass")) if delta is not None else None,
            "specificities": [{"site": s.get("site"), "position": s.get("position"),
                               "classification": s.get("classification"), "hidden": s.get("hidden") == "1"}
                              for s in m.iterfind("u:specificity", NS)],
        }
    return out


@lru_cache(maxsize=1)
def _index():
    idx = {}
    for m in mods().values():
        # titles win over full names, which win over synonyms
        for names in ([m["title"]], [m["full_name"]], m["alt_names"]):
            for n in names:
                idx.setdefault(_key(n), m)
    return idx


def _variants(name):
    """Name forms to try: as given, without '(site)' suffix or 'S-'/'N-' prefix,
    and prose forms reduced to the Unimod stem (formylation -> formyl)."""
    n = str(name or "").strip()
    out = [n, re.sub(r"\s*\([^()]*\)\s*$", "", n)]
    out += [re.sub(r"^[A-Z][- ]", "", x) for x in out]
    for x in list(out):
        low = x.lower()
        for suffix, repl in (("ylation", "yl"), ("ylated", "yl"), ("ylation", ""), ("ylated", ""),
                             ("ation", ""), ("ated", ""), ("ation", "e"), ("ated", "e"), ("ation", "yl"),
                             ("ated", "yl"), ("ed", ""), ("s", "")):
            if low.endswith(suffix) and len(low) - len(suffix) >= 4:
                out.append(x[: len(x) - len(suffix)] + repl)
    return list(dict.fromkeys(o for o in out if o))


# prose names Unimod does not list as synonyms
ALIASES = {"hydroxylation": "Oxidation", "hydroxylated": "Oxidation", "hydroxyproline": "Oxidation",
           "nitrated": "Nitro", "nitration": "Nitro", "nitrotyrosine": "Nitro", "glygly": "GG", "diglycine": "GG", "diglycyl": "GG", "ubiquitination": "GG", "ubiquitinylation": "GG",
           "kgg": "GG", "pyroglutamate": "Gln->pyro-Glu", "pyroglutamicacid": "Gln->pyro-Glu",
           "pyroglu": "Gln->pyro-Glu", "metox": "Oxidation", "sulfoxide": "Oxidation",
           "tmt": "TMT6plex", "tmt10plex": "TMT6plex", "tmt11plex": "TMT6plex", "tmt16plex": "TMTpro",
           "tmt18plex": "TMTpro", "itraq": "iTRAQ4plex", "itraq8": "iTRAQ8plex"}


def resolve(name):
    """The Unimod entry for a modification name (title, full name, synonym or
    prose form, case-insensitive), or None."""
    idx = _index()
    if re.fullmatch(r"UNIMOD:\d+", str(name or ""), re.I):
        return mods().get(int(str(name).split(":")[1]))
    for v in _variants(name):
        if _key(v) in ALIASES:
            return idx[_key(ALIASES[_key(v)])]
        if _key(v) in idx:
            return idx[_key(v)]
    return None


def allowed_sites(mod, include_hidden=True):
    """Residues (one-letter) the mod is defined on; termini are positions, not sites."""
    return {s["site"] for s in mod["specificities"]
            if (include_hidden or not s["hidden"]) and len(s["site"] or "") == 1}


def main_sites(mod):
    """Residues of the non-hidden (commonly used) specificities."""
    return allowed_sites(mod, include_hidden=False) or allowed_sites(mod)


def main_position(mod):
    """'Anywhere' unless the mod is only defined at a terminus."""
    pos = {s["position"] for s in mod["specificities"] if not s["hidden"]} or \
        {s["position"] for s in mod["specificities"]}
    return "Anywhere" if not pos or "Anywhere" in pos else sorted(pos)[0]


# Unimod titles that are also everyday words in methods text (or too short to
# match safely as prose); they are still matched when written verbatim with
# their site, e.g. "Amidated (C-term)", via resolve().
_STOP = {"amino", "nitro", "ethyl", "propyl", "butyl", "hex", "dhex", "hexose", "sulfo", "ammonium", "cation",
         "label", "delta", "unknown", "none", "dehydro", "hydroxylation", "reduction", "oxidation", "phospho",
         "carbamyl", "acetyl", "methyl", "formyl", "deamidated", "amidated", "dehydrated", "sodium", "potassium",
         "iron", "copper", "zinc", "nickel", "lithium", "calcium", "magnesium", "decarboxylation", "pentose",
         "ammonia-loss", "water-loss", "glycerol", "palmitoyl", "myristoyl", "farnesyl", "lipoyl", "heme",
         "biotin", "propionyl", "butyryl", "malonyl", "succinyl", "crotonyl", "nitrosyl", "glygly", "gg"}


@lru_cache(maxsize=1)
def text_patterns():
    """[(compiled regex, mod)] matching Unimod titles / full names / synonyms in
    prose, plus "-ylation/-ylated" forms of titles. Longest first. Common mods
    the hand-written prose patterns in mod_parser already cover are skipped."""
    # a synonym shared by several entries (e.g. "SILAC") names no single modification
    owners = {}
    for m in mods().values():
        for n in {m["title"], m["full_name"], *m["alt_names"]}:
            owners.setdefault(_key(n), set()).add(m["id"])
    pats = []
    for m in mods().values():
        names = {m["title"], m["full_name"], *m["alt_names"]}
        forms = set()
        for n in names:
            n = (n or "").strip()
            if len(n) < 5 or n.lower() in _STOP or len(n) > 60 or len(owners.get(_key(n), ())) > 1:
                continue
            forms.add(re.escape(n))
            if re.fullmatch(r"[A-Za-z]+", n) and n == m["title"]:
                stem = n[:-2] if n.lower().endswith("yl") else n
                forms.update(re.escape(stem) + s for s in ("ylation", "ylated", "ation", "ated"))
        for f in forms:
            pats.append((f, m))
    pats.sort(key=lambda p: -len(p[0]))
    return [(re.compile(r"(?<![\w\-])" + f + r"(?![\w])", re.I), m) for f, m in pats]
