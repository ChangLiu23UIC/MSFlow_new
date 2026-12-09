#!/usr/bin/env python3
"""Search parameters for PRIDE projects, read from the protocol descriptions.

For each PXD:
  1. protocol: the fine-tuned model reads the sample/data processing
     protocols + PRIDE metadata; a field counts as protocol-stated only if
     its evidence quotes the protocols (evidence from metadata lines alone is
     dropped - the api source covers those, deterministically). Its
     modifications are checked against mod_parser's reading of the
     protocol's search sentences: stated mods the model missed are added,
     mods no search sentence names are dropped, roles/sites follow the text
     ("protocol_repairs" lists what changed). Every mod is a Unimod entry.
  2. api: the structured PRIDE API fields, parsed directly, as a fallback
     where the protocol is silent: quantification methods -> label,
     experiment types -> acquisition. Modifications are never taken from the
     API: identified PTMs are what was found, not the search configuration,
     and "No PTMs are included in the dataset" implies nothing about the
     search; both are attached as "api_identified_ptms" for reference only.
  3. sdrf: the project's SDRF files, where neither the protocol nor the API
     states a field.
  Extraction and completion are kept apart in the output:
    extracted_value / evidence / extraction_status   what the protocol reports
    api_value / sdrf_value                           the API's / SDRF's statement, if any
    effective_value / source                         protocol, else API, else SDRF, else
                                                     the default (schema/default_template.json)
  A protocol value wins every disagreement with the API or the SDRF; a
  fallback or default value never appears as an extracted value.
  --no-sdrf skips the SDRF step (protocol > API > default).
  fdr is not extracted: it is always the default 1% (extraction_status "fixed").
  species: the organisms whose proteins were searched. Unlike the other
  fields the PRIDE API organisms (present for nearly every PXD) come first;
  only a search-database sentence in the text ("searched against the UniProt
  mouse database") overrides them. The text species is read by the model from
  the title, description and protocols (adapters trained with the field) and
  checked against species.py's reading of the same text; a species the text
  only studies fills in when the API names no resolvable species; else the
  SDRF characteristics[organism]; no default. "fasta" gives each species'
  UniProt reference proteome and a download URL.

Project metadata and SDRF files come from data/ when present (the harvested
PRIDE dump), otherwise from the PRIDE API.

Output: one JSON object per PXD (JSONL), e.g.
  "label": {"extracted_value": null, "evidence": null, "extraction_status": "not_reported",
            "api_value": {"type": "TMT", "plex": 10},
            "effective_value": {"type": "TMT", "plex": 10}, "source": {"type": "api", "plex": "api"},
            "agree": null, "disagree_with": []}

Usage:
    python extract.py PXD000164 PXD012345 --out results.jsonl
    python extract.py --split test --out runs/test_extract.jsonl   # every labelled test PXD
    python extract.py PXD000164 --no-model                          # protocol parser + API + defaults
"""
import argparse
import csv
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import mod_parser
import species
import text_labels
import unimod
from train_lora import canon_mods
from build_labels import (clean_text, enzyme_name, metadata_text, mod_in_text, parse_acquisition, parse_enzymes, parse_int,
                          parse_label, parse_mods, parse_mz_range, parse_tolerance, read_sdrf, search_mode)

API = "https://www.ebi.ac.uk/pride/ws/archive/v3"
ROOT = Path(__file__).parent
TEMPLATE = json.loads((ROOT / "schema" / "extraction_template.json").read_text(encoding="utf-8"))
DEFAULTS = json.loads((ROOT / "schema" / "default_template.json").read_text(encoding="utf-8"))
ATOMIC = {"precursor_tolerance", "fragment_tolerance"}  # value + unit come from one source
MOD_LISTS = {("modifications", "fixed"), ("modifications", "variable")}

# ---------------------------------------------------------------- inputs


def get_json(url, retries=4):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)


class Sources:
    """Project metadata and SDRF paths: local dump first, PRIDE API otherwise."""

    def __init__(self, data: Path, cache: Path):
        self.data, self.cache = data, cache
        self.projects, self.sdrf = {}, {}
        meta = data / "pride_projects.jsonl"
        if meta.exists():
            with meta.open(encoding="utf-8") as f:
                for line in f:
                    p = json.loads(line)
                    self.projects[p["accession"]] = p
        manifest = data / "sdrf_manifest.tsv"
        if manifest.exists():
            with manifest.open(encoding="utf-8") as f:
                for row in csv.DictReader(f, delimiter="\t"):
                    if row["status"] == "ok":
                        self.sdrf.setdefault(row["accession"], []).append(data / "sdrf" / row["local_file"])

    def project(self, acc):
        if acc not in self.projects:
            self.projects[acc] = get_json(f"{API}/projects/{acc}")
        return self.projects[acc]

    def sdrf_paths(self, acc):
        if acc in self.sdrf:
            return self.sdrf[acc]
        paths = []
        for i, url in enumerate(get_json(f"{API}/files/sdrf/{acc}") or []):
            dest = self.cache / f"{acc}_{i + 1}.sdrf.tsv"
            if not dest.exists():
                self.cache.mkdir(parents=True, exist_ok=True)
                url = url.replace("ftp://ftp.pride.ebi.ac.uk/", "https://ftp.pride.ebi.ac.uk/", 1)
                urllib.request.urlretrieve(url, dest)
            paths.append(dest)
        self.sdrf[acc] = paths
        return paths

# ---------------------------------------------------------------- SDRF values


def sdrf_values(paths):
    """SDRF parameters in the extraction schema (no evidence). A field with
    several distinct SDRF values takes the first and lists all in `conflicts`."""
    cols = read_sdrf(paths)
    out = {f: None for f in TEMPLATE}
    conflicts = {}

    def pick(field, values, build):
        values = sorted(values, key=str)
        if not values:
            return
        out[field] = build(values[0])
        if len(values) > 1:
            conflicts[field] = [build(v) for v in values]

    for field, col in (("precursor_tolerance", "comment[precursor mass tolerance]"),
                       ("fragment_tolerance", "comment[fragment mass tolerance]")):
        pick(field, parse_tolerance(cols.get(col, ())), lambda t: {"value": t[0], "unit": t[1]})

    mods = parse_mods(cols.get("comment[modification parameters]", ()))
    if mods:
        strip = lambda m: {k: m[k] for k in ("name", "unimod", "site", "position")}
        out["modifications"] = {"fixed": [strip(m) for m in mods if m["type"] == "Fixed"],
                                "variable": [strip(m) for m in mods if m["type"] != "Fixed"],
                                "max_variable_mods": None}

    pick("acquisition_method", parse_acquisition(cols.get("comment[proteomics data acquisition method]", ())),
         lambda a: {"value": a})
    pick("label", parse_label(cols.get("comment[label]", ()), mods),
         lambda l: {"type": l[0], "plex": int(l[1]) if l[1] else None})

    enz = parse_enzymes(cols.get("comment[cleavage agent details]", ()))
    mc = sorted(parse_int(cols.get("comment[number of missed cleavages]", ())))
    if enz or mc:
        out["enzyme"] = {"name": enzyme_name(enz), "missed_cleavages": mc[0] if mc else None}
        if len(mc) > 1:
            conflicts["enzyme.missed_cleavages"] = mc

    pick("mz_range", parse_mz_range(cols), lambda r: {"min": r[0], "max": r[1]})
    out["species"] = species.sdrf_species(cols)
    return out, conflicts

# ---------------------------------------------------------------- PRIDE API values


def _mod(name, unimod, site=None, position="Anywhere"):
    return {"name": name, "unimod": unimod, "site": site, "position": position}


NTERM = "Any N-term"
# PRIDE "identified PTMs" (PSI-MOD or Unimod terms) -> (fixed?, schema mods). Only
# common search settings: rarer identified PTMs (biotin, GG, methyl, formyl,
# carbamyl, ...) are usually discovery results, not what was searched, so
# they stay in "unmapped" and never become the chosen value.
API_PTMS = [
    (r"^iodoacetamide derivatized|^carbamidomethyl$", True, [_mod("Carbamidomethyl", "UNIMOD:4", "C")]),
    (r"^s-carboxamidoethyl|^propionamide$", True, [_mod("Propionamide", "UNIMOD:24", "C")]),
    (r"^iodoacetic acid derivatized|^carboxymethyl$", True, [_mod("Carboxymethyl", "UNIMOD:6", "C")]),
    (r"^n-ethylmaleimide|^nethylmaleimide$", True, [_mod("Nethylmaleimide", "UNIMOD:108", "C")]),
    (r"^methylthiolated|^methylthio$", True, [_mod("Methylthio", "UNIMOD:39", "C")]),
    (r"^tmtpro|^tmt16plex|^tmt18plex", True, [_mod("TMTpro", "UNIMOD:2016", "K"), _mod("TMTpro", "UNIMOD:2016", None, NTERM)]),
    (r"^tmt", True, [_mod("TMT6plex", "UNIMOD:737", "K"), _mod("TMT6plex", "UNIMOD:737", None, NTERM)]),
    (r"^itraq8plex", True, [_mod("iTRAQ8plex", "UNIMOD:730", "K"), _mod("iTRAQ8plex", "UNIMOD:730", None, NTERM)]),
    (r"^itraq", True, [_mod("iTRAQ4plex", "UNIMOD:214", "K"), _mod("iTRAQ4plex", "UNIMOD:214", None, NTERM)]),
    (r"^monohydroxylated|^oxidation$|^l-methionine sulfoxide|^methionine oxidation", False,
     [_mod("Oxidation", "UNIMOD:35", "M")]),
    (r"acetylated residue$|^acetyl$", False, [_mod("Acetyl", "UNIMOD:1", None, "Protein N-term")]),
    (r"^phosphorylated|^phospho$", False, [_mod("Phospho", "UNIMOD:21", "S,T,Y")]),
    (r"^deamidated|^deamidation$", False, [_mod("Deamidated", "UNIMOD:7", "N,Q")]),
    (r"carboxylic acid \(gln\)|^gln->pyro-glu$", False, [_mod("Gln->pyro-Glu", "UNIMOD:28", "Q", NTERM)]),
    (r"carboxylic acid \(glu\)|^glu->pyro-glu$", False, [_mod("Glu->pyro-Glu", "UNIMOD:27", "E", NTERM)]),
]
NO_PTMS = re.compile(r"no ptms", re.I)
API_LABELS = [(r"\btmt", "TMT"), (r"itraq", "iTRAQ"), (r"silac", "SILAC"), (r"dimethyl", "Dimethyl"),
              (r"18o", "18O"), (r"label.?free|spectrum count|spectral|peptide count|\btic\b|empai|"
                               r"abundance index|nsaf|apex|ms1 intensity|swath|data-independent", "LFQ")]


def api_values(project):
    """Schema values from the structured PRIDE API fields; None when unstated.
    Modifications are never filled from the API: identified PTMs are what was
    found, not the search configuration, and "No PTMs are included in the
    dataset" says nothing about the search. They are returned for reference
    only, under "identified_ptms" (mapped where possible, raw names kept)."""
    out = {f: None for f in TEMPLATE}
    ptms = [p for p in project.get("identifiedPTMStrings") or [] if isinstance(p, dict)]
    out["identified_ptms"] = {"raw": [p.get("name") for p in ptms], "no_ptms_statement":
                              bool(ptms) and all(NO_PTMS.search(p.get("name") or "") for p in ptms)}
    if ptms and not out["identified_ptms"]["no_ptms_statement"]:
        fixed, var, unmapped = [], [], []
        for p in ptms:
            name = (p.get("name") or "").strip()
            hit = next(((fx, mods) for pat, fx, mods in API_PTMS if re.search(pat, name, re.I)), None)
            if hit:
                (fixed if hit[0] else var).extend(m for m in hit[1] if m not in fixed + var)
            elif not NO_PTMS.search(name):
                unmapped.append(name)
        out["identified_ptms"]["mapped"] = fixed + var
        out["identified_ptms"]["unmapped"] = unmapped

    quants = [q.get("name", "") if isinstance(q, dict) else str(q) for q in project.get("quantificationMethods") or []]
    quant = " ".join(quants)
    labels = [typ for pat, typ in API_LABELS if re.search(pat, quant, re.I)]
    if labels:  # an isotope/isobaric label outranks a co-listed label-free method
        typ = labels[0]
        plex = None
        if typ in ("TMT", "iTRAQ"):
            names = " ".join(p.get("name") or "" for p in ptms)
            m = re.search(rf"{typ}(\d+)plex", names, re.I) if typ == "iTRAQ" else re.search(r"tmt(\d+)plex", quant, re.I)
            plex = int(m.group(1)) if m else None
        out["label"] = {"type": typ, "plex": plex}

    exp = [e.get("name", "") if isinstance(e, dict) else str(e) for e in project.get("experimentTypes") or []]
    acq = parse_acquisition(exp + quants)
    if len(acq) == 1:
        out["acquisition_method"] = {"value": acq.pop()}
    out["species"] = species.api_species(project)
    return out

# ---------------------------------------------------------------- text values


class TextExtractor:
    def __init__(self, base, adapter, max_new):
        import torch
        from peft import PeftModel
        from transformers import AutoTokenizer

        from transformers import StoppingCriteria, StoppingCriteriaList

        import train_lora
        self.torch, self.T, self.max_new = torch, train_lora, max_new
        self.StoppingCriteria, self.StoppingCriteriaList = StoppingCriteria, StoppingCriteriaList
        self.tok = AutoTokenizer.from_pretrained(adapter)
        model = train_lora.load_model(base, torch)
        self.model = PeftModel.from_pretrained(model, adapter).merge_and_unload().eval()
        # the output schema the adapter was trained on (saved by train_lora.py beside
        # best/ and last/; older adapters were trained on extraction_template.json)
        tpl = next((p for p in (Path(adapter) / "template.json", Path(adapter).parent / "template.json")
                    if p.exists()), ROOT / "schema" / "extraction_template.json")
        self.system = train_lora.system_prompt(tpl.read_text(encoding="utf-8").strip())
        # adapters trained with the species field also read the project title and description
        self.project_text = '"species"' in tpl.read_text(encoding="utf-8")

    def _generate(self, ids, max_new):
        torch, tok = self.torch, self.tok
        n0 = ids.shape[1]

        class Loop(self.StoppingCriteria):
            """stop once the same JSON object is emitted 3 times in a row"""
            def __call__(s, input_ids, scores, **kw):
                tail = tok.decode(input_ids[0, max(n0, input_ids.shape[1] - 400):])
                return bool(LOOP.search(tail))

        with torch.no_grad():
            gen = self.model.generate(input_ids=ids, attention_mask=torch.ones_like(ids), max_new_tokens=max_new,
                                      do_sample=False, eos_token_id=self.T.turn_end(tok),
                                      pad_token_id=tok.pad_token_id,
                                      stopping_criteria=self.StoppingCriteriaList([Loop()]))
        return gen[0, n0:]

    def __call__(self, inp):
        """-> (parsed dict or None, raw output). A repetition loop (the model
        re-emitting one mod, or one mod name while walking through sites) is
        cut after the first copies, the list is closed with the schema's next
        key, and generation continues from there. Output that still does not
        parse is salvaged field by field."""
        tok = self.tok
        if not self.project_text:  # the adapter was trained on protocols + metadata only
            inp = {k: v for k, v in inp.items() if k not in ("title", "description")}
        prompt = self.T.prompt_text(tok, self.system, inp)
        out, budget = "", self.max_new
        for _ in range(4):
            ids = tok(prompt + out, add_special_tokens=False, return_tensors="pt")["input_ids"].to("cuda")
            new = self._generate(ids, budget)
            budget -= len(new)
            out += tok.decode(new, skip_special_tokens=True)
            cut = loop_cut(out)
            if cut is None or budget <= 0:
                break
            out = cut
        body = re.sub(r"^.*?</think>", "", out, flags=re.S).strip()
        try:
            return dedupe_mods(json.loads(body)), out
        except json.JSONDecodeError:
            fields = salvage_fields(body)
            return (dedupe_mods(fields), out) if fields else (None, out)


# the same mod object 3x in a row, or the same mod name 4x in a row
LOOP = re.compile(r"(\{[^{}]{5,400}\})(?:,\s*\1){2,}|(\{\"name\": (\"[^\"]+\")[^{}]*\})((?:,\s*\{\"name\": \3[^{}]*\}){3,})")
NEXT_KEY = {"fixed": '], "variable": [', "variable": '], "max_variable_mods": '}


def loop_cut(out):
    """Text up to the loop (keeping one copy, or two of a name run) plus the
    closing bracket and next schema key; None if there is no loop."""
    m = LOOP.search(out)
    if not m:
        return None
    if m.group(1):
        end = m.start() + len(m.group(1))
    else:  # name run: keep the first two objects
        second = re.match(r",\s*\{[^{}]*\}", m.group(4))
        end = m.start(4) + second.end()
    key = re.findall(r'"(fixed|variable)": \[', out[:end])
    return out[:end] + NEXT_KEY.get(key[-1] if key else "", "]")


def salvage_fields(body):
    """{field: value} for each top-level schema field whose JSON object parses
    on its own (used when the whole output is not valid JSON)."""
    out = {}
    for field in TEMPLATE:
        m = re.search(rf'"{field}"\s*:\s*\{{', body)
        if not m:
            continue
        depth, in_str, esc = 0, False, False
        for i in range(m.end() - 1, len(body)):
            c = body[i]
            if in_str:
                if esc:
                    esc = False
                elif c == "\\":
                    esc = True
                elif c == '"':
                    in_str = False
                continue
            if c == '"':
                in_str = True
            elif c == "{":
                depth += 1
            elif c == "}":
                depth -= 1
                if depth == 0:
                    try:
                        out[field] = json.loads(body[m.end() - 1:i + 1])
                    except json.JSONDecodeError:
                        pass
                    break
    return out


def dedupe_mods(pred):
    m = pred.get("modifications") if isinstance(pred, dict) else None
    if isinstance(m, dict):
        for k in ("fixed", "variable"):
            if isinstance(m.get(k), list):
                seen = []
                m[k] = [x for x in m[k] if not (x in seen or seen.append(x))]
    return pred


def protocol_stated(val, protocols):
    """The model's value for a field if its evidence quotes the protocols;
    None if the evidence is only PRIDE metadata lines (the API source covers those)."""
    if not isinstance(val, dict):
        return None
    ev = val.get("evidence")
    if not ev:  # nothing stated -> keep the explicit nulls; values without evidence -> drop
        return val if all(v in (None, []) for k, v in val.items() if k != "evidence") else None
    flat = lambda x: re.sub(r"\s+", " ", x).strip().lower()
    prot = flat(protocols)
    pieces = [flat(piece) for piece in str(ev).split(" | ") if piece.strip()]
    return val if any(piece[:80] in prot for piece in pieces) else None


TOL_PAIR = {"precursor_tolerance": "fragment_tolerance", "fragment_tolerance": "precursor_tolerance"}
REPORTER_TOL = re.compile(r"reporter|quantification method|quan\w* (?:mass )?tolerance|integration tolerance", re.I)
SEARCH_TOL = re.compile(r"precursor|parent|\bMS1?\b|peptide (?:mass )?tolerance|fragment|product|MS/MS|MS2|search", re.I)


def check_tolerance(field, prot, other):
    """Drop a protocol tolerance its evidence does not support: a zero value
    ("determined automatically"), a sentence with no tolerance context
    ("maximum peptide mass 4600 Da"), or one number given for both precursor
    and fragment from a sentence that names neither. -> (value or None, note)"""
    if not isinstance(prot, dict) or prot.get("value") is None:
        return prot, None
    try:
        if float(prot["value"]) <= 0:
            return None, f"{field}: dropped zero value"
    except (TypeError, ValueError):
        return None, f"{field}: dropped non-numeric value"
    ev = prot.get("evidence") or ""
    if REPORTER_TOL.search(ev) and not SEARCH_TOL.search(ev):
        # "the TMT sixplex quantification method ... reporter ratios with mass tolerance ±10 ppm"
        return None, f"{field}: dropped, a reporter-ion / quantification tolerance"
    fails = text_labels.supports(field, {"value": float(prot["value"]), "unit": prot.get("unit")},
                                 [{"text": prot.get("evidence") or ""}]) if prot.get("unit") in ("ppm", "Da") else []
    if "no_tolerance_context" in fails:
        return None, f"{field}: dropped, evidence is not about a tolerance"
    same_as_other = isinstance(other, dict) and other.get("value") == prot["value"] and \
        other.get("unit") == prot.get("unit") and other.get("evidence") == prot.get("evidence")
    if same_as_other and "field_keyword_missing" in fails:
        # one sentence, one number: it belongs to the tolerance the sentence names;
        # a generic "mass tolerance of 10 ppm" naming neither is the precursor's
        names_other = "field_keyword_missing" not in text_labels.supports(
            TOL_PAIR[field], {"value": float(prot["value"]), "unit": prot["unit"]}, [{"text": prot.get("evidence") or ""}])
        if field == "fragment_tolerance" or names_other:
            return None, f"{field}: dropped, the evidence sentence is about the {TOL_PAIR[field].split('_')[0]} tolerance"
    return prot, None


def check_label(prot, protocols):
    """SILAC plex from the protocol's light / medium / heavy states (null when
    fewer than two are named); the model's own plex count is unreliable."""
    if isinstance(prot, dict) and prot.get("type") == "SILAC":
        plex = text_labels._plex("SILAC", protocols)
        if plex != prot.get("plex"):
            return dict(prot, plex=plex), f"label: SILAC plex {prot.get('plex')} -> {plex} (states named in the protocol)"
    return prot, None

# ---------------------------------------------------------------- merge


def default_of(field, sub):
    d = DEFAULTS.get(field)
    if isinstance(d, dict):
        return d.get(sub)
    return d if sub == "value" else None  # scalar default, e.g. acquisition_method: "DDA"


def norm(v):
    """Comparable form: case-insensitive strings, mod lists as sets of (name, site)."""
    if isinstance(v, str):
        return v.strip().lower()
    if isinstance(v, float) and v.is_integer():
        return int(v)
    if isinstance(v, list):
        return canon_mods(v)
    return v


PRIORITY = ("protocol", "api", "sdrf")  # then the default
FIXED = ("fdr",)  # always the default (1% at PSM, peptide and protein level), never extracted


def merge_field(field, cands, protocols=""):
    # (modifications never get an API value: api_values leaves them None)
    """cands: {source: schema dict or None}. Per subfield the value comes from
    the first source in PRIORITY that states one (protocol text over the
    PRIDE API fields over the SDRF), else the default.
    -> value, source per subfield, agree (all stating sources equal; None if
    fewer than two state anything), sources that disagree with the value."""
    subs = [k for k in TEMPLATE[field] if k != "evidence"]
    cands = {s: (cands.get(s) if isinstance(cands.get(s), dict) else {}) for s in PRIORITY}
    # an empty mod list states nothing on its own (see the protocol rule below)
    has = lambda d, k: d.get(k) is not None and d.get(k) != []

    value, source = {}, {}
    units = [["value", "unit"]] if field in ATOMIC else []
    units += [[k] for k in subs if not any(k in u for u in units)]
    for unit in units:
        probe = ["value"] if field in ATOMIC else unit  # a tolerance needs its value
        src = next((s for s in PRIORITY if any(has(cands[s], k) for k in probe)), "default")
        for k in unit:
            value[k] = cands[src].get(k) if src != "default" else default_of(field, k)
            source[k] = src

    if field == "modifications":
        if "protocol" in (source["fixed"], source["variable"]):
            # the protocol states mods: its empty list means none, except for
            # mods of a lower source that the protocol text itself mentions
            # (SDRF's carbamidomethyl when it says "alkylated with iodoacetamide")
            for k in ("fixed", "variable"):
                if source[k] != "protocol":
                    lower = [s for s in PRIORITY[1:] if has(cands[s], k)]
                    kept = [m for m in (cands[lower[0]][k] if lower else []) if mentioned(m, protocols)]
                    value[k], source[k] = (kept, lower[0]) if kept else ([], "protocol")
        for k in ("fixed", "variable"):
            value[k] = value[k] or []
        if source["fixed"] != source["variable"]:
            # fixed and variable from different sources: a mod the more trusted
            # source puts in one list leaves the other source's list
            rank = lambda s: PRIORITY.index(s) if s in PRIORITY else len(PRIORITY)
            loser = "fixed" if rank(source["fixed"]) > rank(source["variable"]) else "variable"
            other = {norm([m])[0] for m in value["variable" if loser == "fixed" else "fixed"]}
            value[loser] = [m for m in value[loser] if norm([m])[0] not in other]

    stating = {s for s in PRIORITY for k in subs if has(cands[s], k)}
    # the API's identified PTMs are what was found, not what was searched: they
    # fill silent protocols but do not count as contradicting a stated one
    found_not_searched = lambda s, k: field == "modifications" and s == "api" and source[k] == "protocol"
    disagree = {s for s in PRIORITY for k in subs
                if source[k] != s and has(cands[s], k) and norm(cands[s][k]) != norm(value[k])
                and not found_not_searched(s, k)}
    agree = None if len(stating) < 2 else not disagree
    return value, source, agree, sorted(disagree, key=PRIORITY.index)


ALKYLATION = {"carbamidomethyl": r"iodoacetamide|chloroacetamide|\bI?AA\b|\bCAA\b",
              "propionamide": r"acrylamide", "nethylmaleimide": r"maleimide|\bNEM\b",
              "methylthio": r"methyl methanethiosulfonate|\bMMTS\b", "carboxymethyl": r"iodoacetic"}


def mentioned(mod, protocols):
    """Does the protocol text name this mod (or its alkylating reagent)?"""
    if not isinstance(mod, dict) or not protocols:
        return False
    key = str(mod.get("name", "")).lower().replace(" ", "")
    reagent = next((pat for k, pat in ALKYLATION.items() if key.startswith(k)), None)
    vocab = [v[0] for v in mod_parser.VOCAB.values() if v[1].lower().replace(" ", "") == key]
    return bool(mod_in_text(mod, protocols) or (reagent and re.search(reagent, protocols, re.I))
                or any(re.search(pat, protocols, re.I) for pat in vocab))


INVALID_SITE = set("BJOUXZ")
isobaric = lambda m: str(m.get("name", "")).lower().startswith(("tmt", "itraq"))
KNOWN_MODS = {v[1].lower() for v in mod_parser.VOCAB.values()} | \
    {"glu->pyro-glu", "methyl", "dimethyl", "trimethyl"}


def repair_mods(model, protocols):
    """The protocol's modification value: the model's, checked against the
    deterministic reader of the protocol's search sentences (mod_parser).
    Adds stated mods the model missed, drops model mods the protocol never
    mentions, moves a mod to the list the text assigns it to, and takes
    names/sites from the text. -> (value or None, list of repairs)"""
    parsed = mod_parser.parse(protocols)
    lists = {k: [] for k in ("fixed", "variable")}
    notes = []
    if not parsed and protocol_stated(model, protocols) is None:
        # no search sentence in the protocol and the model's evidence is only
        # metadata: the protocol says nothing about the search mods
        return None, (["no search settings in protocol"] if isinstance(model, dict) else [])
    if isinstance(model, dict):
        for k in lists:
            for m in model.get(k) or []:
                if not isinstance(m, dict):
                    continue
                um = unimod.resolve(m.get("unimod")) if m.get("unimod") else None
                um = um if um and unimod.resolve(m.get("name")) in (None, um) else unimod.resolve(m.get("name"))
                if not um:  # Unimod is the vocabulary of available modifications
                    notes.append(f"dropped {m.get('name')} (not a Unimod modification)")
                    continue
                m = dict(m, name=um["title"], unimod=um["accession"])
                if m["name"] in ("Gln->pyro-Glu", "Glu->pyro-Glu"):
                    m["site"] = "Q" if m["name"].startswith("Gln") else "E"
                elif m.get("site"):  # residues Unimod defines the mod on
                    m["site"] = ",".join(x for x in str(m["site"]).split(",")
                                         if x not in INVALID_SITE and x in unimod.allowed_sites(um)) or None
                if not mentioned(m, protocols):
                    notes.append(f"dropped {m['name']} (not in protocol)")
                    continue
                if m not in lists[k]:
                    lists[k].append(m)
    pname = lambda m: str(m.get("name", "")).lower()
    if parsed:
        read ={pname(pm) for kk in lists for pm in parsed[kk]}
        for k in lists:
            # a mod the parser knows but did not find in any search sentence was
            # not searched (e.g. Phospho from an enrichment step, TMT6plex where
            # the text says TMTpro, Glu->pyro-Glu where it says glutamine only)
            for m in [m for m in lists[k] if pname(m) in KNOWN_MODS and pname(m) not in read]:
                lists[k].remove(m)
                notes.append(f"dropped {m['name']} (not in a search sentence)")
        for k in lists:
            for pm in parsed[k]:
                where = [kk for kk in lists if any(pname(m) == pname(pm) for m in lists[kk])]
                # keep the model's more specific form ("Biotin-HPDP" over generic "Biotin")
                if not where and any(pname(m).startswith(pname(pm)) for kk in lists for m in lists[kk]):
                    continue
                if not where:
                    lists[k].append(pm)
                    notes.append(f"added {pm['name']} ({k})")
                    continue
                if where == [("variable" if k == "fixed" else "fixed")] and parsed["confident"].get(pm["name"]) \
                        and not any(pname(m) == pname(pm) for m in parsed["variable" if k == "fixed" else "fixed"]):
                    other = where[0]
                    lists[k] += [m for m in lists[other] if pname(m) == pname(pm)]
                    lists[other] = [m for m in lists[other] if pname(m) != pname(pm)]
                    notes.append(f"moved {pm['name']} to {k}")
                elif k not in where and any(pname(m) == pname(pm) for m in parsed["variable" if k == "fixed" else "fixed"]):
                    # the text puts this mod in both lists on different residues
                    # ("iTRAQ on N-term and Lys fixed", "iTRAQ on Tyr variable")
                    lists[k].append(pm)
                    notes.append(f"added {pm['name']} ({k})")
            # isobaric labels are two entries, Lys and peptide N-term: add the one the
            # model left out ("TMT ... static modification of lysine residues and
            # peptides' N termini" -> the model gave only TMT6plex (K))
            nterm = lambda m: "N-term" in str(m.get("position") or "")
            for pm in parsed[k]:
                if isobaric(pm) and any(pname(m) == pname(pm) for m in lists[k]) and \
                        not any(pname(m) == pname(pm) and nterm(m) == nterm(pm) for kk in lists for m in lists[kk]):
                    lists[k].append(dict(pm))
                    notes.append(f"added {pm['name']} ({pm['position'] if nterm(pm) else pm['site']}, {k})")
            # sites as the text gives them
            for m in lists[k]:
                same = [pm for pm in parsed[k] if pname(pm) == pname(m)] or \
                    [pm for kk in lists for pm in parsed[kk] if pname(pm) == pname(m)]
                if isobaric(m):  # the Lys entry and the N-term entry each keep their own
                    same = [pm for pm in same if nterm(pm) == nterm(m)]
                if same:
                    sites = sorted({x for pm in same for x in str(pm.get("site") or "").split(",") if x})
                    m["site"] = ",".join(sites) or None
                    m["position"] = same[0]["position"]
        for k in lists:  # one entry per name and list
            seen, out = set(), []
            for m in lists[k]:
                key = (pname(m), m.get("site"), m.get("position"))
                if key not in seen:
                    seen.add(key)
                    out.append(m)
            lists[k] = out
    # mods a modification sentence names without any role word take their usual
    # role ('modifications "carbamidomethylation (C), oxidation (M), and deamidation
    # (N/Q)"': the model put all three as fixed) unless a role sentence placed them
    placed = {pname(pm) for kk in lists for pm in (parsed or {}).get(kk) or []}
    for name, role in mod_parser.usual_roles(protocols).items():
        other = "variable" if role == "fixed" else "fixed"
        if name.lower() in placed:
            continue
        moved = [m for m in lists[other] if pname(m) == name.lower()]
        if moved:
            lists[other] = [m for m in lists[other] if pname(m) != name.lower()]
            lists[role] += moved
            notes.append(f"moved {name} to {role} (named without a role: its usual one)")
    if not lists["fixed"] and not lists["variable"]:
        # nothing protocol-stated survived: the protocol is silent on mods
        # (the model's own value may have explicitly said none: keep that)
        stated_none = isinstance(model, dict) and not parsed and \
            not (model.get("fixed") or model.get("variable")) and model.get("evidence")
        return (model if stated_none else None), notes
    ev = [e for e in ((model or {}).get("evidence") if isinstance(model, dict) else None,
                      parsed["evidence"] if parsed else None) if e]
    return {"fixed": lists["fixed"], "variable": lists["variable"],
            "max_variable_mods": (model or {}).get("max_variable_mods") if isinstance(model, dict) else None,
            "evidence": " | ".join(dict.fromkeys(ev)) or None}, notes


def extract_one(acc, sources, extractor, use_sdrf=True):
    project = sources.project(acc)
    paths = []
    if use_sdrf:
        try:
            paths = sources.sdrf_paths(acc)
        except Exception as e:  # no SDRF reachable: protocol > API > default
            print(f"{acc}: SDRF unavailable ({type(e).__name__}: {e})", file=sys.stderr)
    sdrf, conflicts = sdrf_values(paths) if paths else (None, {})
    api = api_values(project)

    inp = dict(species.texts(project), metadata=metadata_text(project))
    text, raw = (None, None)
    if extractor and (inp["sample_protocol"] or inp["data_protocol"]):
        text, raw = extractor(inp)
    protocols = f"{inp['sample_protocol']}\n{inp['data_protocol']}"
    return assemble(acc, paths, sdrf, conflicts, api, text, raw, protocols, extractor is not None,
                    {k: inp[k] for k in ("title", "description", "sample_protocol", "data_protocol")})


def check_species(model, sources):
    """The text's species value: the model's names that the text names as
    species (species.py's reading: reagents, antibodies and contaminants
    excluded), plus search-database species the model missed when its names
    are among them. A model value without text support is dropped.
    No model output at all (--no-model): species.py's own reading.
    -> (value or None, notes)"""
    if model is None:
        rec = species.label(sources)
        return ({**rec["extracted_value"], "evidence": " | ".join(e["text"] for e in rec["evidence"])}
                if rec["status"] == "reported" else None), []
    db, ctx, _, db_sents = species.read(sources)
    named = set(db) | set(ctx)
    stated = protocol_stated(model, "\n".join(sources.values())) if isinstance(model, dict) else None
    notes, names = [], []
    for n in (stated or {}).get("names") or []:
        sp = species.resolve(n) or n
        if sp not in named:
            notes.append(f"dropped {n} (not named as a searched or studied species)")
        elif sp not in names:
            names.append(sp)
    if set(names) < set(db):  # the model found some (or none) of the database's species
        notes.append(f"added from the search database sentence: {', '.join(sorted(set(db) - set(names)))}")
        evidence = [e["text"] for e in db_sents] + [(stated or {}).get("evidence") or ""]
        return {"names": sorted(db), "evidence": " | ".join(e for e in dict.fromkeys(evidence) if e)}, notes
    if not names:  # nothing text-supported (an explicit null from the model stays null)
        return None, notes
    return {"names": sorted(names), "evidence": stated.get("evidence")}, notes


def species_from_database(value, sources):
    """The text species value names a species of a search-database sentence."""
    db = species.read(sources)[0]
    return bool({species.resolve(n) or n for n in value.get("names") or []} & set(db))


ISOBARIC_MODS = {"tmt6plex", "tmt2plex", "tmtpro", "itraq4plex", "itraq8plex"}


def isobaric_tag(label, protocols):
    """The Unimod isobaric tag a project's label means: TMTpro for TMT 16/18-plex
    or a stated 304.207 Da / "TMTpro"; TMT6plex (229.163 Da) for TMT 6/10/11-plex;
    iTRAQ8plex / iTRAQ4plex by plex. None when the label is not isobaric or unclear."""
    t, plex = (label or {}).get("type"), (label or {}).get("plex")
    if t == "TMT":
        if (plex or 0) >= 16 or re.search(r"TMT\s?pro|\b304\.2\d*", protocols, re.I):
            return "TMTpro"
        return "TMT2plex" if plex == 2 else "TMT6plex"
    if t == "iTRAQ":
        if plex == 8 or re.search(r"iTRAQ[\s-]?8|\b8[\s-]?plex[\s-]?iTRAQ|\b304\.2\d*", protocols, re.I):
            return "iTRAQ8plex"
        return "iTRAQ4plex" if plex == 4 or re.search(r"\b144\.1\d*|iTRAQ[\s-]?4|\b4[\s-]?plex", protocols, re.I) else None
    return None


def harmonize_isobaric(params, protocols):
    """One isobaric tag per project, the one its label and stated mass mean: a
    TMT6plex mod in a TMTpro 16-plex project becomes TMTpro (and the duplicate
    goes), iTRAQ4plex in an iTRAQ 8-plex project becomes iTRAQ8plex."""
    tag = isobaric_tag(params["label"]["effective_value"], protocols)
    um = unimod.resolve(tag) if tag else None
    if not um:
        return
    renamed = set()
    for key in ("extracted_value", "effective_value"):
        v = params["modifications"].get(key)
        if not isinstance(v, dict):
            continue
        for role in ("fixed", "variable"):
            out = []
            for m in v.get(role) or []:
                if str(m.get("name", "")).lower() in ISOBARIC_MODS and m["name"] != um["title"]:
                    renamed.add(m["name"])
                    m = dict(m, name=um["title"], unimod=um["accession"])
                if m not in out:
                    out.append(m)
            v[role] = out
    if renamed:
        params["modifications"].setdefault("protocol_repairs", []).append(
            f"renamed {', '.join(sorted(renamed))} to {um['title']} (the project's label)")


def assemble(acc, paths, sdrf, conflicts, api, text, raw, protocols, used_model, sources=None):
    """sdrf: the SDRF values (None when the project has none or --no-sdrf).
    sources: title / description / protocols, the text species is read from."""
    sources = sources or {"sample_protocol": protocols}
    params, disagreements, metadata_only = {}, [], []
    for field in TEMPLATE:
        if field in FIXED:
            params[field] = {"extracted_value": None, "evidence": None, "extraction_status": "fixed",
                             "effective_value": DEFAULTS[field], "source": {k: "fixed" for k in DEFAULTS[field]}}
            continue
        t = (text or {}).get(field)
        prot = protocol_stated(t, protocols)
        if t is not None and prot is None:
            metadata_only.append(field)
        notes = []
        if field == "acquisition_method" and isinstance(prot, dict) and search_mode(prot.get("value")) != prot.get("value"):
            prot = dict(prot, value=search_mode(prot["value"]))  # PRM / SRM are searched as DDA
        if field == "enzyme" and isinstance(prot, dict) and prot.get("name") and enzyme_name(prot["name"]) != prot["name"]:
            prot = dict(prot, name=enzyme_name(prot["name"]))  # Lys-C + Trypsin is searched as Trypsin
        note = None
        if field in TOL_PAIR:
            prot, note = check_tolerance(field, prot, protocol_stated((text or {}).get(TOL_PAIR[field]), protocols))
        elif field == "label":
            prot, note = check_label(prot, protocols)
        if note:
            notes.append(note)
        if field == "modifications":
            # repair from the model's full answer: its evidence may cite both
            # protocol and metadata, the repair keeps only protocol-stated mods
            prot, notes = repair_mods(t if isinstance(t, dict) else prot, protocols)
        if field == "species":  # its evidence may quote the title / description
            if field in metadata_only:
                metadata_only.remove(field)
            prot, notes = check_species(t, sources)
        text_cand = prot
        if field == "species" and prot and api[field] and not species_from_database(prot, sources) \
                and any(species.resolve(n) for n in api[field]["names"]):
            # only a search-database sentence overrides the PRIDE API organisms;
            # a species the text merely studies or mentions does not
            text_cand = None
            notes.append("no search database sentence: the PRIDE API organisms are used")
        value, source, agree, against = merge_field(
            field, {"protocol": text_cand, "api": api[field], "sdrf": (sdrf or {}).get(field)}, protocols)
        stated = isinstance(prot, dict) and any(v not in (None, []) for k, v in prot.items() if k != "evidence")
        params[field] = {
            # what the protocol text reports (the extraction); null when it reports nothing
            "extracted_value": {k: v for k, v in prot.items() if k != "evidence"} if stated else None,
            "evidence": (prot or {}).get("evidence") if stated else None,
            "extraction_status": "reported" if stated else "not_reported",
            # fallback completion, kept apart from the extraction
            "api_value": api[field],
            "sdrf_value": (sdrf or {}).get(field),
            "effective_value": value, "source": source,
            "agree": agree, "disagree_with": against}
        if field == "modifications":
            params[field]["api_identified_ptms"] = api.get("identified_ptms")  # reference only, never a value
        if field == "species":  # the FASTA to search: UniProt reference proteome per species
            params[field]["fasta"] = species.fasta(value["names"], (prot or {}).get("evidence"))
        if notes:
            params[field]["protocol_repairs"] = notes
        if agree is False:
            disagreements.append(field)
    harmonize_isobaric(params, protocols)
    rec = {"accession": acc, "text_extracted": text is not None, "parameters": params,
           "disagreements": disagreements}
    if sdrf is not None:
        rec["sdrf_files"] = [p.name for p in paths]
    if metadata_only:
        rec["model_metadata_only"] = metadata_only  # model values whose evidence was only API lines
    if conflicts:
        rec["sdrf_conflicts"] = conflicts
    if used_model and text is None and raw is not None:
        rec["text_raw_output"] = raw  # model output that was not valid JSON
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("accessions", nargs="*", help="PXD accessions")
    ap.add_argument("--split", choices=["train", "val", "test"], help="run on every PXD of this label split")
    ap.add_argument("--limit", type=int, help="first N accessions only")
    ap.add_argument("--adapter", default="runs/granite-species-v6/best")
    ap.add_argument("--model", default="models/granite-4.2-3b")
    ap.add_argument("--max-new", type=int, default=2048)
    ap.add_argument("--no-model", action="store_true", help="no LLM: protocol parser + API + defaults only")
    ap.add_argument("--no-sdrf", action="store_true",
                    help="do not use SDRF files as the third fallback (protocol > API > default)")
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="-", help="JSONL output path (- = stdout)")
    args = ap.parse_args()

    accs = [a.upper() for a in args.accessions]
    if args.split:
        with open(Path(args.data) / "labels" / f"{args.split}.jsonl", encoding="utf-8") as f:
            accs += [json.loads(line)["accession"] for line in f]
    accs = accs[:args.limit] if args.limit else accs
    if not accs:
        ap.error("give PXD accessions or --split")

    sources = Sources(Path(args.data), Path(args.data) / "sdrf_cache")
    extractor = None if args.no_model else TextExtractor(args.model, args.adapter, args.max_new)
    done = set()
    if args.out != "-" and Path(args.out).exists():  # resume: skip PXDs already written without error
        with open(args.out, encoding="utf-8") as f:
            kept = [line for line in f if line.strip() and "error" not in json.loads(line)]
        done = {json.loads(line)["accession"] for line in kept}
        with open(args.out, "w", encoding="utf-8") as f:
            f.writelines(kept)
        if done:
            print(f"resuming: {len(done)} already done", file=sys.stderr)
    accs = [a for a in accs if a not in done]
    out = sys.stdout if args.out == "-" else open(args.out, "a", encoding="utf-8")
    for i, acc in enumerate(accs, 1):
        try:
            rec = extract_one(acc, sources, extractor, not args.no_sdrf)
        except Exception as e:  # keep going; report the failure in the output
            rec = {"accession": acc, "error": f"{type(e).__name__}: {e}"}
        out.write(json.dumps(rec, ensure_ascii=False) + "\n")
        out.flush()
        if out is not sys.stdout:
            print(f"[{i}/{len(accs)}] {acc} text={rec.get('text_extracted')} "
                  f"disagree={rec.get('disagreements')}{' ERROR ' + rec['error'] if 'error' in rec else ''}",
                  file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
