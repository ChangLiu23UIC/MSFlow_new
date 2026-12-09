#!/usr/bin/env python3
"""Which species' proteins a PRIDE project searched (and so which FASTA to use).

Reads species from text: the project title / description and the sample /
data processing protocols. A species named in a search-database sentence
("searched against the UniProt human database", "Homo sapiens (UP000005640)")
is the searched species; without one, the species the text studies (title,
description, samples: "mouse liver", "HeLa cells") stands in. Species named
only as reagents are ignored: antibodies ("rabbit anti-", "goat serum"),
sera and albumins, enzymes and their source organisms (porcine trypsin, Glu-C
from Staphylococcus aureus V8), recombinant expression hosts, protein
standards and contaminant databases (human keratins, cRAP).

Species are binomials ("Homo sapiens"); a strain or subspecies is read as its
species. The vocabulary is PRIDE's organism list (schema/species_vocab.tsv,
NCBI taxonomy ids, built with --build-vocab) plus common names ("human",
"mice", "yeast"), cell lines (HeLa, HEK293, CHO, ...) and UniProt reference
proteome ids.

Used by text_labels.py (training labels, field "species") and extract.py
(checks the model's species, PRIDE API / SDRF fallbacks, the FASTA to use).

    python species.py --build-vocab            # schema/species_vocab.tsv from data/pride_projects.jsonl
    python species.py PXD000561 PXD002411      # what the text says, per project
"""
import argparse
import collections
import csv
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).parent
VOCAB_PATH = ROOT / "schema" / "species_vocab.tsv"
PROTEOME_CACHE = ROOT / "data" / "uniprot_proteomes.json"
MAX_DESCRIPTION = 3000  # characters of the project description in the model input (p99 ~2700)

# common names and cell lines: (pattern, species, NCBI taxid), matched case-insensitively
# except inside (?-i:...). Multi-word names come first: each match is masked
# before the next pattern runs.
_CS = lambda p: f"(?-i:{p})"
COMMON = [
    (r"mouse-ear cress", "Arabidopsis thaliana", 3702),
    (r"fission yeasts?|\bS\.\s?pombe\b", "Schizosaccharomyces pombe", 4896),
    (r"Canis (?:lupus )?familiaris|\bdogs?\b|\bcanine\b", "Canis lupus familiaris", 9615),
    (r"guinea pigs?", "Cavia porcellus", 10141),
    (r"Sus scrofa(?: domesticus)?|\bpigs?\b|\bpiglets?\b|\bporcine\b|\bswine\b", "Sus scrofa", 9823),
    (r"Chinese hamsters?|" + _CS(r"\bCHO(?:-K1|-S|-DG44)?\b"), "Cricetulus griseus", 10029),
    (r"(?:golden|Syrian) hamsters?", "Mesocricetus auratus", 10036),
    (r"cynomolgus|crab-eating macaques?", "Macaca fascicularis", 9541),
    (r"\brhesus\b|\bmacaques?\b", "Macaca mulatta", 9544),
    (r"fruit ?fl(?:y|ies)", "Drosophila melanogaster", 7227),
    (r"\bzebrafish\b", "Danio rerio", 7955),
    # the methylotrophic yeast is still mostly called Pichia pastoris (GS115: UP000000314)
    (r"Pichia pastoris|Komagataella (?:phaffii|pastoris)|\bP\.\s?pastoris\b", "Komagataella phaffii", 460519),
    # fungi with an older (teleomorph) name still in PRIDE / UniProt: one species
    (r"Neosartorya fumigata|Aspergillus fumigatus|\bA\.\s?fumigatus\b", "Aspergillus fumigatus", 746128),
    (r"Emericella nidulans|Aspergillus nidulans|\bA\.\s?nidulans\b", "Aspergillus nidulans", 162425),
    (r"Botryotinia fuckeliana|Botrytis cinerea|\bB\.\s?cinerea\b", "Botrytis cinerea", 40559),
    (r"Gibberella zeae|Fusarium graminearum|\bF\.\s?graminearum\b", "Fusarium graminearum", 5518),
    (r"Magnaporthe oryzae|Pyricularia oryzae|\bM\.\s?oryzae\b", "Pyricularia oryzae", 318829),
    (r"SARS-?CoV-?2|2019-nCoV|severe acute respiratory syndrome coronavirus 2", "Severe acute respiratory syndrome coronavirus 2", 2697049),
    (r"\bHIV-?1\b", "Human immunodeficiency virus 1", 11676),
    (r"\bhumans?\b|\bpatients?\b|healthy (?:donors?|volunteers?|individuals|subjects)", "Homo sapiens", 9606),
    (r"\bmice\b|\bmouse\b|\bmurine\b", "Mus musculus", 10090),
    (r"\brats?\b", "Rattus norvegicus", 10116),
    (r"\bbovine\b|\bcattle\b|\bcows?\b", "Bos taurus", 9913),
    (r"\bchickens?\b|\bchicks?\b", "Gallus gallus", 9031),
    (r"\bhorses?\b|\bequine\b", "Equus caballus", 9796),
    (r"\bsheep\b|\bovine\b", "Ovis aries", 9940),
    (r"\bgoats?\b|\bcaprine\b", "Capra hircus", 9925),
    (r"\brabbits?\b", "Oryctolagus cuniculus", 9986),
    (r"\brice\b", "Oryza sativa", 4530),
    (r"\bmaize\b", "Zea mays", 4577),
    (r"\bwheat\b", "Triticum aestivum", 4565),
    (r"\bsoybeans?\b", "Glycine max", 3847),
    (r"\btomato(?:es)?\b", "Solanum lycopersicum", 4081),
    (r"\bpotato(?:es)?\b", "Solanum tuberosum", 4113),
    (r"\btobacco\b", "Nicotiana tabacum", 4097),
    # cell lines
    (_CS(r"\b(?:HeLa|HEK[- ]?293\w*|293T|U-?2 ?OS|MCF-?7|MCF-?10A|A549|Jurkat|K-?562|HCT-?116|HepG-?2|Huh-?7\w*|Caco-?2|"
         r"SH-?SY5Y|THP-?1|U-?937|HL-?60|MDA-MB-\d+|LNCaP|PC-?3|DU-?145|HAP-?1|RPE-?1|HT-?29|SW-?480|SW-?620|IMR-?90|"
         r"HUVECs?|Expi293\w*|T-?47D|Calu-?3|HaCaT|MOLT-?4|OVCAR-?\d|SK-?OV-?3|U-?87\w*|U-?251|HT-?1080)\b"),
     "Homo sapiens", 9606),
    (_CS(r"\b(?:NIH[- ]?3T3|3T3-L1|RAW ?264\.7|C2C12|Neuro-?2a|N2a|MC38|B16(?:-?F10)?|CT26|4T1|J774(?:A\.1)?|"
         r"Hepa ?1-?6|MEFs?)\b"), "Mus musculus", 10090),
    (_CS(r"\b(?:PC-?12|H9c2|INS-?1E?)\b"), "Rattus norvegicus", 10116),
    (_CS(r"\b(?:Vero(?: E6)?|COS-?7)\b"), "Chlorocebus sabaeus", 60711),
    (_CS(r"\bMDCK\b"), "Canis lupus familiaris", 9615),
    (_CS(r"\bSf-?9\b|\bSf-?21\b"), "Spodoptera frugiperda", 7108),
    # generic "yeast" last: dropped when the text names another yeast (Candida, Pichia, ...)
    (r"(?:budding |baker'?s )?\byeasts?\b", "Saccharomyces cerevisiae", 4932),
]
COMMON_RE = [(re.compile(p, re.I), name) for p, name, _ in COMMON]
GENERIC_YEAST = COMMON_RE[-1][0]
YEAST_GENERA = re.compile(r"^(?:Candida|Pichia|Komagataella|Kluyveromyces|Cryptococcus|Schizosaccharomyces|Yarrowia|"
                          r"Nakaseomyces|Zygosaccharomyces|Debaryomyces|Ogataea|Lachancea|Torulaspora|Brettanomyces|"
                          r"Dekkera|Hanseniaspora|Saccharomyces|Metschnikowia|Rhodotorula|Malassezia|Wickerhamomyces) ")
# a genus named alone ("Drosophila S2 cells") is its model species, unless a binomial follows
GENUS_ONLY = {"Drosophila": "Drosophila melanogaster", "Arabidopsis": "Arabidopsis thaliana", "Xenopus": "Xenopus laevis"}

# UniProt reference proteomes named in text, and used for the FASTA of common species
PROTEOMES = {"Homo sapiens": "UP000005640", "Mus musculus": "UP000000589", "Rattus norvegicus": "UP000002494",
             "Saccharomyces cerevisiae": "UP000002311", "Escherichia coli": "UP000000625",
             "Arabidopsis thaliana": "UP000006548", "Danio rerio": "UP000000437",
             "Drosophila melanogaster": "UP000000803", "Caenorhabditis elegans": "UP000001940",
             "Bos taurus": "UP000009136", "Sus scrofa": "UP000008227", "Gallus gallus": "UP000000539",
             "Schizosaccharomyces pombe": "UP000002485", "Komagataella phaffii": "UP000000314",
             "Aspergillus fumigatus": "UP000002530"}

# species named as reagents, not samples: masked before matching
_ANIMALS = r"human|mouse|mice|rabbit|rat|goat|chicken|sheep|donkey|bovine|hamster|guinea pig|llama|alpaca|camel|horse|pig|porcine"
REAGENTS = re.compile(
    rf"\banti-?\s?(?:{_ANIMALS})\b|"
    rf"\b(?:{_ANIMALS})\s+(?:\w+[\s-]){{0,2}}?(?:anti\b|anti-|\(\w+\)\s*(?:IgG|IgM)|monoclonal|polyclonal|IgG|IgM|IgY|immunoglobulin|antibod|antiser)|"
    r"(?:fetal|foetal|newborn) (?:bovine|calf) serum|\b(?:calf|goat|donkey|horse|sheep|chicken) serum\b|"
    r"\b(?:human|bovine|rabbit|chicken)\s+serum albumin|"
    r"\b(?:porcine|bovine|pig)\s+(?:\w+\s){0,3}?(?:trypsin|pepsin|chymotrypsin|elastase|pancrea\w*)|"
    r"(?:trypsin|pepsin|chymotrypsin|elastase)[^.;]{0,30}?(?:from|of)\s+(?:porcine|bovine|pig)\w*(?:\s+pancrea\w*)?|"
    r"\((?:porcine|bovine)\)|"
    r"(?:human|sheep|bovine)\s+(?:hair\s+|skin\s+|epidermal\s+)?keratins?|"
    r"\b(?:bovine|horse|equine|chicken|hen(?:'s)? egg|yeast|rabbit)\s+(?:\w+[\s-]){0,2}?(?:myoglobin|cytochrome|ovalbumin|"
    r"lysozyme|carbonic anhydrase|enolase|alcohol dehydrogenase|(?:alpha|beta|α|β)-?(?:casein|lactalbumin|lactoglobulin|galactosidase)|"
    r"casein|phosphorylase|transferrin|fetuin|insulin|ubiquitin|thyroglobulin|aldolase|catalase|hemoglobin|ADH)|"
    r"human[- ](?:\w+[- ])?(?:pathogens?|parasites?|commensals?|isolates?|infections?|hosts?|\w*bacteri\w*|microb\w*|metagenom\w*|gut|feces|fecal|faecal|stool|cases?|diseases?|disorders?)\b|"
    r"yeast (?:extract|nitrogen base|two-hybrid|2-hybrid|tRNA)|salmon sperm|herring sperm|"
    r"horseradish|tobacco etch virus|non-?human|humani[sz]ed|human[- ]readable|"
    r"Staphylococcus aureus (?:strain )?V-?8|V-?8 protease|Protein [AG] from \w+ \w+|"
    r"(?:Lysobacter|Achromobacter|Pseudomonas fragi|Clostridium histolyticum|Flavobacterium meningosepticum|"
    r"Elizabethkingia|Streptomyces (?:griseus|avidinii)|Aequorea victoria|Tritirachium album|Engyodontium album|"
    r"Armillaria mellea|Grifola frondosa|Bacillus licheniformis)\w*(?: \w+)?|"
    r"(?:expressed|produced|purified) (?:\w+ ){0,2}?(?:in|from) (?:E\. ?coli|Escherichia coli)(?: \w+)?",
    re.I)
# contaminant databases: the clause after "contaminants" / "cRAP" (often a list of species' proteins)
CONTAMINANTS = re.compile(r"\b(?:contaminants?|contamination|cRAP)\b(?:[^.;()]{0,60}\([^)]{0,300}\)|[^.;]{0,80})", re.I)

# a search-database sentence ("Proteome Discoverer" and "the proteome of ..." are not)
DB_CUE = re.compile(r"data ?bases?\b|\bfasta\b|uniprot|swiss-?prot|trembl|refseq|ensembl|\bNCBI|\bIPI\b|"
                    r"search(?:ed|es|ing)?\s+(?:\w+\s){0,3}?against|(?:matched|compared|queried) against|"
                    r"reference proteome|proteome (?:database|fasta|ID|sequences?|file)|UP\d{9}|"
                    r"protein sequences|sequence (?:library|collection|file)", re.I)
REVIEWED = re.compile(r"swiss-?prot|reviewed", re.I)
UNREVIEWED = re.compile(r"trembl|unreviewed", re.I)
COMMUNITY = re.compile(r"metaproteom|metagenom|microbiom|microbiota|microbial communit|environmental sample|"
                       r"\bsoil\b|sediment|seawater|wastewater|sludge", re.I)

# ---------------------------------------------------------------- vocabulary

NOT_SPECIES = re.compile(r"virus|phage|viroid|metagenome|environmental|samples?\b|microbio|\bgut\b|\bsoil\b|"
                         r"^(?:recombinant|synthetic|unidentified|uncultured|mixed|other)\b", re.I)


def binomial(name):
    """'Escherichia coli str. k-12 (strain k12)' -> 'Escherichia coli'; None if not Genus species."""
    base = re.sub(r"\s*\(.*$", "", str(name or "")).strip()
    if NOT_SPECIES.search(base):
        return None
    m = re.match(r"([A-Z][a-z]+)\s+([a-z][a-z-]{2,})\b", base[:1].upper() + base[1:])
    if not m or m.group(2) in ("sp", "spp", "environmental", "metagenome", "bacterium", "virus", "group", "cf", "aff"):
        return None
    return f"{m.group(1)} {m.group(2)}"


def build_vocab(projects=ROOT / "data" / "pride_projects.jsonl", out=VOCAB_PATH):
    """schema/species_vocab.tsv: species (binomial), NCBI taxid (of the
    species-level PRIDE entry, empty if PRIDE only lists strains), projects."""
    n, taxid = collections.Counter(), {}
    with open(projects, encoding="utf-8") as f:
        for line in f:
            seen = set()
            for o in json.loads(line).get("organisms") or []:
                b = binomial(o.get("name"))
                if not b or b in seen:
                    continue
                seen.add(b)
                n[b] += 1
                acc = str(o.get("accession") or "")
                base = re.sub(r"\s*\(.*$", "", o.get("name") or "").strip().lower()
                if base == b.lower() and re.search(r"\d+$", acc):
                    taxid[b] = int(re.search(r"\d+$", acc).group(0))
    for _, sp, tid in COMMON:
        n.setdefault(sp, 0)
        taxid[sp] = tid  # curated: the species-level id
    with open(out, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["species", "taxid", "projects"])
        for sp, c in sorted(n.items(), key=lambda t: (-t[1], t[0])):
            w.writerow([sp, taxid.get(sp, ""), c])
    return len(n)


_VOCAB = None


def vocab():
    """{species: (taxid or None, projects)} and {(initial, epithet): species} for 'E. coli'."""
    global _VOCAB
    if _VOCAB is None:
        sp = {}
        with open(VOCAB_PATH, encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sp[row["species"]] = (int(row["taxid"]) if row["taxid"] else None, int(row["projects"]))
        abbrev = collections.defaultdict(list)  # most common species first
        for name, (_, c) in sorted(sp.items(), key=lambda t: -t[1][1]):
            g, e = name.split(" ", 1)
            abbrev[(g[0], e)].append(name)
        _VOCAB = sp, dict(abbrev)
    return _VOCAB


CANONICAL = {tid: name for _, name, tid in COMMON}
COMMON_TAXID = {name: tid for _, name, tid in COMMON}


def canonical(name):
    """The curated name of a species with several names (same taxid, or a
    synonym in COMMON: 'Neosartorya fumigata' -> 'Aspergillus fumigatus')."""
    if not name:
        return name
    if taxid_of(name) in CANONICAL:
        return CANONICAL[taxid_of(name)]
    return next((sp for rx, sp in COMMON_RE[:-1] if " " in name and rx.fullmatch(name)), name)


def taxid_of(name):
    return vocab()[0].get(name, (None, 0))[0] or COMMON_TAXID.get(name)

# ---------------------------------------------------------------- mentions


def _mask(text, pattern):
    return pattern.sub(lambda m: " " * len(m.group(0)), text)


def mentions(text):
    """[(species, start, end, generic)] named in text, reagent / contaminant
    mentions excluded; generic: the bare word "yeast" (see read)."""
    sp, abbrev = vocab()
    t = _mask(_mask(text, REAGENTS), CONTAMINANTS)
    out = []
    for m in re.finditer(r"UP\d{9}(?!\d)", t):
        name = next((s for s, up in PROTEOMES.items() if up == m.group(0)), None)
        if name:
            out.append((name, m.start(), m.end(), False))
    for rx, name in COMMON_RE:
        for m in rx.finditer(t):
            out.append((name, m.start(), m.end(), rx is GENERIC_YEAST))
        t = _mask(t, rx)
    # overlapping (lookahead) so "Uniprot Mus musculus" still finds "Mus musculus";
    # the epithet may be capitalised ("Bos Taurus taxonomies")
    before = t
    for m in list(re.finditer(r"(?=\b([A-Z][a-z]+)\s+([A-Za-z][a-z-]{2,})\b)", t)):
        name = f"{m.group(1)} {m.group(2).lower()}"
        end = m.end(2)
        if name in sp and t[m.start():end] == before[m.start():end]:  # not inside a match already taken
            out.append((canonical(name), m.start(), end, False))
            t = t[:m.start()] + " " * (end - m.start()) + t[end:]
    for m in re.finditer(r"\b([A-Z])\.\s?([a-z][a-z-]{2,})\b", t):
        names = abbrev.get((m.group(1), m.group(2)))
        if names:  # "B. canis": the Brucella or Babesia the text names, else the most common
            name = next((n for n in names if re.search(rf"\b{n.split()[0]}\b", text)), names[0])
            out.append((name, m.start(), m.end(), False))
    for m in re.finditer(r"\b(" + "|".join(GENUS_ONLY) + r")\b", t):  # binomials are masked by now
        out.append((GENUS_ONLY[m.group(1)], m.start(), m.end(), False))
    return sorted(out, key=lambda x: x[1])


def resolve(name):
    """A species name as written (model output, PRIDE API, SDRF: 'homo sapiens',
    'Homo sapiens (human)', 'human', 'E. coli K-12', 'NCBITaxon:9606') -> species or None."""
    s = str(name or "").strip()
    m = re.fullmatch(r"(?:NCBITaxon|NEWT|taxid)?:?\s*(\d+)", s, re.I)
    if m:
        tid = int(m.group(1))
        return CANONICAL.get(tid) or next((sp for sp, (t, _) in vocab()[0].items() if t == tid), None)
    b = binomial(s)
    if b and b in vocab()[0]:
        return canonical(b)
    found = [x for x in mentions(s) if not x[3]] or mentions(s)
    return found[0][0] if found else b

# ---------------------------------------------------------------- labels


def texts(project):
    """The project's text sources, as the model sees them (description truncated)."""
    from build_labels import clean_text
    return {"title": clean_text(project.get("title")),
            "description": clean_text(project.get("projectDescription"))[:MAX_DESCRIPTION],
            "sample_protocol": clean_text(project.get("sampleProcessingProtocol")),
            "data_protocol": clean_text(project.get("dataProcessingProtocol"))}


def _sentence(text, start, end):
    from text_labels import sent_span
    return sent_span(text, start, end)


def read(sources):
    """sources: {name: text}. -> (database species, context species, evidence per
    species {species: [span]}, database sentences); spans carry their source.
    The bare word "yeast" is dropped when the text names another yeast."""
    db, ctx, ev, db_sents = [], [], collections.defaultdict(list), []
    found = {src: mentions(text or "") for src, text in sources.items()}
    other_yeast = any(YEAST_GENERA.match(x[0]) and x[0] != "Saccharomyces cerevisiae"
                      for ms in found.values() for x in ms)
    for src, text in sources.items():
        for name, a, b, generic in found[src]:
            if generic and other_yeast:
                continue
            s = dict(_sentence(text, a, b), source=src)
            # (not "an integrated CHO glycan database": a glycan library, not the protein search database)
            in_db = bool(DB_CUE.search(s["text"])) and src != "title" and \
                not re.match(r"[\s-]+(?:N-|O-)?glyc", text[b:b + 12], re.I)
            (db if in_db else ctx).append(name)
            if s not in ev[name]:
                ev[name].append(s)
            if in_db and s not in db_sents:
                db_sents.append(s)
    order = lambda xs: list(dict.fromkeys(xs))
    return order(db), order(ctx), ev, db_sents


def label(sources):
    """Field record (text_labels shape) for species:
    reported      species named in a search-database sentence, else the one species the text studies
    needs_review  several species and no database sentence naming them; or a microbial community
    not_reported  no species in the text."""
    db, ctx, ev, db_sents = read(sources)
    rec = {"status": None, "extracted_value": None, "evidence": [], "reasons": [],
           "candidates": [{"value": {"names": [n]}, "evidence": ev[n], "scope": "database" if n in db else "context"}
                          for n in dict.fromkeys(db + ctx)]}
    names = db or ctx
    if db:
        rec["reasons"].append("search_database_sentence")
        evidence = [s for s in db_sents if any(s in ev[n] for n in db)]
    elif len(ctx) == 1:
        rec["reasons"].append("studied_species")
        evidence = ev[ctx[0]][:2]
    else:
        names = []
        evidence = []
    if names:
        rec.update(status="reported", extracted_value={"names": sorted(names)}, evidence=evidence)
        return rec
    joined = "\n".join(t or "" for t in sources.values())
    if ctx:
        rec["status"] = "needs_review"
        rec["reasons"].append("several_species_without_database_sentence")
    elif COMMUNITY.search(joined):
        rec["status"] = "needs_review"
        rec["reasons"].append("microbial_community")
    else:
        rec["status"] = "not_reported"
        rec["reasons"].append("no_species_in_text")
    return rec


def same(a, b):
    """Two species values ({"names": [...]}) name the same species."""
    norm = lambda v: sorted({resolve(n) or str(n).lower() for n in (v or {}).get("names") or []})
    return norm(a) == norm(b)

# ---------------------------------------------------------------- API / SDRF values


def api_species(project):
    """{"names": [...]} from the PRIDE API organisms (None if none named)."""
    names = [resolve(o.get("name")) or re.sub(r"\s*\(.*$", "", o.get("name") or "").strip()
             for o in project.get("organisms") or [] if isinstance(o, dict) and o.get("name")]
    names = [n for n in dict.fromkeys(names) if n]
    return {"names": names} if names else None


def sdrf_species(cols):
    """{"names": [...]} from SDRF characteristics[organism] (read_sdrf columns)."""
    names = [resolve(v) or v for v in sorted(cols.get("characteristics[organism]", ()))]
    names = [n for n in dict.fromkeys(names) if n]
    return {"names": names} if names else None

# ---------------------------------------------------------------- FASTA


def _get(url):
    req = urllib.request.Request(url, headers={"Accept": "text/plain"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8")


def reference_proteome(name, taxid=None):
    """UniProt reference proteome id for a species (cached in data/), or None."""
    if name in PROTEOMES:
        return PROTEOMES[name]
    cache = json.loads(PROTEOME_CACHE.read_text(encoding="utf-8")) if PROTEOME_CACHE.exists() else {}
    if name in cache:
        return cache[name]
    q = f"taxonomy_id:{taxid} AND reference:true" if taxid else f'organism_name:"{name}" AND reference:true'
    try:
        rows = _get("https://rest.uniprot.org/proteomes/search?format=tsv&fields=upid&size=1&query="
                    + urllib.parse.quote(q)).strip().splitlines()
    except Exception:  # offline: no proteome id, the FASTA falls back to a taxonomy query
        return None
    cache[name] = rows[1].strip() if len(rows) > 1 else None
    PROTEOME_CACHE.parent.mkdir(parents=True, exist_ok=True)
    PROTEOME_CACHE.write_text(json.dumps(cache, indent=1, sort_keys=True), encoding="utf-8")
    return cache[name]


def fasta(names, evidence=None, online=True):
    """The FASTA to search for these species: per species its taxid, UniProt
    reference proteome and a download URL; Swiss-Prot only (reviewed) when the
    evidence says so."""
    reviewed = bool(evidence and REVIEWED.search(evidence) and not UNREVIEWED.search(evidence))
    out = []
    for n in names or []:
        sp = resolve(n) or n
        tid = taxid_of(sp)
        up = reference_proteome(sp, tid) if online else PROTEOMES.get(sp)
        q = f"proteome:{up}" if up else (f"taxonomy_id:{tid}" if tid else f'organism_name:"{sp}"')
        if reviewed:
            q += " AND reviewed:true"
        out.append({"species": sp, "taxid": tid, "proteome": up, "reviewed_only": reviewed,
                    "url": "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=" + urllib.parse.quote(q)})
    return out

# ---------------------------------------------------------------- CLI


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("accessions", nargs="*")
    ap.add_argument("--build-vocab", action="store_true")
    ap.add_argument("--data", default="data")
    args = ap.parse_args()
    if args.build_vocab:
        print(f"{build_vocab(Path(args.data) / 'pride_projects.jsonl')} species -> {VOCAB_PATH}")
        return
    sys.path.insert(0, str(ROOT))
    from extract import Sources
    sources = Sources(Path(args.data), Path(args.data) / "sdrf_cache")
    for acc in args.accessions:
        p = sources.project(acc.upper())
        rec = label(texts(p))
        print(json.dumps({"accession": acc, "status": rec["status"], "value": rec["extracted_value"],
                          "reasons": rec["reasons"], "evidence": [e["text"][:200] for e in rec["evidence"]],
                          "api": api_species(p)}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
