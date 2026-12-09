#!/usr/bin/env python3
"""Deterministic reader for the modification settings stated in a protocol.

Finds search-settings sentences ("... were set as variable modifications"),
recognises each modification named there (common and rarer ones: biotin,
formyl, methyl/dimethyl/trimethyl, iTRAQ/TMT at N-term, SILAC labels, ...),
its residues/terminus when the text gives them, and whether it is fixed or
variable from the nearest fixed/static vs variable/dynamic keyword.

extract.py uses it to repair the model's protocol value: add stated mods the
model missed, drop model mods the protocol never mentions, put a mod in the
list the text assigns it to, and canonicalise names/sites.
"""
import re

import unimod

AA = {"alanine": "A", "arginine": "R", "asparagine": "N", "aspartic": "D", "aspartate": "D", "cysteine": "C",
      "glutamine": "Q", "glutamic": "E", "glutamate": "E", "glycine": "G", "histidine": "H", "isoleucine": "I",
      "leucine": "L", "lysine": "K", "methionine": "M", "phenylalanine": "F", "proline": "P", "serine": "S",
      "threonine": "T", "tryptophan": "W", "tyrosine": "Y", "valine": "V",
      "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "gln": "Q", "glu": "E", "gly": "G", "his": "H",
      "ile": "I", "leu": "L", "lys": "K", "met": "M", "phe": "F", "pro": "P", "ser": "S", "thr": "T", "trp": "W",
      "tyr": "Y", "val": "V"}
AA_WORD = r"\b(?:" + "|".join(sorted(AA, key=len, reverse=True)) + r")(?:ines?|s)?\b"

# key: (text pattern, unimod name, unimod id, default site, default position, fixed by default)
VOCAB = {
    "carbamidomethyl": (r"carbamidomethyl\w*|carbamido-methyl\w*|carboxy-?amidomethyl\w*|carbidomethyl\w*|"
                        r"carbomidomethyl\w*|\bCAM\b(?!-)",
                        "Carbamidomethyl", "UNIMOD:4", "C", "Anywhere", True),
    "propionamide": (r"propionamide\w*", "Propionamide", "UNIMOD:24", "C", "Anywhere", True),
    "nethylmaleimide": (r"N-?ethylmaleimide|\bNEM\b", "Nethylmaleimide", "UNIMOD:108", "C", "Anywhere", True),
    "methylthio": (r"methylthio\w*|\bdithiomethyl\w*|\bMMTS\b", "Methylthio", "UNIMOD:39", "C", "Anywhere", True),
    "carboxymethyl": (r"(?<!amido)carboxymethyl\w*", "Carboxymethyl", "UNIMOD:6", "C", "Anywhere", True),
    "tmtpro": (r"TMT\s?pro\w*|TMT1[68]\w*", "TMTpro", "UNIMOD:2016", "K", "Anywhere", True),
    "tmt": (r"\bTMT(?!\s?pro)(?:\s?-?\d+\s?-?plex|\d+)?\w*|tandem mass tag", "TMT6plex", "UNIMOD:737", "K", "Anywhere", True),
    "itraq8": (r"iTRAQ\s?8\w*|\b8\s?-?plex[\s-]?iTRAQ", "iTRAQ8plex", "UNIMOD:730", "K", "Anywhere", True),
    "itraq": (r"(?<!8plex-)(?<!8-plex-)(?<!8plex )(?<!8-plex )iTRAQ(?!\s?8)\w*", "iTRAQ4plex", "UNIMOD:214", "K", "Anywhere", True),
    "oxidation": (r"(?<!di)(?<!tri)(?<!di-)(?<!tri-)ox[iy]dation|(?<!di)(?<!tri)(?<!di-)(?<!tri-)oxidi[sz]ed|\bMetO\b|sulfoxide|hydroxylation|hydroxylated",
                  "Oxidation", "UNIMOD:35", "M", "Anywhere", False),
    "acetyl": (r"acetylation|acetylated|\bacetyl\b", "Acetyl", "UNIMOD:1", None, "Protein N-term", False),
    "phospho": (r"phosphorylation|phosphorylated|\bphospho\b", "Phospho", "UNIMOD:21", "S,T,Y", "Anywhere", False),
    "deamidated": (r"deamidation|deamidated|deamidates", "Deamidated", "UNIMOD:7", "N,Q", "Anywhere", False),
    "citrullination": (r"citrullinat\w*", "Deamidated", "UNIMOD:7", "R", "Anywhere", False),
    "pyro": (r"pyro-?glu\w*|pyroglutam\w*|pyro-carbamidomethyl|cycli[sz]ation of (?:N-terminal )?(?:glutamine|gln)",
             "Gln->pyro-Glu", "UNIMOD:28", "Q", "Any N-term", False),
    "biotin": (r"biotinylation|biotinylated|\bbiotin\b", "Biotin", "UNIMOD:3", "K", "Anywhere", False),
    "formyl": (r"formylation|formylated|\bformyl\b", "Formyl", "UNIMOD:122", None, "Any N-term", False),
    "carbamyl": (r"carbamylation|carbamylated|carbamoylation|carbamoylated|\bcarbamyl\b",
                 "Carbamyl", "UNIMOD:5", None, "Any N-term", False),
    "nitrosyl": (r"nitrosylation|nitrosylated|\bnitrosyl\b", "Nitrosyl", "UNIMOD:275", "C", "Anywhere", False),
    "gg": (r"di-?glycine|gly-?gly|\bGG\b|ubiquitin(?:ation|ylation)? remnant|ubiquitinat\w*|\bK-?ε-?GG\b",
           "GG", "UNIMOD:121", "K", "Anywhere", False),
    "succinyl": (r"succinylation|succinylated|\bsuccinyl\b", "Succinyl", "UNIMOD:64", "K", "Anywhere", False),
    "crotonyl": (r"crotonylation|crotonylated|\bcrotonyl\b", "Crotonyl", "UNIMOD:1363", "K", "Anywhere", False),
    "malonyl": (r"malonylation|malonylated|\bmalonyl\b", "Malonyl", "UNIMOD:747", "K", "Anywhere", False),
    "hexnac": (r"hexnac|o-?glcnac|\bglcnac", "HexNAc", "UNIMOD:43", "S,T", "Anywhere", False),
    "cysteinyl": (r"cysteinylation|cysteinylated|\bcysteinyl\b", "Cysteinyl", "UNIMOD:312", "C", "Anywhere", False),
    "amidated": (r"amidation|amidated", "Amidated", "UNIMOD:2", None, "Any C-term", False),
    "lys8": (r"\b(?:Lys|K)[- ]?8\b|13C6[- ]?15N2", "Label:13C(6)15N(2)", "UNIMOD:259", "K", "Anywhere", False),
    "arg10": (r"\b(?:Arg|R)[- ]?10\b|13C6[- ]?15N4", "Label:13C(6)15N(4)", "UNIMOD:267", "R", "Anywhere", False),
    "lys6": (r"\b(?:Lys|K)[- ]?6\b", "Label:13C(6)", "UNIMOD:188", "K", "Anywhere", False),
    "arg6": (r"\b(?:Arg|R)[- ]?6\b", "Label:13C(6)", "UNIMOD:188", "R", "Anywhere", False),
    "lys4": (r"\b(?:Lys|K)[- ]?4\b", "Label:2H(4)", "UNIMOD:481", "K", "Anywhere", False),
}
METHYL = re.compile(r"((?:\b(?:mono|di|tri)-?\s*(?:,|and|or|/)?\s*)*)(?<![A-Za-z])(?<![A-Za-z]-)(mono|di|tri)?-?methylat\w*",
                    re.I)
METHYLS = {"mono": ("Methyl", "UNIMOD:34"), "di": ("Dimethyl", "UNIMOD:36"), "tri": ("Trimethyl", "UNIMOD:37")}

SEARCH_SENT = re.compile(r"modification|\bPTMs?\b|variable|static|dynamic|differential", re.I)
FIX = re.compile(r"\bfix(?:ed)?\b|\bstatic|\bconstant|\bpermanent|\bcomplete\b", re.I)
VAR = re.compile(r"\bvariabl\w*|\bdynamic(?:ally)?(?!\w)(?!\s+exclu)|\bdifferential(?!ly)|\boptional|\bpotential|\bvariant",
                 re.I)
FORWARD = re.compile(r"\s*(?:mod\w*|PTMs?)?\s*(?::|=|were|was|are|is|includ\w*|consist\w*|compris\w*|set (?:to|as)|of\b|for\b)",
                     re.I)
CLAUSE = re.compile(r";(?![^()]*\))|\.\s|\bwhereas\b|\bwhile\b|\bwhile\b")
AS_ROLE = re.compile(r"[^,;]{0,150}?(?<!well )\bas\s+(?:as\s+)?(?:an?\s+)?", re.I)
ANAPHORA = re.compile(r"\s*(?:This|These|It|They|Both)\b[^.]{0,60}\b(?:set|included|considered|specified|added|allowed)\b")


def sentences(text):
    """Sentences; a ';'-ended piece with no fixed/variable keyword is a list item
    of the next piece ("Deamidation of Asn and Gln; Oxidation of Met allowed as
    variable modification") and stays with it."""
    out = []
    for s in re.split(r"(?<=[.;!?])\s+(?=[A-Z(])|\n", text or ""):
        if not s.strip():
            continue
        if out and out[-1].rstrip().endswith(";") and not (FIX.search(out[-1]) or VAR.search(out[-1])):
            out[-1] = out[-1] + " " + s
        else:
            out.append(s)
    return out


def aa_letter(word):
    w = word.lower()
    return AA.get(w) or AA.get(w.rstrip("s")) or AA.get(w[:3])


MODWORD = r"(?:ation|ated|ylation|ylated|i[sz]ed)\s*$"
LETTERS = r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY]{1,4})(?![a-z0-9])(?!-?\s?term)"
BARE = re.compile(r"\s*((?:\b[ACDEFGHIKLMNPQRSTVWY]\b(?!-)\s*(?:,|/|and|or)?\s*){1,6})(?=[\s(,;.]|$)")


def _letters(chunk):
    found = {aa_letter(w) for w in re.findall(AA_WORD, chunk, re.I)}
    for run in re.findall(LETTERS, chunk):
        if run not in ("Da", "PPM", "PTM"):
            found.update(run)
    found.discard(None)
    return found


def _terminus(chunk):
    if re.search(r"N-?\s?term|amino-?\s?termin", chunk, re.I):
        return "Protein N-term" if re.search(r"protein", chunk, re.I) else "Any N-term"
    if re.search(r"C-?\s?term|carboxy-?\s?termin", chunk, re.I):
        return "Protein C-term" if re.search(r"protein", chunk, re.I) else "Any C-term"
    return None


def _sites(sent, start, end, default_site, default_pos):
    """Residues / terminus the text gives for this mention (its own
    parenthesis, "of/on ..." phrase, or the residues right before it), else
    the mod's defaults."""
    after = sent[end:end + 70]
    before = sent[max(0, start - 40):start]
    site, pos = set(), None
    paren = re.match(r"\s*[\[(]([^()\[\]]{0,40})[\])]", after)
    # "labeling of the N-termini of peptides, as well as lysine": list joined by of / as well as
    phrase = re.match(r"\s*(?:-?\s?(?:label\w*|tag\w*|reagent|residues?|group)\s*)?(?:of|on|at|to)\s+((?:(?:the\s+)?(?:"
                      + AA_WORD + r"|(?:N|C)-?\s?term\w*\b(?![\s-]+(?:protein\s+)?\w+(?:ation|ated)\b)|"
                      r"[A-Z]\b(?!-)|residues?|protein|peptides?|"
                      r"amino-?\s?termin\w*|carboxy-?\s?termin\w*)[\s,/]*(?:and|or|of|as well as)?\s*){1,6})", after, re.I)
    bare = None if paren or phrase else BARE.match(after)  # "deamidated N, Q, R (+0.984 Da)"
    if not (paren or phrase or bare) and re.search(r"(?:ated|ates|i[sz]ed|i[sz]es)$", sent[start:end], re.I):
        # adjective / verb form: "phosphorylated serine, threonine and tyrosine", "deamidates asparagine"
        bare = re.match(r"\s*((?:" + AA_WORD + r"[\s,/]*(?:and|or)?\s*)+)", after, re.I)
    for chunk in ([paren.group(1)] if paren else []) + ([phrase.group(1)] if phrase else []) + \
            ([bare.group(1)] if bare else []):
        site |= _letters(chunk)
        pos = pos or _terminus(chunk)
    if pos and not site and (paren or phrase):
        return None, pos  # "labels of peptide N-termini", "acetyl (protein N-term)": a terminus, no residue
    if not site:  # "asparagine and glutamine deamidation", "Met oxidation", "lysine (K) acetylation"
        prev = re.search(r"((?:" + AA_WORD + r"(?:\s*\([A-Z]\))?[\s,/]*(?:and|or)?\s*)+)[\s-]*$", before, re.I)
        if prev:
            lead = before[:prev.start()]
            owned = re.search(r"\b(?:of|on|at)\s+(?:the\s+)?$", lead, re.I) and \
                not re.search(r"modifications?\s+(?:of|on|at)\s+(?:the\s+)?$", lead, re.I)
            run = prev.group(1)
            if re.search(MODWORD, lead, re.I):
                # residues right after another mod word are that mod's: in
                # "deamidation Asn/Gln and Met oxidation" only "Met" is ours,
                # in "oxidized methionine, phosphorylated ..." none is
                run = re.split(r"\band\b|\bor\b|,", run)[-1]
            # "fixed modification on cysteines and oxidation ...": a run that ends
            # in "and" closes the previous item; the residues are not ours
            if not owned and not re.search(r"(?:\band|\bor|,)\s*$", run, re.I):
                site |= {aa_letter(w) for w in re.findall(AA_WORD, run, re.I)} - {None}
    if not site and not pos:
        # "oxidation as a variable modification on methionine", "oxidation as a potential
        # mass shift on methionines": the residues follow the role phrase
        late = re.match(r"\s*(?:was\s+\w+\s+)?as\s+(?:an?\s+)?(?:(?!\b(?:and|or)\b)[\w\s-]){0,40}?\b(?:on|of|at)\s+((?:(?:the\s+)?"
                        + AA_WORD + r"(?![\s-]+[A-Za-z-]+(?:ation|ated)s?\b)(?:\s+residues?)?[\s,/]*(?:and|or)?\s*)+)", after, re.I)
        if late:
            site |= _letters(late.group(1))
    if not pos:
        adj = re.search(r"((?:protein\s+)?(?:N-?\s?terminal|amino-?\s?terminal|C-?\s?terminal|N-?\s?term))[\s-]*$",
                        before, re.I)
        pos = _terminus(adj.group(1)) if adj else None
    return (",".join(sorted(site)) or default_site), pos or default_pos


# ("fixed modificationwith carbamidomethylation": a missing space in some protocols)
ADJACENT = re.compile(r"^\s*(?:modifications?(?:with\b)?|mods?|PTMs?)?(?:\s*(?:[:=(\-–—]|of\b|on\b|for\b|to\b|a\b|the\b))*\s*$",
                      re.I)
# "maximum number of variable modifications = 1", "three dynamic modifications per peptide": counts, not roles
COUNT = re.compile(r"(?:max\w*|number|up to|(?<![\w.\-])\d{1,2}(?![\w.\-])|\bone|\btwo|\bthree|\bfour|\bfive)\b[^,;:()]{0,25}?"
                   r"(?:variable|dynamic)\s+mod\w*"
                   r"|(?:variable|dynamic)\s+mod\w*\s*(?:per\s+peptide|=\s*\d|allowed\s*[:=]?\s*\d)", re.I)


# a role keyword followed directly by a mod name: "variable oxidation", "fixed
# carbamidomethylation", "variable modification Met oxidation"
PREFIX = re.compile(r"\s*(?:mod\w*\s+(?:of\s+|on\s+)?(?:the\s+)?)?(?:[A-Z][a-z]{2}\s+)?(?!mod)[A-Za-z-]+(?:ation|ated)\b")
SEARCH_PURPOSE = re.compile(r"\s*mod\w*\s+(?:for|in)\s+(?:the\s+)?(?:database|search|identification|analys|data\b)", re.I)


def _type(sent, pos, default_fixed):
    """'fixed' / 'variable' from the nearest keyword in the mention's clause."""
    return _type_clear(sent, pos, default_fixed)[:2]


def _type_clear(sent, pos, default_fixed):
    """(role, sure, clear): clear = the role keyword is unambiguous for this
    mention (adjacent, only one kind in the clause, or no other role keyword
    between the mention and the keyword chosen); False when the role is only
    the mod's usual one (no keyword in its clause)."""
    bounds = [0] + [m.end() for m in CLAUSE.finditer(sent)] + [len(sent)]
    lo = max(b for b in bounds if b <= pos)
    hi = min(b for b in bounds if b > pos) if any(b > pos for b in bounds) else len(sent)
    clause = sent[lo:hi]
    p = pos - lo
    counts = [(m.start(), m.end()) for m in COUNT.finditer(clause)]
    kws = sorted([(m.start(), m.end(), "fixed") for m in FIX.finditer(clause)] +
                 [(m.start(), m.end(), "variable") for m in VAR.finditer(clause)
                  if not any(a <= m.start() < b for a, b in counts)])
    role, sure = _type_inner(sent, pos, default_fixed)
    if not kws:
        return role, sure, sure  # sure only when the next list item's keyword speaks for it
    if sure:
        return role, sure, True
    before = [k for k in kws if k[1] <= p and k[2] == role]
    after = [k for k in kws if k[0] >= p and k[2] == role]
    near = (before[-1] if before else None, after[0] if after else None)
    clear = False
    for k in near:
        if k is None:
            continue
        a, b = (k[1], p) if k[1] <= p else (p, k[0])
        if not any(a <= x[0] < b for x in kws if x is not k):
            clear = True
    return role, sure, clear


def _type_inner(sent, pos, default_fixed):
    bounds = [0] + [m.end() for m in CLAUSE.finditer(sent)] + [len(sent)]
    lo = max(b for b in bounds if b <= pos)
    hi = min(b for b in bounds if b > pos) if any(b > pos for b in bounds) else len(sent)
    clause = sent[lo:hi]
    p = pos - lo
    counts = [(m.start(), m.end()) for m in COUNT.finditer(clause)]
    kws = sorted([(m.start(), m.end(), "fixed") for m in FIX.finditer(clause)] +
                 [(m.start(), m.end(), "variable") for m in VAR.finditer(clause)
                  if not any(a <= m.start() < b for a, b in counts)])
    if not kws:
        # a ';' list item with no keyword of its own takes the next item's
        # ("Deamidation of Asn and Gln; Oxidation of Met allowed as variable modification")
        nxt = CLAUSE.search(sent, hi)
        follow = sent[hi:nxt.start() if nxt else len(sent)]
        kinds = {"fixed" for _ in FIX.finditer(follow)} | {"variable" for _ in VAR.finditer(follow)}
        # (not in "key: value; key: value" parameter lists, where each item is separate)
        if (sent[hi - 1:hi] == ";" or ANAPHORA.match(follow)) and len(kinds) == 1 and not re.search(r"[:=]", clause):
            return kinds.pop(), True
        return ("fixed" if default_fixed else "variable"), False  # the mod's usual role
    before = [k for k in kws if k[1] <= p]
    after = [k for k in kws if k[0] >= p]
    # sure = unambiguous: the keyword is right next to the mod, or the clause
    # has only one kind of keyword; otherwise the role is a best guess
    one_kind = len({k[2] for k in kws}) == 1
    # "fixed carbamidomethylation", "static modifications carbamidomethylation (Cys)"
    # a keyword after "as (a)" closes the item before it ("Carbamidomethyl was set as a
    # fixed modification of cysteine and oxidation ... as variable modifications"):
    # it claims what precedes and does not head what follows
    # (not "defined as dynamic Met oxidation", where it heads the mod, nor "as well as")
    prefix = lambda k: bool(PREFIX.match(clause[k[1]:k[1] + 40]))
    # (not "As fixed modification cysteine carbamidomethylation", "included as fixed
    # modifications carbamidomethylation": a mod named right after it is its own,
    # unless a subject came first: "... was set as a fixed modification oxidation of M")
    closing = lambda k: bool(re.search(r"(?<!well )\b(?:as|considered|deemed)\s+(?:as\s+)?(?:an?\s+)?$", clause[:k[0]], re.I)) and \
        not re.match(r"\s*mod\w*\s*[:=]", clause[k[1]:], re.I) and \
        not (prefix(k) and not re.match(r"\s*mod", clause[k[1]:], re.I)) and \
        not (re.match(r"\s*mod\w*\s+(?!(?:of|on|for|at|in|to|were|was|and|or|with|is|are)\b)[A-Za-z]", clause[k[1]:], re.I)
             and not re.search(r"\b(?:was|were|is|are)\s+\w+\s+as\s+(?:an?\s+)?$", clause[:k[0]], re.I))
    # "Cys was set as fixed modification of carbamidomethyl": a closing keyword still
    # heads the mod it names through "of"/"for"
    if before and closing(before[-1]):
        gap = re.sub(r"\b" + AA_WORD, "", clause[before[-1][1]:p], flags=re.I)
        if ADJACENT.match(gap) and re.search(r"\b(?:of|for)\b", gap, re.I):
            return before[-1][2], True
    closed = [k for k in before if closing(k)]
    before = [k for k in before if not closing(k)]
    if before and ADJACENT.match(re.sub(r"\b" + AA_WORD, "", clause[before[-1][1]:p], flags=re.I)):
        # (run-on lists, "... chosen as variable modifications carbamidomethyl (C) as
        # fixed modification": the mod's own "as fixed" wins over the glued keyword)
        if not (after and re.match(r"\s*mod", clause[before[-1][1]:p], re.I)
                and AS_ROLE.fullmatch(clause[p:after[0][0]]) and not re.search(r"\band\b", clause[p:after[0][0]])):
            return before[-1][2], True
    # "TMT was set as a static modification of lysine residues ...", "oxidation of
    # methionine residues (+15.99 Da) was set as a variable modification": the role
    # phrase right after the mention claims it, even when it goes on to list sites
    # (under an opening keyword, "variable modifications for oxidation ..., acetylation
    # and carbamidomethylation as fixed": the "as" claims only the last item)
    if after and AS_ROLE.fullmatch(clause[p:after[0][0]]) and not (before and re.search(r"\band\b", clause[p:after[0][0]])):
        return after[0][2], True
    if one_kind:
        return kws[0][2], True
    # a keyword that opens its own list ("static modifications for cysteine ...",
    # "variable modifications: ...") speaks for what follows it, not what precedes;
    # "... were considered as variable modifications for database search" closes one
    opens = lambda k: not SEARCH_PURPOSE.match(clause[k[1]:k[1] + 60]) and bool(
        FORWARD.match(clause[k[1]:k[1] + 40]) or re.match(r"\s*mod\w*\s+(?:for|on)\b", clause[k[1]:k[1] + 40], re.I))
    claims = [k for k in after if closing(k) or (not opens(k) and not prefix(k))]
    # a keyword right before a mod name heads a list ("variable oxidation on
    # methionine, acetylation of protein N-termini, ... and fixed carbamidomethylation"):
    # it governs the mods up to the next keyword, unless a later "... as variable
    # modifications" claims them ("fixed carbamidomethylation and oxidation ... as variable")
    if before and prefix(before[-1]) and not claims:
        return before[-1][2], True
    if before and opens(before[-1]):
        if claims and claims[0][0] - p < 40 and not re.search(r"[,;]", clause[p:claims[0][0]]):
            return claims[0][2], False
        return before[-1][2], False
    if claims:
        return claims[0][2], False
    if before or closed:
        return (before or closed)[-1][2], False
    return ("fixed" if default_fixed else "variable"), False


def parse(protocols):
    """-> {"fixed": [...], "variable": [...], "evidence": "...", "confident": {name: bool}} or None"""
    fixed, variable, ev, confident, roles, details = [], [], [], {}, {}, []
    sents = sentences(protocols or "")
    for i, sent in enumerate(sents):
        if i and ANAPHORA.match(sent) and len(sent) < 150 and not (FIX.search(sents[i - 1]) or VAR.search(sents[i - 1])):
            # "PNGaseF treatment deamidates asparagine ... This was set as additional
            # variable modification": the mod is named in the sentence before
            sent = sents[i - 1] + " " + sent
        if not SEARCH_SENT.search(sent) or not (FIX.search(sent) or VAR.search(sent)):
            continue
        hits = []
        for key, (pat, name, acc, site0, pos0, fx) in VOCAB.items():
            for m in re.finditer(pat, sent, re.I):
                if key == "tmt" and re.match(r"-?(?:MS[23]|c\+)", sent[m.end():m.end() + 4]) or \
                        key == "tmt" and re.search(r"-?(?:MS[23]|c\+?)$", m.group(0)):
                    continue  # "TMT-MS2", "TMTc+": quantification methods, not the label
                if key in ("tmt", "itraq", "tmtpro", "itraq8") and re.search(r"reagent|kit|channel",
                                                                            sent[m.end():m.end() + 25], re.I) \
                        and not re.search(r"modif|fixed|variable|static|dynamic",
                                          sent[max(0, m.start() - 120):m.end() + 120], re.I):
                    continue
                name_ = name
                if key == "pyro" and re.search(r"glutamic|\bglu\b(?!-?\s*>)|\bE\b|glu->", sent[max(0, m.start() - 20):m.end() + 30], re.I) \
                        and not re.search(r"glutamine|\bgln\b|\bQ\b", sent[max(0, m.start() - 20):m.end() + 30], re.I):
                    name_, acc, site0 = "Glu->pyro-Glu", "UNIMOD:27", "E"
                hits.append((m.start(), m.end(), name_, acc, site0, pos0, fx))
        for m in METHYL.finditer(sent):
            prefixes = re.findall(r"mono|di|tri", (m.group(1) or "") + (m.group(2) or ""), re.I) or ["mono"]
            for pre in dict.fromkeys(x.lower() for x in prefixes):
                hits.append((m.start(), m.end(), *METHYLS[pre], None, "Anywhere", False))
        # any other Unimod modification named in the sentence (title, full name,
        # synonym); overlaps are settled below, longest match wins
        # ("biotin-HPDP" over "biotin")
        for pat, um in unimod.text_patterns():
            for m in pat.finditer(sent):
                over = [h for h in hits if h[0] < m.end() and m.start() < h[1]]
                if any(h[1] - h[0] >= m.end() - m.start() for h in over):
                    continue  # the hand-written reading of this span wins ties
                hits = [h for h in hits if h not in over]
                main = sorted(unimod.main_sites(um))
                hits.append((m.start(), m.end(), um["title"], um["accession"],
                             main[0] if len(main) == 1 else None, unimod.main_position(um), False))
        if not hits:
            continue
        ev.append(sent.strip())
        # overlapping matches (e.g. "carboxyamidomethyl" vs "carboxymethyl"): keep the longest
        hits.sort(key=lambda h: (h[0], -(h[1] - h[0])))
        kept, last_end = [], -1
        for h in hits:
            if h[0] >= last_end or h[2] in ("Methyl", "Dimethyl", "Trimethyl"):
                kept.append(h)
                last_end = max(last_end, h[1])
        # "X and Y were set as fixed and variable modifications, respectively"
        resp = {}
        r = re.search(r"respectively", sent, re.I)
        if r:
            order = [("fixed" if FIX.match(m.group(0)) else "variable")
                     for m in re.finditer(FIX.pattern + "|" + VAR.pattern, sent[:r.start()], re.I)]
            names = list(dict.fromkeys(h[2] for h in kept if h[0] < r.start()))
            if order and len(order) == len(names):
                resp = dict(zip(names, order))
        for start, end, name, acc, site0, pos0, fx in kept:
            if re.search(r"(?:ated|ylated)$", sent[start:end], re.I) and \
                    re.match(r"\s*(?:samples?|complex\w*|forms?|fractions?|states?|proteomes?)\b",
                             sent[end:], re.I):
                continue  # "for phosphorylated sample": describes the sample, not a search setting
            if re.search(r"(?:ated|i[sz]ed)$", sent[start:end], re.I) and \
                    re.match(r"\s*(?:" + AA_WORD + r"\s+)?(?:peptides?\s+)?(?:enrich\w*|experiments?)\b", sent[end:], re.I):
                continue  # "for oxidized cysteine enrichment experiments": names the experiment
            site, pos = _sites(sent, start, end, site0, pos0)
            um = unimod.resolve(acc) or unimod.resolve(name)
            if um and site:  # residues must be ones Unimod defines the mod on
                ok = [x for x in site.split(",") if x in unimod.allowed_sites(um)]
                site = ",".join(ok) if ok else site0
                if ok and not site0 and pos == pos0 and pos0 != "Anywhere":
                    pos = "Anywhere"  # "lysine acetylation": on the residue, not the usual terminus
            if name in ("Gln->pyro-Glu", "Glu->pyro-Glu"):
                site, pos = ("Q" if name.startswith("Gln") else "E"), "Any N-term"
            if name.startswith("Label:"):  # an isotope label's residue is part of its definition
                site, pos = site0, "Anywhere"
            if name in ("Methyl", "Dimethyl", "Trimethyl") and not site:
                site = "K"
            typ, sure, clear = (resp[name], True, True) if name in resp else _type_clear(sent, start, fx)
            details.append({"name": name, "unimod": acc, "site": site, "position": pos, "role": typ,
                            "role_clear": clear, "sentence": sent.strip(), "mention": sent[start:end]})
            mods = [{"name": name, "unimod": acc, "site": site, "position": pos}]
            if name.startswith(("TMT", "iTRAQ")) and site and "N-term" in (pos or ""):
                # "TMT labeling of the N-termini of peptides, as well as lysine": two sites
                mods = [{"name": name, "unimod": acc, "site": site, "position": "Anywhere"},
                        {"name": name, "unimod": acc, "site": None, "position": pos}]
            elif name.startswith(("TMT", "iTRAQ")) and site == "K" and pos == "Anywhere":
                # isobaric labels go on Lys and peptide N-termini; assumed unless
                # the text places the N-term label itself (see below)
                mods.append({"name": name, "unimod": acc, "site": None, "position": "Any N-term", "_implied": True})
            target = fixed if typ == "fixed" else variable
            for mod in mods:
                if mod not in fixed + variable:
                    target.append(mod)
            confident[name] = confident.get(name, False) or sure
            roles.setdefault(name, set()).add(typ)
    stated_nterm = {m["name"] for m in fixed + variable if "N-term" in (m["position"] or "") and not m.get("_implied")}
    fixed = [m for m in fixed if not (m.get("_implied") and m["name"] in stated_nterm)]
    variable = [m for m in variable if not (m.get("_implied") and m["name"] in stated_nterm)]
    for m in fixed + variable:
        m.pop("_implied", None)
    if not fixed and not variable:
        return None
    # a mod the text gives both roles (two searches, contradictory sentences) is not sure
    confident = {n: c and len(roles.get(n, ())) == 1 for n, c in confident.items()}
    return {"fixed": fixed, "variable": variable, "evidence": " | ".join(dict.fromkeys(ev)), "confident": confident,
            "details": details, "roles": {n: sorted(r) for n, r in roles.items()}}


def usual_roles(protocols):
    """{name: 'fixed' / 'variable'} for mods a modification sentence names with no
    role word at all ('modifications "carbamidomethylation (C), oxidation (M), and
    deamidation (N/Q)"'): each mod's usual role. parse() skips such sentences."""
    out = {}
    for sent in sentences(protocols or ""):
        if not re.search(r"\bmodifications?\b|\bPTMs?\b", sent, re.I) or FIX.search(sent) or VAR.search(sent):
            continue
        for pat, name, _acc, _site, _pos, fx in VOCAB.values():
            if re.search(pat, sent, re.I):
                out.setdefault(name, "fixed" if fx else "variable")
    return out


SYNONYMS = {k: v[1] for k, v in VOCAB.items()}


def canonical_name(name):
    """Unimod title for a model/SDRF mod name ('Phosphorylation' -> 'Phospho');
    names Unimod does not know are returned unchanged."""
    low = str(name or "").strip()
    um = unimod.resolve(low)
    if um:
        return um["title"]
    for key, (pat, uname, *_rest) in VOCAB.items():
        if key in ("lys8", "arg10", "lys6", "arg6", "lys4"):
            continue
        if re.fullmatch(r"(?:[A-Z]-)?(?:" + pat + r")(?:\s*\(.*\))?", low, re.I) or low.lower() == uname.lower():
            if key == "pyro":
                return "Glu->pyro-Glu" if re.search(r"glu-?>|glutamic|\(E\)", low, re.I) and not re.search(r"gln", low, re.I) \
                    else ("Gln->pyro-Glu" if re.search(r"gln|glutamine|\(Q\)", low, re.I) else uname)
            return uname
    m = METHYL.fullmatch(low)
    if m:
        pre = re.findall(r"mono|di|tri", low, re.I)
        return METHYLS[pre[-1].lower() if pre else "mono"][0]
    return low
