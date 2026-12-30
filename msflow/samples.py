"""Evidence for individual PRIDE files. Never use a project species as a file label."""
import csv
import io
import re
import runpy
from collections import defaultdict

from . import config, repository_metadata

SPECIES = {
    "Homo sapiens": "human hsapiens",
    "Mus musculus": "mouse mice mmusculus",
    "Rattus norvegicus": "rat",
    "Escherichia coli": "ecoli",
    "Saccharomyces cerevisiae": "scerevisiae",
}
CONDITIONS = {"control": "ctrl ctl control controls", "treated": "treated treatment trt",
              "untreated": "untreated", "vehicle": "vehicle", "mock": "mock",
              "wild type": "wt", "knockout": "ko", "case": "case", "disease": "disease"}


def basename(name):
    return name.strip().replace(chr(92), "/").split("/")[-1]


_MS = re.compile(r"mass spectrom\w*|\b(?:LC[-– ]?)?MS/MS\b|\bproteom\w*|\bMaxQuant\b|\bLC[-– ]MS\b", re.I)


def ground_conditions(mapping, conditions, body):
    """Require both an extracted design label and local MS text for filename guesses."""
    sentences = [s.strip() for s in re.split(r"(?<=[.!?])\s+|\n+", body) if _MS.search(s)]
    supported = {}
    for label in (conditions or {}).values():
        if not isinstance(label, str) or len(label.strip()) < 2:
            continue
        pattern = re.compile(r"(?<!\w)" + re.escape(label.strip()) + r"(?!\w)", re.I)
        for sentence in sentences:
            match = pattern.search(sentence)
            if match:
                supported[label] = sentence[max(0, match.start()-120):match.end()+120]
                break
    rows = []
    for original in mapping["rows"]:
        row = {**original, "review": list(original.get("review", []))}
        rows.append(row)
        if row.get("confirmed") or row.get("condition_source") in ("SDRF", "PRIDE metadata"):
            continue
        hits = []
        for label in supported:
            aliases = next((words for name, words in CONDITIONS.items()
                            if label.lower() in [name, *words.split()]), "")
            tokens = [label.strip().lower(), *aliases.split()]
            stem = key(row["file"]).rsplit(".", 1)[0]
            if any(re.search(r"(?<![a-z0-9])" + re.escape(t) + r"(?:\d+)?(?![a-z0-9])", stem)
                   for t in tokens if re.search("[a-z]", t)):
                hits.append(label)
        if len(hits) == 1 and " / " not in row.get("condition", ""):
            row.update(condition=hits[0], condition_source="filename",
                       paper_evidence=supported[hits[0]])
            row["review"] = [r for r in row["review"] if r != "Missing condition"]
            if "Review condition" not in row["review"]:
                row["review"].append("Review condition")
        else:
            row["review"].append("Check condition against the paper's MS experiment")
    return {**mapping, "rows": rows}


def key(name):
    return re.sub(r"\.(gz|zip)$", "", basename(name).casefold())


def guesses(name, vocabulary):
    words = " " + re.sub(r"[^a-z]+", " ", key(name)) + " "
    return [label for label, aliases in vocabulary.items()
            if any(" " + token + " " in words for token in
                   [*aliases.split(), re.sub(r"[^a-z]+", " ", label.lower()).strip()] if token)]


def parse_sdrf(text, source):
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")), delimiter="\t")
    headers = [h.strip().lower() for h in reader.fieldnames or []]
    if "comment[data file]" not in headers:
        raise ValueError("Missing comment[data file]")
    if len(headers) > repository_metadata.MAX_COLUMNS:
        raise ValueError(f"More than {repository_metadata.MAX_COLUMNS} columns")
    reader.fieldnames = headers
    for row in reader:
        def value(k):
            v = (row.get(k) or "").strip()[:repository_metadata.MAX_VALUE]    # a cell is a name or a label, not a text
            return "" if v.lower() in {"not available", "not applicable", "not provided", "unknown", "n/a", "na"} else v

        factors = {k[13:-1][:60]: value(k) for k in headers if k.startswith("factor value[")
                   and k not in ("factor value[organism]", "factor value[species]") and value(k)}
        factors = dict(list(factors.items())[:20])
        for attr in ("condition", "treatment", "disease", "phenotype", "genotype", "group"):
            if value(f"characteristics[{attr}]"):
                factors.setdefault(attr, value(f"characteristics[{attr}]"))
        if value("comment[data file]"):
            yield {"file": basename(value("comment[data file]")), "sample": value("source name"),
                   "experiment": value("comment[experiment]") or value("characteristics[experiment]"),
                   "channel": value("comment[label]"), "evidence": f"{source} row {reader.line_num}",
                   "species": value("characteristics[organism]") or value("factor value[organism]"),
                   "condition": ", ".join(f"{k}={v}" for k, v in factors.items())}


MAX_PAIRS = 2_000_000      # sample rows x metadata rows compared over the whole manifest
MAX_FLAGS = 50             # review notes kept for one row
MAX_ROWS_PER_FILE = 500    # rows of metadata tables naming one file: the work below is rows x channels


def manifest(files, tables, organisms=()):
    index = defaultdict(list)
    metadata = defaultdict(list)
    files = list(dict.fromkeys(files))
    stems = defaultdict(list)
    for name in files:
        stems[key(name).rsplit(".", 1)[0]].append(key(name))
    warnings = []
    for source, text in tables:
        try:
            if "comment[data file]" in text.partition("\n")[0].lower():
                for row in parse_sdrf(text, source):
                    if len(index[key(row["file"])]) >= MAX_ROWS_PER_FILE:
                        raise ValueError(f"More than {MAX_ROWS_PER_FILE} rows for one file")
                    index[key(row["file"])].append(row)
            else:
                for row in repository_metadata.parse(text, source):
                    name = key(row["file"])
                    if len(stems.get(name, [])) == 1:
                        name = stems[name][0]
                    if len(metadata[name]) >= MAX_ROWS_PER_FILE:
                        raise ValueError(f"More than {MAX_ROWS_PER_FILE} rows for one file")
                    metadata[name].append(row)
        except (csv.Error, ValueError) as error:
            warnings.append(f"{source}: {error}")
    species = dict(SPECIES)
    for organism in organisms:
        species.setdefault(organism, "")
    rows = []
    pairs = 0
    keys = {key(f) for f in files}
    if metadata.keys() - keys:
        warnings.append(f"{len(metadata.keys() - keys)} metadata filenames did not uniquely match PRIDE files.")
    if files and index.keys() - keys:
        warnings.append(f"{len(index.keys() - keys)} SDRF file names did not match the repository listing.")
    for name in files:
        matches = index.get(key(name), [])
        extra = metadata.get(key(name), [])
        if not matches and extra:
            matches = [{"channel": channel} for channel in dict.fromkeys(r["channel"] for r in extra)]
        channels = {m.get("channel") for m in matches}
        pairs += max(len(matches), 1) * len(extra)
        if pairs > MAX_PAIRS:
            raise ValueError("The metadata tables hold too many rows per file to compare")
        for match in matches or [{}]:
            row = {**match, "file": name}
            flags = []
            hidden = 0

            def note(message):    # every row is compared; only what is kept of the notes is limited
                nonlocal hidden
                if len(flags) < MAX_FLAGS:
                    flags.append(message)
                else:
                    hidden += 1
            evidence = [match["evidence"]] if match.get("evidence") else []
            for other in extra:
                if other["channel"] and other["channel"] != match.get("channel"):
                    if other["channel"] not in channels:
                        note(f"Check unmatched channel in {other['evidence']}")
                    continue
                if len(matches) > 1 and not other["channel"]:
                    note(f"Check ambiguous sample in {other['evidence']}")
                    continue
                if len(evidence) < MAX_FLAGS:
                    evidence.append(other["evidence"])
                for field in ("species", "condition", "experiment", "sample"):
                    value = other[field]
                    if not value:
                        continue
                    if not row.get(field):
                        row[field] = value
                        row[field + "_source"] = "PRIDE metadata"
                    elif field != "sample" and row[field].split("=", 1)[-1].casefold() != value.casefold():
                        note(f"Check {field} against {other['evidence']} ({value})")
            if hidden:
                flags.append(f"Check {hidden} more metadata conflicts for this file (not listed)")
            if evidence:
                row["evidence"] = "; ".join(evidence)
            for field, vocab in (("species", species), ("condition", CONDITIONS)):
                hints = guesses(name, vocab)
                actual = row.get(field)
                if actual:
                    row.setdefault(field + "_source", "SDRF")
                    values = [x.split("=", 1)[-1].lower() for x in actual.split(", ")]
                    known = set(values)
                    for val in values:
                        known.update(x.lower() for x in guesses(val, vocab))
                    if any(h.lower() not in known for h in hints):
                        flags.append(f"Check {field} against filename ({', '.join(hints)})")
                else:
                    row[field + "_source"] = "filename" if hints else "unknown"
                    row[field] = " / ".join(hints)
                    flags.append(f"Review {field}" if hints else f"Missing {field}")
            if len(matches) > 1:
                flags.append("Multiple sample rows for this file")
            row["review"] = flags
            rows.append(row)
    return {"rows": rows, "warnings": warnings}


def lookup(accession, organisms):
    # Reuse the downloader's pagination, redirect checks and EBI allowlist.
    api = runpy.run_path(str(config.ROOT / "skills/download-pride-files/scripts/download_pride.py"))
    entries = api["file_list"](accession)
    files, tables, warnings = [], [], []
    for entry in entries:
        name = entry.get("fileName", "")
        if repository_metadata.candidate(name, (entry.get("fileCategory") or {}).get("value") or ""):
            try:
                with api["fetch"](api["https_address"](entry), timeout=15) as response:
                    data = response.read(16_000_001)
                if len(data) > 16_000_000:
                    raise ValueError("Metadata file exceeds 16 MB")
                tables.extend(repository_metadata.sheets(name, data))
            except Exception as error:
                warnings.append(f"{name}: {error}")
        elif (entry.get("fileCategory") or {}).get("value", "").lower() == "raw" or re.search(
                r"\.(raw|mzml|mzxml|wiff2?|d|baf|tdf)(\.(zip|gz))?$", name, re.I):
            files.append(name)
    result = manifest(files, tables, organisms)
    if not files:
        warnings.append("No raw or converted files identified in PRIDE.")
    result["warnings"].extend(warnings)
    return result
