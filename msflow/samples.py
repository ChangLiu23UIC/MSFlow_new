"""Evidence for individual PRIDE files. Never use a project species as a file label."""
import csv
import io
import re
import runpy
from collections import defaultdict

from . import config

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
    reader.fieldnames = headers
    for row in reader:
        def value(k):
            v = (row.get(k) or "").strip()
            return "" if v.lower() in {"not available", "not applicable", "not provided", "unknown", "n/a", "na"} else v

        factors = {k[13:-1]: value(k) for k in headers if k.startswith("factor value[")
                   and k not in ("factor value[organism]", "factor value[species]") and value(k)}
        for attr in ("condition", "treatment", "disease", "phenotype", "genotype", "group"):
            if value(f"characteristics[{attr}]"):
                factors.setdefault(attr, value(f"characteristics[{attr}]"))
        if value("comment[data file]"):
            yield {"file": basename(value("comment[data file]")), "sample": value("source name"),
                   "experiment": value("comment[experiment]") or value("characteristics[experiment]"),
                   "channel": value("comment[label]"), "evidence": f"{source} row {reader.line_num}",
                   "species": value("characteristics[organism]") or value("factor value[organism]"),
                   "condition": ", ".join(f"{k}={v}" for k, v in factors.items())}


def manifest(files, tables, organisms=()):
    index = defaultdict(list)
    warnings = []
    for source, text in tables:
        try:
            for row in parse_sdrf(text, source):
                index[key(row["file"])].append(row)
        except (csv.Error, ValueError) as error:
            warnings.append(f"{source}: {error}")
    species = dict(SPECIES)
    for organism in organisms:
        species.setdefault(organism, "")
    rows = []
    files = list(dict.fromkeys(files))
    keys = {key(f) for f in files}
    if files and index.keys() - keys:
        warnings.append(f"{len(index.keys() - keys)} SDRF file names did not match the repository listing.")
    for name in files:
        matches = index.get(key(name), [])
        for match in matches or [{}]:
            row = {**match, "file": name}
            flags = []
            for field, vocab in (("species", species), ("condition", CONDITIONS)):
                hints = guesses(name, vocab)
                actual = match.get(field)
                if actual:
                    row[field + "_source"] = "SDRF"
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
                flags.append("Multiple SDRF rows for this file")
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
        if re.search(r"sdrf.*\.(txt|tsv)$", name, re.I):
            try:
                with api["fetch"](api["https_address"](entry), timeout=15) as response:
                    data = response.read(16_000_001)
                if len(data) > 16_000_000:
                    raise ValueError("SDRF exceeds 16 MB")
                tables.append((name, data.decode("utf-8-sig")))
            except (OSError, ValueError) as error:
                warnings.append(f"{name}: {error}")
        elif (entry.get("fileCategory") or {}).get("value", "").lower() == "raw" or re.search(
                r"\.(raw|mzml|mzxml|wiff2?|d|baf|tdf)(\.(zip|gz))?$", name, re.I):
            files.append(name)
    result = manifest(files, tables, organisms)
    if not files:
        warnings.append("No raw or converted files identified in PRIDE.")
    result["warnings"].extend(warnings)
    return result
