"""Choose a table that actually contains the requested sample columns."""
import csv
import json
from collections import defaultdict

from .sample_plan import column


def header(path):
    if path.suffix.lower() in {".xlsx", ".xls"}:
        import pandas as pd
        return pd.read_excel(path, header=None, nrows=1).iloc[0].astype(str).tolist()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        line = stream.readline(2_000_001)
        if len(line) > 2_000_000:
            raise ValueError("table header exceeds 2 MB")
        delimiter = "\t" if "\t" in line else ","
        return next(csv.reader([line], delimiter=delimiter), [])


def resolve(labels, columns):
    # Preserve spelling and order. Never guess by substring or drop absent replicates.
    index = defaultdict(list)
    for c in columns:
        index[column(c).casefold()].append(c)
    rename, missing = {}, []
    for label in labels:
        choices = index[column(label).casefold()]
        if len(choices) != 1:
            missing.append(label)
        else:
            rename[label] = choices[0]
    if missing:
        raise ValueError("missing or ambiguous samples " + ", ".join(missing[:5]))
    if len(set(rename.values())) != len(rename):
        raise ValueError("different sample names resolve to one column")
    return rename


def select(paths, given):
    """Return a compatible file plus command-local, case-corrected parameters."""
    raw = given.get("sample_columns") or []
    samples = [s.strip() for s in raw.split(",") if s.strip()] if isinstance(raw, str) else raw
    groups = given.get("group_dict") or {}
    if isinstance(groups, str):
        groups = json.loads(groups)
    if not isinstance(groups, dict) or any(not isinstance(v, list) for v in groups.values()):
        raise ValueError("group_dict must map group names to lists of sample columns")
    separate = {}
    for name in ("group1_samples", "group2_samples"):
        value = given.get(name)
        if value:
            separate[name] = ([s.strip() for s in value.split(",")] if "," in value else value.split()) if isinstance(value, str) else value
    labels = list(dict.fromkeys([*samples, *(s for group in [*groups.values(), *separate.values()] for s in group)]))
    if not labels:
        return paths[0], {}
    failures = []
    for path in paths:
        try:
            rename = resolve(labels, header(path))
            if any(s.startswith("-") or "," in s for s in rename.values() if samples):
                raise ValueError("sample names cannot be passed as separate columns")
        except Exception as error:
            failures.append(f"{path.name}: {error}")
            continue
        updates = {k: [rename[s] for s in names] for k, names in separate.items()}
        if samples:
            updates["sample_columns"] = [rename[s] for s in samples]
        if groups:
            updates["group_dict"] = json.dumps({g: [rename[s] for s in names]
                                                for g, names in groups.items()}, ensure_ascii=False)
        return path, updates
    raise ValueError("No compatible sample matrix. " + "; ".join(failures[:3]))
