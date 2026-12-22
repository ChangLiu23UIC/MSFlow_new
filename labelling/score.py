"""Score a model's answers for the held-out papers against the corrected ones.

    python labelling/score.py 100-papers [--split test] [base best ...]

Reads <folder>/tune/data/<split>.jsonl (labelling/trainset.py) and, for each name, the answers in
<folder>/tune/run/<split>_<name>.jsonl (labelling/tune.py --answers <name>, or labelling/served.py). Only the
examples that every name answered are scored. An answer that is not JSON counts as wrong everywhere. What is counted:

  form      "has statistics" right; the ticked choices (quantification, tests, correction, software) as
            precision and recall; each text field filled where the corrected form fills it and empty where not
  methods   the capabilities named, as precision and recall; the share of quotes that are in the excerpt
  figures   the kind of plot right; "shows mass spectrometry data" right (a figure left out is wrong)
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

LISTS = ["quantification", "tests", "correction", "software"]
TEXTS = ["quantification_other", "tests_other", "correction_other", "p_cutoff", "fc_cutoff", "normalization", "imputation",
         "filtering", "replicates", "software_other", "comparisons"]


def parse(text: str):
    """The JSON object in a model's answer (it may sit in a code fence or after a few words), or None."""
    found = re.search(r"\{.*\}", text or "", re.S)
    try:
        value = json.loads(found.group(0)) if found else None
    except ValueError:
        return None
    return value if isinstance(value, dict) else None


def _plain(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(text).lower())


def score(rows: list[dict], answers: dict) -> Counter:
    """Counts over `rows` (the examples) given `answers`: (accession, task) -> the model's text."""
    n = Counter()
    for row in rows:
        task, want = row["task"], json.loads(row["target"])
        got = parse(answers.get((row["accession"], task), ""))
        n[f"{task} asked"] += 1
        n[f"{task} json"] += got is not None
        got = got or {}
        if task == "form":
            n["has_stats right"] += got.get("has_stats") == want["has_stats"]
            for key in LISTS:
                a, b = set(want[key]), set(v for v in got.get(key) or [] if isinstance(v, str)) if isinstance(got.get(key), list) else set()
                n["choices wanted"] += len(a)
                n["choices given"] += len(b)
                n["choices right"] += len(a & b)
                n[f"{key} wanted"] += len(a)
                n[f"{key} given"] += len(b)
                n[f"{key} right"] += len(a & b)
            for key in TEXTS:
                n["texts"] += 1
                n["texts filled as wanted"] += bool(want[key]) == bool(got.get(key))
        elif task == "methods":
            given = [m for m in got.get("methods") or [] if isinstance(m, dict)] if isinstance(got.get("methods"), list) else []
            a, b = {m["capability"] for m in want["methods"]}, {m.get("capability") for m in given}
            n["capabilities wanted"] += len(a)
            n["capabilities given"] += len(b)
            n["capabilities right"] += len(a & b)
            source = _plain(row["user"])
            n["quotes given"] += len(given)
            n["quotes in the excerpt"] += sum(len(_plain(m.get("quote", ""))) >= 8 and _plain(m.get("quote", "")) in source for m in given)
        elif task == "figures":
            given = {f.get("id"): f for f in got.get("figures") or [] if isinstance(f, dict)} if isinstance(got.get("figures"), list) else {}
            for figure in want["figures"]:
                mine = given.get(figure["id"], {})
                n["figures"] += 1
                n["plot right"] += mine.get("plot") == figure["plot"]
                n["shows right"] += mine.get("shows") == figure["shows"]
    return n


def lines(n: Counter) -> list[tuple[str, str]]:
    """The counts as (what, value) rows for printing."""
    def share(a, b):
        return f"{n[a]}/{n[b]} ({n[a] / n[b]:.0%})" if n[b] else "-"

    def f1(name):
        p, r = n[f"{name} right"] / max(n[f"{name} given"], 1), n[f"{name} right"] / max(n[f"{name} wanted"], 1)
        return f"P {p:.0%}  R {r:.0%}  F1 {2 * p * r / max(p + r, 1e-9):.0%}"

    return [("answers that are JSON", " ".join(share(f"{t} json", f"{t} asked") for t in ("form", "methods", "figures"))),
            ("form: has statistics right", share("has_stats right", "form asked")),
            ("form: choices ticked", f1("choices"))] + [(f"   {key}", f1(key)) for key in LISTS] + [
            ("form: text fields filled as wanted", share("texts filled as wanted", "texts")),
            ("methods: capabilities", f1("capabilities")),
            ("methods: quotes in the excerpt", share("quotes in the excerpt", "quotes given")),
            ("figures: kind of plot right", share("plot right", "figures")),
            ("figures: shows mass spec right", share("shows right", "figures"))]


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit(__doc__)
    split = sys.argv[sys.argv.index("--split") + 1] if "--split" in sys.argv else "test"
    args = [a for a in args if a != split or "--split" not in sys.argv]
    folder, names = Path(args[0]).resolve(), args[1:] or ["base", "best"]
    rows = [json.loads(line) for line in (folder / "tune" / "data" / f"{split}.jsonl").read_text(encoding="utf-8").splitlines()]
    answers = {}
    for name in names:
        source = folder / "tune" / "run" / f"{split}_{name}.jsonl"
        answers[name] = {(a["accession"], a["task"]): a["output"] for a in map(json.loads, source.read_text(encoding="utf-8").splitlines())}
    asked = len(rows)
    rows = [r for r in rows if all((r["accession"], r["task"]) in answers[name] for name in names)]   # a run may have been cut short
    table = {name: lines(score(rows, answers[name])) for name in names}
    print(f"{len({r['accession'] for r in rows})} papers ({split}), {len(rows)} of {asked} examples answered by all")
    print(" " * 40 + "".join(name.ljust(34) for name in names))
    for at, (what, _) in enumerate(table[names[0]]):
        print(what.ljust(40) + "".join(table[name][at][1].ljust(34) for name in names))

if __name__ == "__main__":
    main()
