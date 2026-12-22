"""Check, and put in place, a second reader's corrections of the model's guesses.

    python labelling/corrected.py 100-papers check [PXD...]     check <folder>/claude/out/<PXD>.json
    python labelling/corrected.py 100-papers install            copy the checked forms to <folder>/corrected/
    python labelling/corrected.py 100-papers tally              count every method and plot over all papers

A corrected file holds "form" (the fields of the review page, with the same choices), "methods" (every
statistic, processing step and kind of plot the paper uses, each with a short quote from the paper) and
"gemma_errors" (what the first guess had wrong). The review page shows a corrected form in place of the
first guess; the person's own labels in <folder>/labels/ stay apart from both.
"""
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import guess  # noqa: E402

LISTS = {"quantification": guess.QUANT, "tests": guess.TESTS, "correction": guess.CORRECTION, "software": guess.SOFTWARE}
TEXTS = ["quantification_other", "tests_other", "correction_other", "software_other", "p_cutoff", "fc_cutoff",
         "normalization", "imputation", "filtering", "replicates", "comparisons", "notes"]
KINDS = ["test", "correction", "processing", "plot", "analysis"]
DATA = ["mass spec", "other"]


def _plain(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", text.lower())


def problems(folder: Path, accession: str) -> list[str]:
    """What is wrong with one corrected file; an empty list when it can be used."""
    source = folder / "claude" / "out" / f"{accession}.json"
    if not source.exists():
        return ["no file"]
    try:
        record = json.loads(source.read_text(encoding="utf-8"))
    except ValueError as error:
        return [f"not JSON: {error}"]
    given = json.loads((folder / "claude" / "input" / f"{accession}.json").read_text(encoding="utf-8"))
    found, form = [], record.get("form")
    if record.get("accession") != accession or not isinstance(form, dict):
        return ["accession or form missing"]
    if form.get("has_stats") not in ("yes", "no", "unsure"):
        found.append("has_stats must be yes, no or unsure")
    for key, options in LISTS.items():
        value = form.get(key, [])
        if not isinstance(value, list) or any(v not in options for v in value):
            found.append(f"{key}: not all from the form's choices: {value}")
    for key in TEXTS:
        if not isinstance(form.get(key, ""), str):
            found.append(f"{key} must be text")
    extra = set(form) - set(LISTS) - set(TEXTS) - {"has_stats", "figures"}
    if extra:
        found.append(f"fields the form does not have: {sorted(extra)}")
    known = {f["id"] for f in given["figures"]}
    figures = form.get("figures", {})
    if set(figures) != known:
        found.append(f"figures must be exactly the given ids; missing {sorted(known - set(figures))}, "
                     f"unknown {sorted(set(figures) - known)}")
    for name, figure in figures.items():
        if figure.get("plot") not in guess.PLOTS or figure.get("shows") not in guess.SHOWS:
            found.append(f"figure {name}: plot or shows not from the form's choices")
    paper = _plain(Path(given["markdown"]).read_text(encoding="utf-8"))
    methods = record.get("methods")
    if not isinstance(methods, list):
        return found + ["methods must be a list"]
    for n, m in enumerate(methods):
        if m.get("kind") not in KINDS or m.get("data") not in DATA or not m.get("name"):
            found.append(f"method {n}: kind, data or name is wrong: {m.get('kind')}, {m.get('data')}, {m.get('name')}")
        quote = _plain(m.get("quote", ""))
        if len(quote) < 8 or quote not in paper:
            found.append(f"method {n} ({m.get('name')}): the quote is not in the paper word for word")
    if not isinstance(record.get("gemma_errors"), list):
        found.append("gemma_errors must be a list")
    return found


def accessions(folder: Path) -> list[str]:
    return [p["accession"] for p in json.loads((folder / "papers.json").read_text(encoding="utf-8")) if "parsed" in p]


def install(folder: Path) -> int:
    target = folder / "corrected"
    target.mkdir(exist_ok=True)
    done = 0
    for accession in accessions(folder):
        if problems(folder, accession):
            continue
        record = json.loads((folder / "claude" / "out" / f"{accession}.json").read_text(encoding="utf-8"))
        form = {k: v for k, v in record["form"].items() if v not in ("", [], None)}
        (target / f"{accession}.json").write_text(json.dumps(
            {"accession": accession, "model": record.get("model", "claude-fable-5-2"), "guess": form},
            indent=1, ensure_ascii=False), encoding="utf-8")
        done += 1
    return done


def tally(folder: Path) -> dict:
    """Every method by kind and name, with the papers that use it, on mass spectrometry data and on other data."""
    counts = defaultdict(lambda: defaultdict(set))
    for accession in accessions(folder):
        source = folder / "claude" / "out" / f"{accession}.json"
        if not source.exists():
            continue
        for m in json.loads(source.read_text(encoding="utf-8")).get("methods", []):
            counts[(m.get("kind"), m.get("data"))][m.get("name", "").strip().lower()].add(accession)
    return {f"{kind} / {data}": dict(Counter({name: len(p) for name, p in names.items()}).most_common())
            for (kind, data), names in sorted(counts.items(), key=lambda item: str(item[0]))}


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    folder, action = Path(sys.argv[1]).resolve(), sys.argv[2]
    if action == "check":
        bad = 0
        for accession in sys.argv[3:] or accessions(folder):
            found = problems(folder, accession)
            bad += bool(found)
            print(f"{accession}: " + ("ok" if not found else "\n   " + "\n   ".join(found)))
        print(f"{bad} with problems.")
    elif action == "install":
        print(f"{install(folder)} corrected forms in {folder / 'corrected'}")
    elif action == "tally":
        print(json.dumps(tally(folder), indent=1, ensure_ascii=False))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
