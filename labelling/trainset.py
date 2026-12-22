"""Turn the corrected papers into examples for tuning the model that reads a paper's statistics.

    python labelling/trainset.py 100-papers        -> 100-papers/tune/data/{train,val,test}.jsonl

Three questions are asked of each paper, each one example:

  form     the review form (has statistics, tests, correction, cutoffs, software, comparisons), from the
           excerpt of the paper that MSFlow itself sends the model (msflow.analyses.excerpt)
  methods  every test, correction, processing step, analysis and plot used on the mass spectrometry
           data, as a capability from labelling/catalogue.py (each maps to a skill) with a quote
  figures  for each figure legend, the kind of plot and whether it shows mass spectrometry data

The answers come from <folder>/claude/out/<PXD>.json, where a second reader saw the whole paper. The
model sees only the excerpt, so an answer is kept only as far as the excerpt supports it: a choice
needs the paper's words for it in the excerpt, a text needs its numbers and half its words there, and a
method needs its quote there. Otherwise the model would be taught to state what it cannot see.

Papers are split by accession, within each value of "has statistics": 7 in 10 to train, 1 to choose
the checkpoint (val), 2 held out to measure (test). A line is {accession, task, system, user, target}.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import catalogue  # noqa: E402
import guess  # noqa: E402
import review  # noqa: E402
from msflow import analyses  # noqa: E402

MAX_EXCERPT = 14000         # characters of excerpt in one example: with 20000 a training step ran out of a 16 GB card
MAX_QUOTE_WORDS = 30
TEXT_FIELDS = ["quantification_other", "tests_other", "correction_other", "p_cutoff", "fc_cutoff", "normalization",
               "imputation", "filtering", "replicates", "software_other"]

# The capabilities a graph node can do: the ones of the catalogue that a skill covers.
CAPABILITIES = list(dict.fromkeys(title for _, title, _, skill in catalogue.CAPABILITIES if skill not in ("", "-")))

METHODS_PROMPT = """You read excerpts of a proteomics paper and list what the authors did with their MASS \
SPECTROMETRY PROTEOMICS data after the database search: every statistical test, multiple-testing correction, \
processing step (normalisation, imputation, filtering, ...), follow-up analysis and kind of plot.

Rules:
- capability: one of the names below, exactly as written. Leave out anything that none of them fits.
- quote: up to 30 words copied word for word from the excerpts that show the paper did this.
- One entry per capability, in the order the excerpts give them.
- Leave out what was applied only to other data (RNA sequencing, western blots, microscopy, cell assays), and the \
database search itself.
- An empty list when the excerpts show none.

Capabilities:
""" + "\n".join(f"- {title}" for title in CAPABILITIES)

METHODS = {"type": "object", "additionalProperties": False, "required": ["methods"], "properties": {
    "methods": {"type": "array", "items": {"type": "object", "additionalProperties": False, "required": ["capability", "quote"],
                                           "properties": {"capability": {"type": "string", "enum": CAPABILITIES},
                                                          "quote": {"type": "string"}}}}}}
SCHEMAS = {"form": guess.PAPER, "methods": METHODS, "figures": guess.FIGURES}


def _plain(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", text.lower())


def supported(text: str, source: str) -> bool:
    """Whether `source` could have given `text`: every number of it, and half its longer words, are there."""
    low = source.lower()
    numbers = re.findall(r"\d+(?:\.\d+)?", text)
    words = re.findall(r"[a-z]{4,}", text.lower())
    return all(n in low for n in numbers) and sum(w in low for w in words) * 2 >= len(words)


def span(quote: str, source: str) -> str | None:
    """The quote as `source` writes it (a quote is matched on its letters and digits alone), or None."""
    wanted = _plain(quote)
    kept = [(at, c) for at, c in enumerate(source.lower()) if c.isascii() and c.isalnum()]
    start = "".join(c for _, c in kept).find(wanted)
    if len(wanted) < 8 or start < 0:
        return None
    found = source[kept[start][0]:kept[start + len(wanted) - 1][0] + 1]
    return " ".join(found.split()[:MAX_QUOTE_WORDS])


def form_target(form: dict, source: str) -> dict:
    """The corrected form in the shape of guess.PAPER, holding only what `source` supports."""
    target = {}
    for key in guess.PAPER["properties"]:
        value = form.get(key, "")
        if key == "has_stats":
            target[key] = value if value in ("yes", "no", "unsure") else "unsure"
        elif key == "comparisons":
            lines = value.splitlines() if isinstance(value, str) else list(value or [])
            target[key] = [line.strip() for line in lines if line.strip() and supported(line, source)]
        elif key in TEXT_FIELDS:
            target[key] = value if value and supported(value, source) else ""
        else:
            target[key] = [v for v in value or [] if v not in guess.WORDS or re.search(guess.WORDS[v], source, re.I)]
    return target


def methods_target(methods: list[dict], source: str) -> dict:
    """One entry per capability that a skill covers and whose quote is in `source`, in the reader's order."""
    found = {}
    for m in methods:
        if m.get("data") != "mass spec":
            continue
        title, skill = catalogue.capability(m["kind"], m["name"])
        quote = span(m.get("quote", ""), source) if skill not in ("", "-") and title not in found else None
        if quote:
            found[title] = quote
    return {"methods": [{"capability": title, "quote": quote} for title, quote in found.items()]}


def split_of(accessions_by_stats: dict[str, list[str]]) -> dict[str, str]:
    """accession -> train, val or test: within each answer to "has statistics", in an order fixed by a hash."""
    parts = {}
    for group in accessions_by_stats.values():
        for n, accession in enumerate(sorted(group, key=lambda a: hashlib.sha1(a.encode()).hexdigest())):
            parts[accession] = ("train", "train", "train", "test", "train", "train", "val", "train", "test", "train")[n % 10]
    return parts


def examples(folder: Path, paper: dict) -> list[dict]:
    """The examples of one paper (no form or methods example when the paper has no excerpt, no figures one without legends)."""
    accession = paper["accession"]
    record = json.loads((folder / "claude" / "out" / f"{accession}.json").read_text(encoding="utf-8"))
    given = json.loads((folder / "claude" / "input" / f"{accession}.json").read_text(encoding="utf-8"))
    out = []

    def add(task, system, user, target):
        out.append({"accession": accession, "task": task, "system": system, "user": user,
                    "target": json.dumps(target, ensure_ascii=False)})

    limit, analyses.MAX_EXCERPT_CHARS = analyses.MAX_EXCERPT_CHARS, MAX_EXCERPT
    try:
        excerpt = analyses.excerpt(Path(given["markdown"]).read_text(encoding="utf-8"))
    finally:
        analyses.MAX_EXCERPT_CHARS = limit
    if excerpt:
        user = f"Title: {paper.get('title')}\n\nExcerpts:\n\n{excerpt}"
        add("form", guess.PAPER_PROMPT.replace("passages", "excerpts"), user, form_target(record["form"], excerpt))
        add("methods", METHODS_PROMPT, user, methods_target(record["methods"], excerpt))
    legends = [f for f in review.content(folder, paper)["figures"] if f["caption"]]
    labelled = record["form"].get("figures", {})
    legends = [f for f in legends if f["id"] in labelled]
    if legends:
        listing = "\n\n".join(f"id: {f['id']}\nlegend: {f['caption'][:guess.MAX_LEGEND]}" for f in legends)
        add("figures", guess.FIGURE_PROMPT, listing, {"figures": [
            {"id": f["id"], "plot": labelled[f["id"]]["plot"], "shows": labelled[f["id"]]["shows"]} for f in legends]})
    return out


def main() -> None:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    folder = Path(sys.argv[1]).resolve()
    papers = [p for p in json.loads((folder / "papers.json").read_text(encoding="utf-8"))
              if "parsed" in p and (folder / "claude" / "out" / f"{p['accession']}.json").exists()]
    by_stats = {}
    for p in papers:
        record = json.loads((folder / "claude" / "out" / f"{p['accession']}.json").read_text(encoding="utf-8"))
        by_stats.setdefault(record["form"].get("has_stats"), []).append(p["accession"])
    parts = split_of(by_stats)
    lines = {"train": [], "val": [], "test": []}
    for p in papers:
        lines[parts[p["accession"]]] += examples(folder, p)
    out = folder / "tune" / "data"
    out.mkdir(parents=True, exist_ok=True)
    for part, rows in lines.items():
        (out / f"{part}.jsonl").write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in rows), encoding="utf-8")
        tasks = {t: sum(r["task"] == t for r in rows) for t in SCHEMAS}
        print(f"{part:5s} {len({r['accession'] for r in rows}):3d} papers, {len(rows):3d} examples {tasks}")
    print(f"written to {out}")


if __name__ == "__main__":
    main()
