"""Ask the model for a first guess at each paper's labels, for a person to correct.

    python labelling/guess.py 100-papers            (the model server must be running, see the README)

For every paper read by MinerU it sends the statistics passages, then the figure legends, to the
model (the same one MSFlow uses for the analyses) and writes <folder>/guesses/<PXD>.json. The guess
is kept apart from the person's labels in <folder>/labels/, so the two can be compared later.
A paper that already has a guess is passed over; --again asks for all of them once more.
"""
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import review  # noqa: E402
from msflow import analyses, config  # noqa: E402

# The choices of the form (labelling/review.html holds the same lists).
QUANT = ["Label-free (DDA)", "DIA", "TMT", "iTRAQ", "SILAC", "Dimethyl labelling", "Spectral counting",
         "Targeted (PRM/SRM)", "None: identification only"]
TESTS = ["Student's t-test", "Welch's t-test", "Paired t-test", "Moderated t-test (limma)", "ANOVA", "Mann-Whitney / Wilcoxon",
         "Kruskal-Wallis", "MSstats model", "Perseus permutation FDR (SAM)", "SAINT / interaction scoring",
         "Fisher's exact / enrichment only", "Fold change only, no test"]
CORRECTION = ["Not stated", "None", "Benjamini-Hochberg", "Permutation-based FDR", "Bonferroni", "Storey q-value"]
SOFTWARE = ["MaxQuant", "Perseus", "Proteome Discoverer", "FragPipe / MSFragger", "DIA-NN", "Spectronaut", "Skyline", "Mascot",
            "Scaffold", "PEAKS", "R / Bioconductor", "MSstats", "Python", "GraphPad Prism", "Excel"]
PLOTS = ["Volcano", "Heatmap", "PCA / clustering", "Bar chart", "Box / violin", "Scatter / correlation", "Venn / UpSet", "Network",
         "Enrichment (GO, pathway)", "Line / profile", "Spectrum / chromatogram", "Schematic / workflow", "Gel / blot",
         "Microscopy", "Structure", "Other"]
SHOWS = ["Mass spec data", "Partly mass spec", "Not mass spec"]

MAX_PASSAGES = 24000        # characters of passages sent; the model's window is 24k tokens
MAX_LEGEND = 1200           # characters of one legend sent


# A choice is kept only if the paper has the words for it: the model is small and ticks boxes freely.
WORDS = {
    "Label-free (DDA)": r"label-?free|\blfq\b|maxlfq|ibaq|precursor intensit", "DIA": r"\bdia\b|data-independent|swath",
    "TMT": r"\btmt|tandem mass tag", "iTRAQ": r"itraq", "SILAC": r"silac|stable isotope labell?ing (by|with) amino",
    "Dimethyl labelling": r"dimethyl", "Spectral counting": r"spectral count|\bnsaf\b|empai|spectrum count",
    "Targeted (PRM/SRM)": r"\b[ps]rm\b|\bmrm\b|reaction monitoring",
    "Student's t-test": r"t-?\s?test", "Welch's t-test": r"welch", "Paired t-test": r"paired",
    "Moderated t-test (limma)": r"limma|moderated", "ANOVA": r"anova|analysis of variance",
    "Mann-Whitney / Wilcoxon": r"mann|wilcoxon", "Kruskal-Wallis": r"kruskal", "MSstats model": r"msstats",
    "Perseus permutation FDR (SAM)": r"permutation|\bsam\b|significance analysis of microarrays",
    "SAINT / interaction scoring": r"saint|compass|mist score", "Fisher's exact / enrichment only": r"fisher|hypergeometric",
    "Fold change only, no test": r"fold", "Benjamini-Hochberg": r"benjamini|hochberg|\bbh\b",
    "Permutation-based FDR": r"permutation", "Bonferroni": r"bonferroni", "Storey q-value": r"storey|q-?value",
    "MaxQuant": r"maxquant", "Perseus": r"perseus", "Proteome Discoverer": r"proteome discoverer",
    "FragPipe / MSFragger": r"fragpipe|msfragger", "DIA-NN": r"dia-?nn", "Spectronaut": r"spectronaut", "Skyline": r"skyline",
    "Mascot": r"mascot", "Scaffold": r"scaffold", "PEAKS": r"\bPEAKS\b", "R / Bioconductor": r"(?-i:\bR\b)|bioconductor|rstudio",
    "MSstats": r"msstats", "Python": r"python", "GraphPad Prism": r"prism|graphpad", "Excel": r"excel",
}


def _choice(options):
    return {"type": "array", "maxItems": 5, "items": {"type": "string", "enum": options}}


_TEXT = {"type": "string"}
PAPER = {"type": "object", "additionalProperties": False, "properties": {
    "has_stats": {"type": "string", "enum": ["yes", "no", "unsure"]},
    "quantification": _choice(QUANT), "quantification_other": _TEXT,
    "tests": _choice(TESTS), "tests_other": _TEXT,
    "correction": _choice(CORRECTION), "correction_other": _TEXT,
    "p_cutoff": _TEXT, "fc_cutoff": _TEXT, "normalization": _TEXT, "imputation": _TEXT, "filtering": _TEXT,
    "replicates": _TEXT, "software": _choice(SOFTWARE), "software_other": _TEXT,
    "comparisons": {"type": "array", "items": _TEXT},
}}
PAPER["required"] = list(PAPER["properties"])
FIGURES = {"type": "object", "additionalProperties": False, "required": ["figures"], "properties": {
    "figures": {"type": "array", "items": {"type": "object", "additionalProperties": False, "required": ["id", "plot", "shows"],
                                           "properties": {"id": _TEXT, "plot": {"type": "string", "enum": PLOTS},
                                                          "shows": {"type": "string", "enum": SHOWS}}}}}}

PAPER_PROMPT = """You read passages from a proteomics paper and fill in a form about the statistics used on its \
MASS SPECTROMETRY PROTEOMICS data. Ignore statistics that are only about RNA sequencing, western blots, microscopy or \
cell assays.

Rules:
- Use only what the passages say. Leave a text field as an empty string, and a list empty, when the passages do not say.
- has_stats: "yes" if a statistical test or a significance cutoff is applied to protein or peptide quantities; "no" if \
the proteomics is only identification or description; "unsure" if you cannot tell.
- tests: the tests applied to the proteomics data. "Fold change only, no test" when proteins are called changed by fold \
change alone. Put a test that is not in the list in tests_other.
- correction: "Not stated" when a test is used and no multiple-testing correction is named.
- p_cutoff and fc_cutoff: as the paper writes them, for example "adjusted p < 0.05", "|log2FC| > 1".
- normalization, imputation, filtering, replicates: a few words each, as the paper states them.
- comparisons: each as "A vs B", using the paper's names for the groups.
- software: programs used to process or analyse the proteomics data."""

FIGURE_PROMPT = """You read the legends of a paper's figures. For each one give the main kind of plot, and whether the \
figure shows mass spectrometry proteomics data ("Mass spec data"), only partly ("Partly mass spec"), or something else \
such as RNA data, blots, microscopy or a drawing ("Not mass spec"). Return every figure, with the id exactly as given."""


def _arrange(reply: dict, paper_text: str) -> dict:
    """The model's reply as the page's form holds it: each choice once, and only if the paper has the words for it."""
    guess = {}
    for key, value in reply.items():
        if isinstance(value, list) and key != "comparisons":
            value = [v for v in dict.fromkeys(value) if v not in WORDS or re.search(WORDS[v], paper_text, re.I)]
        if value not in ("", [], None):
            guess[key] = value
    if isinstance(guess.get("comparisons"), list):
        guess["comparisons"] = "\n".join(dict.fromkeys(c.strip() for c in guess["comparisons"] if c.strip()))
    return guess


def guess_paper(folder: Path, paper: dict, ask=analyses.ask_model) -> dict:
    shown = review.content(folder, paper)
    passages, used = [], 0
    for p in shown["passages"]:
        piece = f"[{p['section']}]\n{p['text']}"
        if used + len(piece) > MAX_PASSAGES:
            break
        passages.append(piece)
        used += len(piece)
    guess = {"has_stats": "no" if not passages else "unsure"}
    if passages:
        reply = ask([{"role": "system", "content": PAPER_PROMPT},
                     {"role": "user", "content": f"Title: {paper.get('title')}\n\nPassages:\n\n" + "\n\n".join(passages)}], PAPER)
        guess = _arrange(json.loads(reply), "\n".join(b["text"] for b in shown["text"]))
    legends = [f for f in shown["figures"] if f["caption"]]
    if legends:
        listing = "\n\n".join(f"id: {f['id']}\nlegend: {f['caption'][:MAX_LEGEND]}" for f in legends)
        reply = json.loads(ask([{"role": "system", "content": FIGURE_PROMPT}, {"role": "user", "content": listing}], FIGURES))
        known = {f["id"] for f in legends}
        guess["figures"] = {f["id"]: {"plot": f["plot"], "shows": f["shows"]} for f in reply["figures"] if f["id"] in known}
    return guess


def main() -> None:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    folder, again = Path(sys.argv[1]).resolve(), "--again" in sys.argv
    out = folder / "guesses"
    out.mkdir(exist_ok=True)
    papers = [p for p in json.loads((folder / "papers.json").read_text(encoding="utf-8")) if "parsed" in p]
    failed = 0
    for n, paper in enumerate(papers, 1):
        target = out / f"{paper['accession']}.json"
        if target.exists() and not again:
            continue
        started = time.time()
        try:
            guess = guess_paper(folder, paper)
        except Exception as error:            # one paper the model fails on must not stop the rest
            failed += 1
            print(f"{n:3d}/{len(papers)}  {paper['accession']}  FAILED: {str(error)[:200]}", flush=True)
            continue
        record = {"accession": paper["accession"], "model": config.dag_model(), "guess": guess}
        target.write_text(json.dumps(record, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"{n:3d}/{len(papers)}  {paper['accession']}  stats: {guess.get('has_stats')}  tests: {guess.get('tests')}  "
              f"{time.time() - started:.0f} s", flush=True)
    print(f"{len(list(out.glob('PXD*.json')))} guesses in {out}; {failed} failed.", flush=True)


if __name__ == "__main__":
    main()
