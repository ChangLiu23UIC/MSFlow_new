"""A page to check by hand what statistics each paper used.

    python labelling/review.py 100-papers            then open http://127.0.0.1:8200

Reads <folder>/papers.json and MinerU's output under <folder>/parsed/ (see parse_papers.py), and
shows each paper's statistics passages, figures, tables and full text beside a form. A paper not
yet labelled starts from the model's guess when guess.py has made one. What is entered is saved to <folder>/labels/<PXD>.json, one file per paper, as it is typed.
"""
import html
import json
import re
import sys
from pathlib import Path

import uvicorn
from fastapi import Body, FastAPI, HTTPException, Request
from fastapi.responses import FileResponse
from starlette.middleware.trustedhost import TrustedHostMiddleware

HERE = Path(__file__).resolve().parent

# Words that mark a passage about statistics or quantification. Shown highlighted.
STAT_WORDS = (
    r"t-?test|anova|limma|wilcoxon|mann[- ]whitney|kruskal|fisher'?s? exact|chi-?squared?|permutation|"
    r"benjamini|hochberg|bonferroni|false discovery rate|\bfdr\b|q-?values?|p-?values?|adjusted p|\bp\s*[<≤=]\s*0?\.\d+|"
    r"fold[- ]change|log2|significan\w+|statistic\w+|differential\w*|msstats|perseus|\bsam\b|saint\w*|deseq2?|edger|"
    r"normali[sz]\w+|imput\w+|missing values?|replicates?|label-?free|\blfq\b|\btmt\w*|itraq|silac|\bdia\b|"
    r"data-independent|spectral count\w*|volcano|principal component|\bpca\b|enrichment|gene ontology|\bgsea\b"
)
_STAT = re.compile(STAT_WORDS, re.I)
_STRONG = re.compile(r"t-?test|anova|limma|wilcoxon|mann[- ]whitney|kruskal|permutation|benjamini|bonferroni|"
                     r"false discovery rate|q-?value|p-?value|adjusted p|\bp\s*[<≤=]\s*0?\.\d+|fold[- ]change|"
                     r"msstats|perseus|saint|statistical", re.I)
_ALLOWED = {"table", "thead", "tbody", "tr", "td", "th", "sup", "sub", "b", "i", "em", "strong", "br"}


def clean_table(body: str) -> str:
    """A table's HTML with only table tags kept: it came out of a PDF, so it is not trusted."""
    def tag(part: str) -> str:
        found = re.fullmatch(r"<(/?)\s*([a-zA-Z0-9]+)([^<>]*)>", part)
        if not found:                       # not a whole tag: shown as the characters it is
            return html.escape(part)
        closing, name, rest = found.group(1), found.group(2).lower(), found.group(3)
        if name not in _ALLOWED:
            return ""
        spans = "".join(f' {k.lower()}="{v}"' for k, v in re.findall(r"\b(colspan|rowspan)\s*=\s*[\"']?(\d{1,3})", rest, re.I))
        return f"<{closing}{name}{'' if closing else spans}>"
    parts = re.split(r"(<[^>]*>)", body or "")
    return "".join(tag(p) if p.startswith("<") else html.escape(html.unescape(p)) for p in parts)


def _joined(value) -> str:
    return " ".join(value) if isinstance(value, list) else (value or "")


def content(folder: Path, paper: dict) -> dict:
    """One paper as the page shows it: text blocks, statistics passages, figures and tables."""
    base = folder / paper["parsed"]
    lists = sorted(p for p in base.glob("**/*_content_list.json"))
    if not lists:
        raise HTTPException(404, "MinerU's output for this paper is missing.")
    where = lists[0].parent.relative_to(folder).as_posix()
    blocks = json.loads(lists[0].read_text(encoding="utf-8"))

    text, passages, figures, tables, pending, heading = [], [], [], [], [], ""
    for b in blocks:
        kind, page = b.get("type"), b.get("page_idx", 0) + 1
        if kind == "text":
            words = (b.get("text") or "").strip()
            if not words:
                continue
            if b.get("text_level"):
                heading = words
            text.append({"text": words, "heading": bool(b.get("text_level")), "page": page})
            if not b.get("text_level") and (len(_STRONG.findall(words)) >= 1 and len(_STAT.findall(words)) >= 2):
                passages.append({"text": words, "section": heading, "page": page})
        elif kind == "list":
            for item in b.get("list_items") or []:
                text.append({"text": str(item), "heading": False, "page": page})
        elif kind in ("image", "chart") and b.get("img_path"):
            pending.append({"src": f"{where}/{b['img_path']}", "page": page})
            caption = _joined(b.get(f"{kind}_caption")).strip()
            note = _joined(b.get(f"{kind}_footnote")).strip()
            if len(caption) > 20:          # a legend closes the group of panels above it
                figures.append({"images": pending, "caption": caption, "note": note, "page": page})
                pending = []
        elif kind == "table":
            tables.append({"caption": _joined(b.get("table_caption")).strip(), "note": _joined(b.get("table_footnote")).strip(),
                           "html": clean_table(b.get("table_body") or ""), "page": page,
                           "src": f"{where}/{b['img_path']}" if b.get("img_path") else None})
    if pending:
        figures.append({"images": pending, "caption": "", "note": "", "page": pending[0]["page"]})
    for n, figure in enumerate(figures, 1):
        named = re.match(r"\s*((?:Supplementa\w+\s+)?(?:Fig(?:ure)?\.?|Scheme)\s*S?\d+)", figure["caption"], re.I)
        figure["id"] = named.group(1) if named else f"picture group {n}"
    return {"paper": paper, "text": text, "passages": passages, "figures": figures, "tables": tables,
            "highlight": STAT_WORDS}


def create_app(folder: Path) -> FastAPI:
    folder = folder.resolve()
    labels = folder / "labels"
    labels.mkdir(exist_ok=True)
    app = FastAPI(title="Paper statistics review")
    # Only this machine's own browser, on the page's own address: another site must not reach it.
    app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost"])

    def papers() -> list[dict]:
        return json.loads((folder / "papers.json").read_text(encoding="utf-8"))

    def paper_of(accession: str) -> dict:
        if not re.fullmatch(r"PXD\d{6}", accession):
            raise HTTPException(404, "Not a PXD accession.")
        found = next((p for p in papers() if p["accession"] == accession), None)
        if not found:
            raise HTTPException(404, "No such paper in papers.json.")
        return found

    def saved(accession: str) -> dict:
        path = labels / f"{accession}.json"
        return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}

    @app.get("/api/papers")
    def listing() -> list[dict]:
        return [{"accession": p["accession"], "title": p.get("title"), "journal": p.get("journal"), "year": p.get("year"),
                 "pages": p.get("pages"), "parsed": "parsed" in p, "status": saved(p["accession"]).get("status", "")}
                for p in papers()]

    @app.get("/api/papers/{accession}")
    def one(accession: str) -> dict:
        paper = paper_of(accession)
        if "parsed" not in paper:
            raise HTTPException(404, "This paper has not been read by MinerU: " + paper.get("error", "run parse_papers.py"))
        # A second reader's correction (corrected.py) is shown in place of the model's first guess (guess.py).
        guess = next((f for f in (folder / kind / f"{accession}.json" for kind in ("corrected", "guesses")) if f.exists()), None)
        guessed = json.loads(guess.read_text(encoding="utf-8")) if guess else {}
        return {**content(folder, paper), "labels": saved(accession),
                "guess": guessed.get("guess"), "guess_model": guessed.get("model")}

    @app.put("/api/papers/{accession}/labels")
    def save(accession: str, request: Request, body: dict = Body(...)) -> dict:
        origin = request.headers.get("origin")
        if origin and not re.fullmatch(r"http://(127\.0\.0\.1|localhost)(:\d+)?", origin):
            raise HTTPException(403, "Labels can be saved only from this page.")
        paper = paper_of(accession)
        if len(json.dumps(body)) > 200_000:
            raise HTTPException(413, "Too much to save for one paper.")
        record = {"accession": accession, "pubmed": paper.get("pubmed"), "doi": paper.get("doi"), **body}
        (labels / f"{accession}.json").write_text(json.dumps(record, indent=1, ensure_ascii=False), encoding="utf-8")
        return {"saved": True}

    @app.get("/files/{path:path}")
    def file(path: str) -> FileResponse:
        target = (folder / path).resolve()
        inside = target.is_relative_to(folder / "parsed") or target.is_relative_to(folder / "pdf")
        if not inside or target.suffix.lower() not in (".jpg", ".jpeg", ".png", ".pdf") or not target.is_file():
            raise HTTPException(404, "No such file.")
        return FileResponse(target)

    @app.get("/")
    def page() -> FileResponse:
        return FileResponse(HERE / "review.html")

    return app


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    uvicorn.run(create_app(Path(sys.argv[1])), host="127.0.0.1", port=int(sys.argv[2]) if len(sys.argv) > 2 else 8200)
