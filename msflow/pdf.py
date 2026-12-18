"""PDF -> typed blocks, via MinerU (backend: pipeline).

MinerU returns a content_list.json of CLASSIFIED blocks rather than a wall of text:
`text_level == 1` is the title, `text_level == 2` are section headings, and running
heads, footers and page numbers are labelled so they can be dropped. That is what makes
"the Methods section" a lookup instead of a lexical search.

Two costs shape this module. Extraction is slow (~51 s for two pages on CPU), so every
result is cached by content hash. MinerU pulls in torch, so it is imported INSIDE the
call — importing this module must stay cheap for the de-novo path, which never parses
a PDF.

The backend is a parameter: moving to `vlm-engine` or `vlm-http-client` later is a
config change, not a rewrite. It is always passed explicitly, because MinerU's CLI
defaults to `hybrid-engine` as of 3.4.2.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import logging
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)

# Blocks that carry no body text. MinerU labels them, so we can drop them outright.
_CHROME = {"header", "footer", "page_number"}

# The top-level sections a paper is made of, by the names journals give them. MinerU
# puts EVERY heading at level 2, so "4. Materials and Methods" and "4.6. Protein
# Evaluation by SILAC" cannot be told apart by level — only by name. A heading is a
# boundary when, numbering stripped, it IS one of these names; a subsection heading
# ("4.6. Protein Evaluation...") never is, so it never ends the section it belongs to.
_TOP_LEVEL = {
    "introduction": ("introduction", "background"),
    "results": ("results", "results and discussion"),
    "discussion": ("discussion",),
    "methods": ("methods", "materials and methods", "material and methods",
                "methods and materials", "experimental procedures", "experimental section",
                "experimental", "star methods", "star★methods", "method details",
                "online methods", "methods summary", "key resources table"),
    "conclusions": ("conclusions", "conclusion", "concluding remarks"),
    # Everything after the body: none of it is evidence about the experiment.
    "references": ("references", "bibliography", "literature cited", "acknowledgments",
                   "acknowledgements", "author contributions", "funding",
                   "conflicts of interest", "declaration of interests",
                   "declaration of competing interest", "data availability",
                   "data availability statement", "supplementary materials",
                   "supplemental information", "supporting information",
                   "abbreviations", "institutional review board statement",
                   "informed consent statement"),
}
_CANONICAL = {alias: name for name, aliases in _TOP_LEVEL.items() for alias in aliases}

# "4. ", "4.6. ", "IV. ", "B. " — a section number in front of a heading.
_NUMBERING = re.compile(r"^\s*(?:\d+(?:\.\d+)*|[IVX]+|[A-Z])\.?\s+")


def canonical_section(heading: str) -> str | None:
    """The top-level section a heading opens, or None for a subsection or a stray.

    The match is on the whole heading after the numbering is removed, so "Results"
    matches and "Results of the SILAC screen" does not.
    """
    label = _NUMBERING.sub("", heading or "").strip().rstrip(".:").lower()
    label = re.sub(r"\s+", " ", label)
    return _CANONICAL.get(label)

# Overridable so a server does not write extraction artefacts into this repo.
DEFAULT_CACHE = Path(
    os.getenv("MSFLOW_PDF_CACHE") or Path(__file__).parent.parent / "data" / "pdf_cache"
)


@dataclass
class Block:
    type: str
    text: str
    level: int | None
    page: int


@dataclass
class Document:
    blocks: list[Block] = field(default_factory=list)
    markdown: str = ""  # MinerU's own .md rendering of the same extraction

    @property
    def pages(self) -> int:
        return max((b.page for b in self.blocks), default=-1) + 1

    @property
    def text(self) -> str:
        return "\n".join(b.text for b in self.blocks if b.type == "text" and b.text)

    @property
    def title(self) -> str | None:
        """The paper's title: the first top-level heading, unless that is the journal's name.

        Some journals (Cell Press) print their name as the first heading, with the title under
        it and again on the article's first page. So among the headings of the first two pages,
        one that is printed twice is the title; failing that, a short first heading (three
        words or fewer) gives way to a longer one after it."""
        # Footnote marks ("Mechanisms <sup>†</sup>") are not part of the title.
        heads = [re.sub(r"\s*<sup>.*?</sup>", "", b.text).strip() for b in self.blocks
                 if b.type == "text" and b.level == 1 and b.text.strip() and b.page <= 1]
        if not heads:
            return next((re.sub(r"\s*<sup>.*?</sup>", "", b.text).strip() for b in self.blocks
                         if b.type == "text" and b.level == 1 and b.text.strip()), None)
        twice = next((h for h in heads if heads.count(h) > 1), None)
        if twice:
            return twice
        if len(heads[0].split()) <= 3:
            return next((h for h in heads[1:] if len(h.split()) >= 4), heads[0])
        return heads[0]

    def section(self, *names: str) -> str:
        """Text under the first heading matching any of `names`, up to the next heading."""
        wanted = {n.strip().lower() for n in names}
        out: list[str] = []
        collecting = False
        for b in self.blocks:
            if b.type != "text" or not b.text:
                continue
            if b.level is not None and b.level >= 2:
                if collecting:
                    break
                label = b.text.strip().lower()
                collecting = any(w in label or label in w for w in wanted)
                continue
            if collecting:
                out.append(b.text)
        return "\n".join(out)

    def top_sections(self) -> dict[str, str]:
        """The paper split at its top-level headings (see `canonical_section`).

        Keys are the canonical names ("methods", "results", ...) plus "front" for
        whatever precedes the first recognised heading — title and abstract. Subsection
        headings stay inside the text as lines: they say what the paragraphs below are
        about, and the model reads them too. Figure and table captions are included —
        plots are named there ("Figure 5. Venn diagram ..."), not in the prose. A paper
        whose headings MinerU did not recognise comes back as "front" alone — the caller
        then falls back to `text`.
        """
        parts: dict[str, list[str]] = {"front": []}
        current = "front"
        for b in self.blocks:
            if not b.text:
                continue
            if b.type == "text" and b.level is not None and b.level >= 2:
                name = canonical_section(b.text)
                if name:
                    current = name
                    parts.setdefault(current, [])
                    continue
            parts[current].append(b.text)
        return {k: "\n".join(v) for k, v in parts.items()}


_CAPTION_KEYS = ("image_caption", "img_caption", "table_caption", "chart_caption")
_MARKUP = re.compile(r"</?(?:sup|sub|b|i)>")


def _caption(b: dict) -> str:
    """A figure/table block's caption as plain text. MinerU sometimes emits every word
    in its own <sup> tag ('<sup>Figure</sup> <sup>5.</sup>'); the tags go, the words stay."""
    parts = [c for k in _CAPTION_KEYS for c in (b.get(k) or []) if c]
    text = _MARKUP.sub("", " ".join(parts))
    return re.sub(r"\s+", " ", text).strip()


def load_content_list(path: str | Path) -> Document:
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    blocks = [
        Block(type=b.get("type", "text"),
              text=(b.get("text") or "").strip() if b.get("type", "text") == "text" else _caption(b),
              level=b.get("text_level"), page=b.get("page_idx", 0))
        for b in raw
        if b.get("type") not in _CHROME
    ]
    return Document(blocks=blocks)


def _mineru_importable() -> bool:
    return importlib.util.find_spec("mineru") is not None


def _mineru_executable() -> str | None:
    """The MinerU CLI, if this environment has one on PATH."""
    return os.getenv("MSFLOW_MINERU_CMD") or shutil.which("mineru")


def _run_mineru(pdf_bytes: bytes, out_dir: Path, backend: str,
                pages: tuple[int, int] | None) -> None:
    """Extract via MinerU, in-process or through the CLI.

    MinerU's dependency tree is heavy and opinionated — `transformers` pins
    `huggingface-hub <1.0`, which some hosts cannot accept (full pydantic-ai 1.x
    requires >=1.3.4). Running the CLI from a separate environment gives those hosts
    MinerU without sharing its dependency graph.

    The CLI is preferred whenever one is found (MSFLOW_MINERU_CMD, else PATH): torch
    then loads in a child process, never in the web server. In-process is the fallback.
    """
    exe = _mineru_executable()
    if exe:
        _run_mineru_cli(exe, pdf_bytes, out_dir, backend, pages)
        return
    if _mineru_importable():
        _run_mineru_inprocess(pdf_bytes, out_dir, backend, pages)
        return
    raise RuntimeError(
        "MinerU is not installed. Install it with `pip install \"mineru[pipeline]>=3.4,<4\" six`, "
        "or point MSFLOW_MINERU_CMD at a mineru executable in another environment."
    )


def _run_mineru_cli(exe: str, pdf_bytes: bytes, out_dir: Path, backend: str,
                    pages: tuple[int, int] | None) -> None:
    """Shell out to the MinerU CLI, which may live in a different environment."""
    out_dir.mkdir(parents=True, exist_ok=True)
    staged = out_dir / "doc.pdf"
    staged.write_bytes(pdf_bytes)

    cmd = [exe, "-p", str(staged), "-o", str(out_dir), "-b", backend]
    if pages:
        cmd += ["-s", str(pages[0]), "-e", str(pages[1])]

    logger.info("MinerU CLI: %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                            errors="replace", check=False)
    staged.unlink(missing_ok=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"mineru CLI failed (exit {result.returncode}): "
            f"{(result.stderr or result.stdout or '').strip()[:500]}"
        )


def _run_mineru_inprocess(pdf_bytes: bytes, out_dir: Path, backend: str,
                          pages: tuple[int, int] | None) -> None:
    """Call MinerU's Python API. Imported here so torch never loads on module import."""
    from mineru.cli.common import do_parse

    start, end = pages if pages else (0, None)
    do_parse(
        output_dir=str(out_dir),
        pdf_file_names=["doc"],
        pdf_bytes_list=[pdf_bytes],
        # MinerU's 'ch' OCR model covers English; 'en' is not one of its choices.
        p_lang_list=["ch"],
        backend=backend,
        parse_method="auto",
        start_page_id=start,
        end_page_id=end,
        f_draw_layout_bbox=False,   # debug artefacts we never read
        f_draw_span_bbox=False,
        f_dump_model_output=False,
        f_dump_orig_pdf=False,
        f_dump_middle_json=False,
    )


def parse_pdf(pdf_path: str | Path, backend: str = "pipeline",
              cache_dir: str | Path | None = None,
              pages: tuple[int, int] | None = None) -> Document:
    """Extract a PDF into typed blocks, caching by content hash."""
    pdf_path = Path(pdf_path)
    pdf_bytes = pdf_path.read_bytes()
    digest = hashlib.sha256(pdf_bytes).hexdigest()[:16]

    root = Path(cache_dir) if cache_dir else DEFAULT_CACHE
    out_dir = root / f"{digest}-{backend}"

    hits = sorted(out_dir.glob("**/*_content_list.json"))
    if not hits:
        logger.info("MinerU %s: extracting %s (not cached)", backend, pdf_path.name)
        out_dir.mkdir(parents=True, exist_ok=True)
        _run_mineru(pdf_bytes, out_dir, backend, pages)
        hits = sorted(out_dir.glob("**/*_content_list.json"))
    if not hits:
        raise RuntimeError(f"MinerU produced no content_list.json under {out_dir}")
    doc = load_content_list(hits[0])
    md = sorted(hits[0].parent.glob("*.md"))
    doc.markdown = md[0].read_text(encoding="utf-8") if md else doc.text
    return doc


def extract_text(pdf_path: str | Path) -> str:
    """Back-compat entry point for spec_gen."""
    return parse_pdf(pdf_path).text
