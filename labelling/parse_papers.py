"""Read every PDF listed in <folder>/papers.json with MinerU.

    python labelling/parse_papers.py 100-papers

Each paper's text, pictures and tables go to <folder>/parsed/<hash>-pipeline/, and papers.json
gains "parsed" (that folder), "markdown" (the text file in it) and "pages" for the paper.
A paper already read is not read again; one MinerU fails on gets "error" and the rest carry on.
"""
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from msflow import pdf  # noqa: E402


def main() -> None:
    folder = Path(sys.argv[1])
    index = folder / "papers.json"
    papers = json.loads(index.read_text(encoding="utf-8"))
    for n, paper in enumerate(papers, 1):
        source = folder / paper["pdf"]
        digest = hashlib.sha256(source.read_bytes()).hexdigest()[:16]
        out = folder / "parsed" / f"{digest}-pipeline"
        started = time.time()
        try:
            doc = pdf.parse_pdf(source, cache_dir=folder / "parsed")
            text = sorted(out.glob("**/*.md"))
            paper.update(parsed=out.relative_to(folder).as_posix(), pages=doc.pages,
                         markdown=text[0].relative_to(folder).as_posix() if text else None)
            paper.pop("error", None)
            print(f"{n:3d}/{len(papers)}  {paper['accession']}  {doc.pages} pages  {time.time() - started:.0f} s", flush=True)
        except Exception as error:            # one unreadable PDF must not stop the other 99
            paper["error"] = str(error)[:500]
            print(f"{n:3d}/{len(papers)}  {paper['accession']}  FAILED: {paper['error'][:200]}", flush=True)
        index.write_text(json.dumps(papers, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"{sum('parsed' in p for p in papers)} read, {sum('error' in p for p in papers)} failed.", flush=True)


if __name__ == "__main__":
    main()
