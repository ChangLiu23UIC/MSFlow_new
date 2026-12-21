"""Draw PRIDE projects at random and download the open-access paper of each.

    python labelling/fetch_papers.py 100-papers --count 100 --seed 2026

Writes <folder>/pdf/<PXD>.pdf and <folder>/papers.json (one entry per paper: accession, PubMed id,
PMC id, DOI, title, journal, year, pdf). The PDF comes from PMC's open-data store. A paper that is not open access, or has no PDF there, is passed over and the next project is tried. Run again to carry on where it stopped.
"""
import argparse
import json
import random
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

PROJECTS = "https://www.ebi.ac.uk/pride/ws/archive/v3/projects?pageSize=100&page={page}"
PAPER = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&query={query}"
# PMC's open-data store: one folder per article version, PMC1234567.1/, with the PDF inside
STORE = "https://pmc-oa-opendata.s3.amazonaws.com/"
PER_PAGE = 3         # a page is 100 projects sent in near each other, so few are taken from each
PAGES = 300          # PRIDE has more than 30,000 public projects
AGENT = {"User-Agent": "python-urllib"}


def fetch(url: str, timeout: float = 120) -> bytes | None:
    """The body at url, or None after four tries."""
    for wait in (0, 5, 20, 60):
        time.sleep(wait)
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=timeout) as reply:
                return reply.read()
        except urllib.error.HTTPError as error:
            last = error
            if error.code in (400, 401, 403, 404):   # asking again will not help
                break
        except Exception as error:            # the next try, or give up, either way
            last = error
    print(f"  gave up on {url[:100]}: {last}", flush=True)
    return None


def projects(rng: random.Random):
    """PRIDE projects that name a PubMed paper, a few from each page, the pages in random order."""
    for page in rng.sample(range(PAGES), PAGES):
        body = fetch(PROJECTS.format(page=page))
        found = [p for p in json.loads(body or b"[]") if any(r.get("pubmedID") for r in p.get("references") or [])]
        rng.shuffle(found)
        yield from found[:PER_PAGE]


def open_access(pmid) -> dict | None:
    """Europe PMC's record of the paper if it is open access with full text there."""
    body = fetch(PAPER.format(query=urllib.parse.quote(f"EXT_ID:{pmid} AND SRC:MED")))
    results = json.loads(body or b"{}").get("resultList", {}).get("result") or []
    if results and results[0].get("isOpenAccess") == "Y" and results[0].get("pmcid"):
        return results[0]
    return None


def pdf_of(record: dict) -> bytes | None:
    """The article's PDF from PMC's open-data store (the newest version), or None if it holds none."""
    listing = fetch(STORE + "?list-type=2&prefix=" + record["pmcid"] + ".")
    keys = re.findall(r"<Key>([^<]+\.pdf)</Key>", (listing or b"").decode("utf-8", "replace"))
    main = [k for k in keys if re.fullmatch(r"(PMC\d+\.\d+)/\1\.pdf", k)] or keys   # not a supplementary PDF
    for key in sorted(main, key=lambda k: int(k.split("/")[0].split(".")[1]), reverse=True)[:1]:
        body = fetch(STORE + urllib.parse.quote(key))
        if body and body[:5] == b"%PDF-":
            return body
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder")
    parser.add_argument("--count", type=int, default=100)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()

    folder = Path(args.folder)
    (folder / "pdf").mkdir(parents=True, exist_ok=True)
    index = folder / "papers.json"
    papers = json.loads(index.read_text(encoding="utf-8")) if index.exists() else []
    seen = {p["pubmed"] for p in papers}
    passed = 0
    for project in projects(random.Random(args.seed)):
        if len(papers) >= args.count:
            break
        pmid = next(r["pubmedID"] for r in project["references"] if r.get("pubmedID"))
        if pmid in seen:
            continue
        seen.add(pmid)
        record = open_access(pmid)
        body = pdf_of(record) if record else None
        if not body:
            passed += 1
            continue
        accession = project["accession"]
        (folder / "pdf" / f"{accession}.pdf").write_bytes(body)
        papers.append({"accession": accession, "pubmed": pmid, "pmcid": record["pmcid"], "doi": record.get("doi"),
                       "title": record.get("title"), "journal": (record.get("journalInfo") or {}).get("journal", {}).get("title"),
                       "year": record.get("pubYear"), "pdf": f"pdf/{accession}.pdf"})
        index.write_text(json.dumps(papers, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"{len(papers):3d}  {accession}  {record['pmcid']}  {len(body) / 1e6:.1f} MB", flush=True)
    print(f"{len(papers)} papers in {folder}; {passed} projects passed over (not open access, or no PDF).", flush=True)


if __name__ == "__main__":
    main()
