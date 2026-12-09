#!/usr/bin/env python3
"""HTTP service around extract.py: give a PXD, get its search parameters as JSON.

The model is loaded once at start-up; requests are answered one at a time on
the GPU (a lock), and every result is cached on disk, so a PXD is only read by
the model once per adapter. Standard library only (no web framework needed).

Endpoints:
  GET  /                            the web page: type a PXD, see its parameters, download the FragPipe workflow
  GET  /health                      {"status": "ok", "model": bool, "adapter": ..., "cached": n}
  GET  /extract/PXD000164           one record (the same JSON object extract.py writes per line)
         ?refresh=1                 ignore the cache and re-extract
  POST /extract  {"accessions": ["PXD000164", ...], "refresh": false}
                                    {"results": [record, ...]} in the given order
  GET  /project/PXD000164           title, instruments and protocols (for the page)
  GET  /workflow/PXD000164          FragPipe workflow (MSFragger + MSBooster + Percolator), fragpipe_export.py
  GET  /fasta/PXD000164             the species' UniProt proteomes as one FASTA (cached per proteome)
Records the service extracted carry "timing": {"extract_seconds", "extracted_at"}
(kept in the cache), and "from_cache": true when served from it.
A record that could not be extracted is {"accession": ..., "error": "..."} (HTTP 502
for a single GET); errors are not cached. Unknown or malformed accessions -> 400.

Usage:
    python serve.py                               # http://127.0.0.1:8000, model on the GPU
    python serve.py --port 8080 --host 0.0.0.0    # reachable from other machines
    python serve.py --no-model                    # protocol parser + API + defaults, no GPU
    curl http://127.0.0.1:8000/extract/PXD000164

From another app (Python):
    rec = requests.get("http://127.0.0.1:8000/extract/PXD000164").json()
    rec["parameters"]["species"]["effective_value"]      # {"names": ["Mus musculus"]}
    rec["parameters"]["species"]["fasta"][0]["url"]      # UniProt reference proteome download
    {f: p["effective_value"] for f, p in rec["parameters"].items()}   # the final values only
From a browser (CORS is open):
    fetch("http://127.0.0.1:8000/extract/PXD000164").then(r => r.json())
"""
import argparse
import ast
import json
import re
import sys
import threading
import time
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import extract
import fragpipe_export

ROOT = Path(__file__).parent
ACC = re.compile(r"^PXD\d{6}$")
MAX_BATCH = 50
PAGE = ROOT / "webapp" / "index.html"


class Service:
    def __init__(self, args):
        self.use_sdrf = not args.no_sdrf
        self.sources = extract.Sources(ROOT / args.data, ROOT / args.data / "sdrf_cache")
        self.extractor = None
        if not args.no_model:
            print(f"loading {args.model} + {args.adapter} ...", file=sys.stderr, flush=True)
            # a local folder (relative to this file) or a Hugging Face id such as ibm-granite/granite-4.2-3b
            local = lambda p: str(ROOT / p) if (ROOT / p).exists() else p
            self.extractor = extract.TextExtractor(local(args.model), local(args.adapter), args.max_new)
        # one cache folder per adapter (or for the parser-only mode), so a new adapter starts clean
        tag = "no-model" if args.no_model else re.sub(r"[^\w.-]+", "_", Path(args.adapter).parent.name)
        self.cache = ROOT / args.cache / tag
        self.cache.mkdir(parents=True, exist_ok=True)
        self.adapter = None if args.no_model else args.adapter
        self.lock = threading.Lock()  # one extraction at a time: one model on one GPU
        self.fasta_cache = ROOT / args.cache / "fasta"
        self.fasta_lock = threading.Lock()

    def get(self, acc, refresh=False):
        path = self.cache / f"{acc}.json"
        if not refresh and path.exists():
            return dict(json.loads(path.read_text(encoding="utf-8")), from_cache=True)
        with self.lock:
            if not refresh and path.exists():  # done by another request while this one waited
                return dict(json.loads(path.read_text(encoding="utf-8")), from_cache=True)
            t0 = time.time()
            try:
                rec = extract.extract_one(acc, self.sources, self.extractor, self.use_sdrf)
            except Exception as e:
                print(f"{acc}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
                return {"accession": acc, "error": f"{type(e).__name__}: {e}"}
            secs = round(time.time() - t0, 1)
            print(f"{acc}: extracted in {secs}s", file=sys.stderr, flush=True)
            rec["timing"] = {"extract_seconds": secs, "extracted_at": time.strftime("%Y-%m-%d %H:%M:%S")}
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(rec, ensure_ascii=False), encoding="utf-8")
            tmp.replace(path)
            return rec

    def project(self, acc):
        """What the page shows next to the parameters (the local dump stores lists as strings)."""
        p = self.sources.project(acc) or {}
        lst = lambda v: ast.literal_eval(v) if isinstance(v, str) and v.startswith("[") else (v or [])
        return {"accession": acc, "title": p.get("title"), "submission_date": p.get("submissionDate"),
                "instruments": [i.get("name") for i in lst(p.get("instruments")) if isinstance(i, dict)],
                "sample_protocol": p.get("sampleProcessingProtocol"),
                "data_protocol": p.get("dataProcessingProtocol")}

    def fasta(self, rec):
        """One FASTA of the record's species: each UniProt download cached by its URL's query."""
        self.fasta_cache.mkdir(parents=True, exist_ok=True)
        parts = []
        for f in rec["parameters"]["species"].get("fasta") or []:
            path = self.fasta_cache / (re.sub(r"[^\w.-]+", "_", f["url"].split("query=", 1)[1]) + ".fasta")
            with self.fasta_lock:
                if not path.exists():
                    t0 = time.time()
                    tmp = path.with_suffix(".tmp")
                    with urllib.request.urlopen(f["url"], timeout=600) as r, tmp.open("wb") as out:
                        while chunk := r.read(1 << 20):
                            out.write(chunk)
                    tmp.replace(path)
                    print(f"FASTA {f['species']}: {path.stat().st_size >> 10} kB in {time.time() - t0:.1f}s",
                          file=sys.stderr, flush=True)
            parts.append(path)
        return parts


def make_handler(service):
    class Handler(BaseHTTPRequestHandler):
        def send(self, code, obj):
            self.send_bytes(code, json.dumps(obj, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")

        def send_bytes(self, code, body, ctype, filename=None):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Access-Control-Allow-Origin", "*")
            if filename:
                self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
            self.end_headers()
            self.wfile.write(body)

        def send_files(self, paths, ctype, filename):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(sum(p.stat().st_size for p in paths)))
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
            self.end_headers()
            for p in paths:
                with p.open("rb") as f:
                    while chunk := f.read(1 << 20):
                        self.wfile.write(chunk)

        def do_OPTIONS(self):  # CORS preflight for POST from a browser
            self.send_response(204)
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.end_headers()

        def do_GET(self):
            url = urlparse(self.path)
            parts = [p for p in url.path.split("/") if p]
            if parts == ["health"]:
                return self.send(200, {"status": "ok", "model": service.extractor is not None,
                                       "adapter": service.adapter,
                                       "cached": sum(1 for _ in service.cache.glob("PXD*.json"))})
            if parts in ([], ["index.html"]):
                return self.send_bytes(200, PAGE.read_bytes(), "text/html; charset=utf-8")
            if len(parts) == 2 and parts[0] in ("extract", "project", "workflow", "fasta"):
                acc = parts[1].upper()
                if not ACC.match(acc):
                    return self.send(400, {"error": f"not a PXD accession: {parts[1]}"})
                if parts[0] == "project":
                    try:
                        return self.send(200, service.project(acc))
                    except Exception as e:
                        return self.send(502, {"accession": acc, "error": f"{type(e).__name__}: {e}"})
                refresh = parse_qs(url.query).get("refresh", ["0"])[0] in ("1", "true", "yes")
                rec = service.get(acc, refresh and parts[0] == "extract")
                if "error" in rec:
                    return self.send(502, rec)
                if parts[0] == "workflow":
                    text = fragpipe_export.workflow(rec)[0]
                    return self.send_bytes(200, text.encode("utf-8"), "text/plain; charset=utf-8", f"{acc}.workflow")
                if parts[0] == "fasta":
                    try:
                        paths = service.fasta(rec)
                    except Exception as e:
                        return self.send(502, {"accession": acc, "error": f"FASTA download: {type(e).__name__}: {e}"})
                    if not paths:
                        return self.send(404, {"accession": acc, "error": "no species, no FASTA"})
                    return self.send_files(paths, "text/plain; charset=utf-8", f"{acc}.fasta")
                return self.send(200, rec)
            self.send(404, {"error": "use GET /, /health, /extract/<PXD>, /project/<PXD>, /workflow/<PXD>, "
                                     "/fasta/<PXD> or POST /extract"})

        def do_POST(self):
            if urlparse(self.path).path.rstrip("/") != "/extract":
                return self.send(404, {"error": "use POST /extract"})
            try:
                body = json.loads(self.rfile.read(int(self.headers.get("Content-Length") or 0)) or b"{}")
                accs = [str(a).upper() for a in body["accessions"]]
            except (ValueError, KeyError, TypeError):
                return self.send(400, {"error": 'body must be JSON: {"accessions": ["PXD...", ...]}'})
            bad = [a for a in accs if not ACC.match(a)]
            if bad:
                return self.send(400, {"error": f"not PXD accessions: {bad}"})
            if len(accs) > MAX_BATCH:
                return self.send(400, {"error": f"at most {MAX_BATCH} accessions per request"})
            refresh = bool(body.get("refresh"))
            self.send(200, {"results": [service.get(a, refresh) for a in accs]})

        def log_message(self, fmt, *args):
            print(f"{self.address_string()} {fmt % args}", file=sys.stderr, flush=True)

    return Handler


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--host", default="127.0.0.1", help="0.0.0.0 to accept other machines")
    ap.add_argument("--port", type=int, default=8000)
    ap.add_argument("--adapter", default="runs/granite-species-v6/best")
    ap.add_argument("--model", default="models/granite-4.2-3b")
    ap.add_argument("--max-new", type=int, default=2048)
    ap.add_argument("--no-model", action="store_true", help="no LLM: protocol parser + API + defaults only")
    ap.add_argument("--no-sdrf", action="store_true", help="no SDRF fallback (protocol > API > default)")
    ap.add_argument("--data", default="data")
    ap.add_argument("--cache", default="runs/serve_cache", help="one JSON file per PXD, per adapter")
    args = ap.parse_args()

    service = Service(args)
    server = ThreadingHTTPServer((args.host, args.port), make_handler(service))
    print(f"serving on http://{args.host}:{args.port}  (cache: {service.cache})", file=sys.stderr, flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
