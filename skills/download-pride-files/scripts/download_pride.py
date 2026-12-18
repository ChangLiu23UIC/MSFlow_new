#!/usr/bin/env python3
"""Download the files of a public PRIDE dataset over HTTPS."""

import argparse
import csv
import fnmatch
import http.client
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import quote, urlsplit

LIST = "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{accession}/files?pageSize=100&page={page}"
ALLOWED_HOSTS = ("ebi.ac.uk",)
HEADERS = {"User-Agent": "msflow-pride-download", "Accept": "application/json"}


def check_url(url):
    """Only https to EBI, also after a redirect."""
    link = urlsplit(url)
    host = (link.hostname or "").lower()
    if link.scheme != "https" or not any(host == h or host.endswith("." + h) for h in ALLOWED_HOSTS):
        raise ValueError(f"Refusing to fetch {url}: downloads come only from ebi.ac.uk over https")


class _CheckedRedirects(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        check_url(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


_open = urllib.request.build_opener(_CheckedRedirects).open


def fetch(url, timeout=60):
    check_url(url)
    return _open(urllib.request.Request(url, headers=HEADERS), timeout=timeout)


def file_list(accession):
    files, page = [], 0
    while True:
        try:
            with fetch(LIST.format(accession=accession, page=page)) as reply:
                batch = json.load(reply)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return files
            raise
        if not batch:
            return files
        files += batch
        if len(batch) < 100:
            return files
        page += 1


def https_address(entry):
    for place in entry.get("publicFileLocations") or []:
        value = place.get("value", "")
        if value.startswith("ftp://ftp.pride.ebi.ac.uk/"):
            return "https://ftp.pride.ebi.ac.uk/" + quote(value[len("ftp://ftp.pride.ebi.ac.uk/"):])
    return ""


WAITS = (5, 30, 120)   # seconds to wait after a try that added nothing; the last is used from then on
EMPTY_TRIES = 10       # tries in a row that add nothing before a file is given up


def download(url, target, size, log):
    """Download to target, carrying on from a part file if one is there.

    PRIDE often closes a connection partway through a large file. Each try asks only for
    the rest, and a try that added something does not count against the file: it is given
    up only after EMPTY_TRIES tries in a row that added nothing. The part file is kept."""
    part = target.with_name(target.name + ".part")
    empty = 0
    while empty < EMPTY_TRIES:
        have = part.stat().st_size if part.exists() else 0
        if size and have > size:
            part.unlink()
            have = 0
        if size and have == size:
            part.replace(target)
            return True
        request = urllib.request.Request(url, headers={**HEADERS, "Accept": "*/*", **({"Range": f"bytes={have}-"} if have else {})})
        try:
            check_url(url)
            with _open(request, timeout=120) as reply:
                resumed = have and reply.status == 206
                with open(part, "ab" if resumed else "wb") as out:
                    done, last = (have if resumed else 0), time.time()
                    while True:
                        block = reply.read(1 << 20)
                        if not block:
                            break
                        out.write(block)
                        done += len(block)
                        if time.time() - last > 15:
                            print(f"  {target.name}: {done / 1e6:,.0f} of {size / 1e6:,.0f} MB", flush=True)
                            last = time.time()
            if size and part.stat().st_size != size:
                raise OSError(f"got {part.stat().st_size} bytes, expected {size}")
            part.replace(target)
            return True
        except (OSError, urllib.error.URLError, http.client.HTTPException) as e:
            now = part.stat().st_size if part.exists() else 0
            if now > have:
                empty = 0
                log(f"  {target.name}: the connection dropped at {now / 1e6:,.0f} of {size / 1e6:,.0f} MB ({e}). Carrying on from there.")
                time.sleep(2)
            else:
                empty += 1
                log(f"  {target.name}: a try added nothing new ({empty} of {EMPTY_TRIES}): {e}")
                if empty < EMPTY_TRIES:
                    time.sleep(WAITS[min(empty, len(WAITS)) - 1])
    return False


def fetch_all(chosen, out, log):
    """Download every chosen file, then go round the ones that failed once more. Returns how many are still missing."""
    def one_round(rows, label):
        missing = []
        for n, r in enumerate(rows, 1):
            target = out / r["name"]
            if target.exists() and (not r["bytes"] or target.stat().st_size == r["bytes"]):
                r["status"] = "already there"
                log(f"[{label}{n}/{len(rows)}] {r['name']}: already there")
                continue
            log(f"[{label}{n}/{len(rows)}] {r['name']} ({r['bytes'] / 1e6:,.0f} MB)")
            if download(r["url"], target, r["bytes"], log):
                r["status"] = "downloaded"
            else:
                r["status"] = "failed"
                missing.append(r)
        return missing

    missing = one_round(chosen, "")
    if missing:
        log(f"{len(missing)} file{'' if len(missing) == 1 else 's'} failed. Waiting a minute, then going round {'it' if len(missing) == 1 else 'them'} once more.")
        time.sleep(60)
        missing = one_round(missing, "again ")
    return len(missing)


def main():
    parser = argparse.ArgumentParser(description="Download a PRIDE dataset's files")
    parser.add_argument("--accession", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--file_type", default="raw", choices=["raw", "peak", "search", "result", "fasta", "other", "all"])
    parser.add_argument("--file_pattern", default="")
    parser.add_argument("--max_files", default="0")
    parser.add_argument("--max_total_gb", default="50")
    args = parser.parse_args()

    accession = args.accession.strip().upper()
    if not re.fullmatch(r"PXD\d{6}", accession):
        sys.exit(f"Error: '{args.accession}' is not a PRIDE accession (PXD and six digits).")
    if "/" in args.file_pattern or "\\" in args.file_pattern:
        sys.exit("Error: file_pattern is matched against file names and may not contain a folder.")
    try:
        max_files, max_gb = int(float(args.max_files)), float(args.max_total_gb)
    except ValueError:
        sys.exit("Error: max_files and max_total_gb must be numbers.")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(text):
        print(text, flush=True)
        lines.append(text)

    try:
        entries = file_list(accession)
    except (OSError, ValueError) as e:
        sys.exit(f"Error: could not get the file list for {accession} from PRIDE: {e}")
    if not entries:
        sys.exit(f"Error: PRIDE lists no files for {accession}. It may not exist, or may not be public yet.")

    rows = []
    for entry in entries:
        name = Path(entry.get("fileName", "")).name
        kind = ((entry.get("fileCategory") or {}).get("value") or "OTHER").lower()
        rows.append({"name": name, "type": kind, "bytes": int(entry.get("fileSizeBytes") or 0), "url": https_address(entry), "status": ""})
    chosen = [r for r in rows if r["name"] and r["url"] and (args.file_type == "all" or r["type"] == args.file_type)
              and (not args.file_pattern or fnmatch.fnmatch(r["name"].lower(), args.file_pattern.lower()))]
    chosen.sort(key=lambda r: r["name"])
    if max_files > 0:
        chosen = chosen[:max_files]
    kinds = {}
    for r in rows:
        kinds[r["type"]] = kinds.get(r["type"], 0) + 1
    log(f"{accession}: {len(rows)} files in PRIDE (" + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items())) + ")")

    def save_list():
        with open(out / "pride_files.tsv", "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["file", "type", "megabytes", "status"])
            for r in rows:
                writer.writerow([r["name"], r["type"], f"{r['bytes'] / 1e6:.1f}", r["status"]])

    def finish(code):
        save_list()
        (out / "download_log.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
        sys.exit(code)

    if not chosen:
        log(f"Error: no '{args.file_type}' file" + (f" fitting '{args.file_pattern}'" if args.file_pattern else "") +
            " in this dataset. pride_files.tsv lists what is there.")
        finish(1)
    total = sum(r["bytes"] for r in chosen) / 1e9
    log(f"Chosen: {len(chosen)} files, {total:.1f} GB")
    if total > max_gb:
        log(f"Error: that is more than the limit of {max_gb:g} GB. Raise max_total_gb, or narrow it with file_pattern or max_files.")
        finish(1)

    failed = fetch_all(chosen, out, log)
    log(f"Done: {len(chosen) - failed} of {len(chosen)} files are in {out}")
    finish(1 if failed else 0)


if __name__ == "__main__":
    main()
