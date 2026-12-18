#!/usr/bin/env python3
"""
Download protein FASTA databases from UniProt, NCBI, or direct URLs.

Supports common organisms by name, UniProt proteome IDs, and arbitrary URLs.
Optionally includes isoforms, filters to reviewed (Swiss-Prot) entries,
and appends common contaminant proteins.
"""

import argparse
import gzip
import re
import sys
from datetime import UTC, datetime
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import HTTPRedirectHandler, Request, build_opener

# Common organism name → UniProt proteome ID mapping
UNIPROT_PROTEOMES = {
    "human": "UP000005640",
    "mouse": "UP000000589",
    "rat": "UP000002494",
    "yeast": "UP000002311",
    "ecoli": "UP000000625",
    "e.coli": "UP000000625",
    "arabidopsis": "UP000006548",
    "drosophila": "UP000000803",
    "fly": "UP000000803",
    "zebrafish": "UP000000437",
    "chicken": "UP000000539",
    "pig": "UP000008227",
    "bovine": "UP000009136",
    "cow": "UP000009136",
}

# Scientific names, as papers write them
SCIENTIFIC_NAMES = {
    "homo sapiens": "UP000005640",
    "mus musculus": "UP000000589",
    "rattus norvegicus": "UP000002494",
    "saccharomyces cerevisiae": "UP000002311",
    "escherichia coli": "UP000000625",
    "escherichia coli k-12": "UP000000625",
    "escherichia coli k12": "UP000000625",
    "e. coli": "UP000000625",
    "arabidopsis thaliana": "UP000006548",
    "drosophila melanogaster": "UP000000803",
    "danio rerio": "UP000000437",
    "gallus gallus": "UP000000539",
    "sus scrofa": "UP000008227",
    "bos taurus": "UP000009136",
}


def find_reference_proteome(organism):
    """Ask UniProt for the reference proteome of an organism it was not told about. None if there is none."""
    import json
    from urllib.parse import quote

    name = re.sub(r"[^A-Za-z0-9 .\-]", " ", organism).strip()
    if not name:
        return None
    query = quote(f'(organism_name:"{name}") AND (reference:true)')
    url = f"https://rest.uniprot.org/proteomes/search?query={query}&fields=upid,organism,protein_count&size=1&format=json"
    try:
        check_url(url)
        with urlopen(Request(url, headers={"User-Agent": "msflow-download-fasta"}), timeout=60) as reply:
            results = json.load(reply).get("results") or []
    except (OSError, ValueError):
        return None
    if not results:
        return None
    found = results[0]
    print(f"UniProt reference proteome for '{organism}': {found.get('id')} ({(found.get('taxonomy') or {}).get('scientificName', '')})")
    return found.get("id")


# Common organism name → NCBI taxonomy ID mapping
NCBI_TAXONOMY = {
    "human": "9606",
    "mouse": "10090",
    "rat": "10116",
    "yeast": "559292",
    "ecoli": "83333",
    "e.coli": "83333",
    "arabidopsis": "3702",
    "drosophila": "7227",
    "fly": "7227",
    "zebrafish": "7955",
    "chicken": "9031",
    "pig": "9823",
    "bovine": "9913",
    "cow": "9913",
}


def resolve_uniprot_url(organism, reviewed_only=False, include_isoforms=False):
    """
    Build UniProt REST API URL for downloading a proteome.

    Args:
        organism: Organism name or UniProt proteome ID (e.g., "UP000005640")
        reviewed_only: Only include reviewed (Swiss-Prot) entries
        include_isoforms: Include protein isoforms

    Returns:
        tuple: (url, proteome_id)
    """
    # Resolve organism name to proteome ID
    if organism.upper().startswith("UP"):
        proteome_id = organism.upper()
    else:
        organism_key = organism.lower().strip()
        proteome_id = UNIPROT_PROTEOMES.get(organism_key) or SCIENTIFIC_NAMES.get(organism_key) or find_reference_proteome(organism)
        if not proteome_id:
            print(f"Error: Unknown organism '{organism}': UniProt has no reference proteome under that name.")
            print(f"Known short names: {', '.join(sorted(UNIPROT_PROTEOMES.keys()))}")
            print(
                "You can also pass a UniProt proteome ID directly (e.g., UP000005640)"
            )
            sys.exit(1)

    # Build UniProt REST API query
    query_parts = [f"(proteome:{proteome_id})"]
    if reviewed_only:
        query_parts.append("(reviewed:true)")

    query = quote(" AND ".join(query_parts))
    base_url = "https://rest.uniprot.org/uniprotkb/stream"
    params = f"?query={query}&format=fasta"

    if include_isoforms:
        params += "&includeIsoform=true"

    return f"{base_url}{params}", proteome_id


def resolve_ncbi_url(organism):
    """
    Build NCBI datasets URL for downloading a proteome.

    Args:
        organism: Organism name or NCBI taxonomy ID

    Returns:
        tuple: (url, taxonomy_id)
    """
    # Resolve organism name to taxonomy ID
    if organism.isdigit():
        tax_id = organism
    else:
        organism_key = organism.lower().strip()
        if organism_key not in NCBI_TAXONOMY:
            print(f"Error: Unknown organism '{organism}'")
            print(f"Known organisms: {', '.join(sorted(NCBI_TAXONOMY.keys()))}")
            print("You can also pass an NCBI taxonomy ID directly (e.g., 9606)")
            sys.exit(1)
        tax_id = NCBI_TAXONOMY[organism_key]

    url = (
        f"https://rest.uniprot.org/uniprotkb/stream"
        f"?query=(taxonomy_id:{tax_id})&format=fasta"
    )

    return url, tax_id


ALLOWED_HOSTS = ("uniprot.org", "ebi.ac.uk", "ncbi.nlm.nih.gov", "thegpm.org")


def check_url(url):
    """Only https links to the sequence database hosts are fetched, redirects included."""
    from urllib.parse import urlsplit

    link = urlsplit(url)
    host = (link.hostname or "").lower()
    if link.scheme != "https" or not any(host == h or host.endswith("." + h) for h in ALLOWED_HOSTS):
        print(f"Refusing to download from {url}: only https links to {', '.join(ALLOWED_HOSTS)} are allowed.")
        sys.exit(1)


class _CheckedRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        check_url(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


urlopen = build_opener(_CheckedRedirects).open


def download_file(url, output_path):
    """
    Download a file from URL with progress reporting.

    Args:
        url: URL to download
        output_path: Local path to save the file

    Returns:
        int: Number of bytes downloaded
    """
    print(f"Downloading from: {url}")
    check_url(url)

    req = Request(url)
    req.add_header("User-Agent", "AgentFlow/1.0 (proteomics workflow tool)")

    try:
        response = urlopen(req, timeout=300)
    except HTTPError as e:
        print(f"HTTP Error {e.code}: {e.reason}")
        sys.exit(1)
    except URLError as e:
        print(f"URL Error: {e.reason}")
        sys.exit(1)

    content_length = response.headers.get("Content-Length")
    if content_length:
        total_size = int(content_length)
        print(f"File size: {total_size / (1024 * 1024):.1f} MB")
    else:
        total_size = None
        print("File size: unknown (streaming)")

    downloaded = 0
    chunk_size = 1024 * 1024  # 1 MB chunks

    # Read all data first (may need decompression)
    raw_data = bytearray()
    while True:
        chunk = response.read(chunk_size)
        if not chunk:
            break
        raw_data.extend(chunk)
        downloaded += len(chunk)
        mb = downloaded / (1024 * 1024)
        if total_size:
            pct = (downloaded / total_size) * 100
            print(f"\rProgress: {mb:.1f} MB ({pct:.0f}%)", end="")
        else:
            print(f"\rDownloaded: {mb:.1f} MB", end="")

    print()  # newline after progress

    # Decompress if gzipped
    data = bytes(raw_data)
    if url.endswith(".gz") or data[:2] == b"\x1f\x8b":
        print("Decompressing gzipped data...")
        data = gzip.decompress(data)

    # Write to output
    with open(output_path, "wb") as f:
        f.write(data)

    return len(data)


def combine(organisms, output_path, reviewed_only, include_isoforms):
    """Download each organism's proteome and write them as one database, each entry once.

    Returns (addresses, proteome ids, bytes written)."""
    urls, ids, seen, size = [], [], set(), 0
    with open(output_path, "w", encoding="utf-8", newline="\n") as out:
        for n, organism in enumerate(organisms, 1):
            url, proteome_id = resolve_uniprot_url(organism, reviewed_only=reviewed_only, include_isoforms=include_isoforms)
            part = output_path.with_name(f"{output_path.name}.{n}.part")
            download_file(url, str(part))
            kept, keep = 0, False
            with open(part, encoding="utf-8", errors="replace") as src:
                for line in src:
                    if line.startswith(">"):
                        name = line[1:].split()[0] if line[1:].split() else line
                        keep = name not in seen
                        seen.add(name)
                        kept += keep
                    if keep and line.strip():
                        out.write(line.rstrip("\r\n") + "\n")
            part.unlink()
            if not kept:
                print(f"Error: no sequences came back for '{organism}'.")
                sys.exit(1)
            print(f"{organism}: {kept} sequences ({proteome_id})")
            urls.append(url)
            ids.append(proteome_id)
    size = output_path.stat().st_size
    return " ; ".join(urls), ", ".join(ids), size


def validate_fasta(file_path):
    """
    Validate that a file is in FASTA format.

    Args:
        file_path: Path to the file

    Returns:
        int: Number of sequences found
    """
    seq_count = 0

    with open(file_path) as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                seq_count += 1
            elif seq_count == 0:
                print(
                    f"Warning: Non-header line before first sequence at line {line_num}"
                )
                return 0

    if seq_count == 0:
        print("Error: No sequences found in downloaded file")
        return 0

    print(f"Validated: {seq_count} protein sequences found")
    return seq_count


def append_contaminants(output_path):
    """
    Append common contaminant proteins (cRAP) to the FASTA file.

    Uses a minimal set of common contaminants (keratins, trypsin, BSA, etc.)
    when the full cRAP database cannot be downloaded.

    Args:
        output_path: Path to FASTA file to append to

    Returns:
        int: Number of contaminant sequences appended
    """
    crap_url = "https://ftp.thegpm.org/fasta/cRAP/crap.fasta"
    print("Downloading cRAP contaminant database...")

    try:
        req = Request(crap_url)
        req.add_header("User-Agent", "AgentFlow/1.0 (proteomics workflow tool)")
        response = urlopen(req, timeout=60)
        contaminant_data = response.read().decode("utf-8")

        contaminant_count = contaminant_data.count(">")
        if contaminant_count > 0:
            with open(output_path, "a") as f:
                if not contaminant_data.startswith("\n"):
                    f.write("\n")
                f.write(contaminant_data)
            print(f"Appended {contaminant_count} contaminant sequences")
            return contaminant_count
        else:
            print("Warning: cRAP download returned no sequences")
            return 0

    except (HTTPError, URLError) as e:
        print(f"Warning: Could not download cRAP database: {e}")
        print("Continuing without contaminants")
        return 0


def write_log(
    log_path,
    source,
    url,
    organism,
    proteome_id,
    output_path,
    seq_count,
    file_size,
    contaminant_count,
    options,
):
    """Write download metadata to log file."""
    with open(log_path, "w") as f:
        f.write("FASTA Download Log\n")
        f.write("=" * 50 + "\n\n")
        f.write(f"Timestamp: {datetime.now(UTC).isoformat()}\n")
        f.write(f"Source: {source}\n")
        f.write(f"URL: {url}\n")
        if organism:
            f.write(f"Organism: {organism}\n")
        if proteome_id:
            f.write(f"Proteome/Taxonomy ID: {proteome_id}\n")
        f.write(f"Output file: {output_path}\n")
        f.write(f"File size: {file_size / (1024 * 1024):.2f} MB\n")
        f.write(f"Protein sequences: {seq_count}\n")
        if contaminant_count > 0:
            f.write(f"Contaminant sequences: {contaminant_count}\n")
            f.write(f"Total sequences: {seq_count + contaminant_count}\n")
        f.write("\nOptions:\n")
        for key, value in options.items():
            f.write(f"  {key}: {value}\n")

    print(f"Download log written to: {log_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Download protein FASTA databases from UniProt, NCBI, or URL"
    )
    parser.add_argument(
        "--source",
        choices=["uniprot", "ncbi", "url"],
        default="uniprot",
        help="Download source (default: uniprot)",
    )
    parser.add_argument(
        "--organism",
        help="Organism name (e.g., human, mouse, yeast) or proteome/taxonomy ID. Several, separated by commas, make one database (UniProt only)",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output FASTA file path",
    )
    parser.add_argument(
        "--url",
        help="Direct URL to FASTA file (required when source=url)",
    )
    parser.add_argument(
        "--reviewed_only",
        action="store_true",
        help="Download only reviewed (Swiss-Prot) entries (UniProt only)",
    )
    parser.add_argument(
        "--include_isoforms",
        action="store_true",
        help="Include protein isoforms (UniProt only)",
    )
    parser.add_argument(
        "--include_contaminants",
        action="store_true",
        help="Append common contaminant proteins (cRAP database)",
    )

    args = parser.parse_args()

    # Validate arguments
    if args.source in ("uniprot", "ncbi") and not args.organism:
        print(f"Error: --organism is required when source={args.source}")
        sys.exit(1)

    if args.source == "url" and not args.url:
        print("Error: --url is required when source=url")
        sys.exit(1)

    # Ensure output directory exists
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Resolve download URL
    proteome_id = None
    organisms = [o.strip() for o in re.split(r"[,;]", args.organism or "") if o.strip()]
    several = args.source == "uniprot" and len(organisms) > 1     # one database of all of them
    if several:
        url = ""
    elif args.source == "uniprot":
        url, proteome_id = resolve_uniprot_url(
            args.organism,
            reviewed_only=args.reviewed_only,
            include_isoforms=args.include_isoforms,
        )
    elif args.source == "ncbi":
        url, proteome_id = resolve_ncbi_url(args.organism)
    else:
        url = args.url

    # Download
    print("\nDownloading FASTA database...")
    print(f"Source: {args.source}")
    if args.organism:
        print(f"Organism: {args.organism}")
    print(f"Output: {args.output}")
    print()

    if several:
        url, proteome_id, file_size = combine(organisms, output_path, args.reviewed_only, args.include_isoforms)
    else:
        file_size = download_file(url, str(output_path))
    print(f"\nDownload complete: {file_size / (1024 * 1024):.2f} MB")

    # Validate
    print("\nValidating FASTA format...")
    seq_count = validate_fasta(str(output_path))
    if seq_count == 0:
        print("Error: Downloaded file is not valid FASTA format")
        sys.exit(1)

    # Append contaminants if requested
    contaminant_count = 0
    if args.include_contaminants:
        contaminant_count = append_contaminants(str(output_path))

    # Write log
    log_path = str(output_path.parent / "download_log.txt")
    options = {
        "reviewed_only": args.reviewed_only,
        "include_isoforms": args.include_isoforms,
        "include_contaminants": args.include_contaminants,
    }
    write_log(
        log_path,
        source=args.source,
        url=url,
        organism=args.organism,
        proteome_id=proteome_id,
        output_path=str(output_path),
        seq_count=seq_count,
        file_size=file_size,
        contaminant_count=contaminant_count,
        options=options,
    )

    # Summary
    total = seq_count + contaminant_count
    print("\nSummary:")
    print(f"  Protein sequences: {seq_count}")
    if contaminant_count > 0:
        print(f"  Contaminant sequences: {contaminant_count}")
        print(f"  Total sequences: {total}")
    print(f"  Output file: {args.output}")
    print(f"  Log file: {log_path}")


if __name__ == "__main__":
    main()
