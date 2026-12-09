#!/usr/bin/env python3
"""
STRING-DB functional enrichment from differential-expression results.

Takes a DEG/differential-expression table (gene/protein identifiers plus
optional log2 fold-change and FDR columns), maps the identifiers to STRING,
runs functional enrichment via the STRING REST API, and exports:

- enrichment_results.csv : enriched terms sorted by FDR
- network.png            : STRING interaction network image
- string_link.txt        : a permanent, shareable STRING URL

Network calls use only the Python standard library (urllib) and are made
exclusively from main(); the pure helpers below are importable and offline.
"""

import argparse
import io
import os
import sys
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd

STRING_API_BASE = "https://string-db.org/api"


def load_data(path):
    """
    Load a tabular file into a DataFrame.

    Supports .csv, .tsv, .txt (tab-delimited) and Excel (.xlsx/.xls).

    Args:
        path: Path to the input file.

    Returns:
        pandas.DataFrame with the file contents.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    elif ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    else:
        raise ValueError(f"Unsupported file format: {ext}")


def extract_identifiers(
    df,
    gene_column,
    logfc_column=None,
    top_n=None,
    fdr_column=None,
    fdr_threshold=None,
):
    """
    Extract a list of gene/protein identifiers from a DEG DataFrame.

    Optionally filters to significant rows (by ``fdr_threshold`` applied to
    ``fdr_column``) and limits the result to the ``top_n`` rows with the
    largest absolute log2 fold-change (when ``logfc_column`` is given).

    This function performs no network access.

    Args:
        df: Input DataFrame.
        gene_column: Column holding gene/protein identifiers.
        logfc_column: Optional column with log2 fold-change values.
        top_n: Optional cap on the number of identifiers returned.
        fdr_column: Optional column with FDR/adjusted p-values.
        fdr_threshold: Optional FDR cutoff; rows with FDR <= threshold are kept.

    Returns:
        A list of identifier strings (duplicates and missing values removed).
    """
    if gene_column not in df.columns:
        raise ValueError(f"Gene column '{gene_column}' not found in data")

    work = df.copy()

    # Filter to significant rows by FDR threshold.
    if fdr_threshold is not None and fdr_column is not None:
        if fdr_column not in work.columns:
            raise ValueError(f"FDR column '{fdr_column}' not found in data")
        work = work[work[fdr_column].notna()]
        work = work[work[fdr_column] <= fdr_threshold]

    # Drop rows without an identifier.
    work = work[work[gene_column].notna()]

    # Rank by absolute log2 fold-change when available.
    if logfc_column is not None:
        if logfc_column not in work.columns:
            raise ValueError(f"Log2FC column '{logfc_column}' not found in data")
        work = work[work[logfc_column].notna()]
        work = work.reindex(work[logfc_column].abs().sort_values(ascending=False).index)

    if top_n is not None:
        work = work.head(top_n)

    identifiers = work[gene_column].astype(str).tolist()

    # Remove duplicates while preserving order.
    seen = set()
    unique = []
    for ident in identifiers:
        if ident not in seen:
            seen.add(ident)
            unique.append(ident)
    return unique


def build_api_params(identifiers, species, caller_identity):
    """
    Build the request parameter dict for a STRING API call.

    Identifiers are joined with carriage returns (%0d when URL-encoded), which
    is the separator the STRING REST API expects.

    This function performs no network access.

    Args:
        identifiers: List of gene/protein identifiers.
        species: NCBI taxonomy id (e.g. "9606" for human).
        caller_identity: Identifier for your application/script.

    Returns:
        A dict of request parameters.
    """
    return {
        "identifiers": "\r".join(str(i) for i in identifiers),
        "species": str(species),
        "caller_identity": caller_identity,
    }


def parse_enrichment_tsv(tsv_text):
    """
    Parse the TSV returned by the STRING ``enrichment`` endpoint.

    The expected header columns are: category, term, number_of_genes,
    number_of_genes_in_background, ncbiTaxonId, inputGenes, preferredNames,
    p_value, fdr, description. Results are sorted ascending by FDR.

    This function performs no network access.

    Args:
        tsv_text: Raw TSV text from the STRING enrichment endpoint.

    Returns:
        A pandas.DataFrame of enrichment results sorted by FDR (empty if no
        rows were returned).
    """
    text = tsv_text.strip()
    if not text:
        return pd.DataFrame()

    df = pd.read_csv(io.StringIO(text), sep="\t")
    if "fdr" in df.columns and not df.empty:
        df = df.sort_values("fdr").reset_index(drop=True)
    return df


def post_string(endpoint, params, base=STRING_API_BASE):
    """
    Perform an HTTP POST to a STRING API endpoint and return the raw bytes.

    This is the only function that performs network access; it is called only
    from main().

    Args:
        endpoint: Endpoint path, e.g. "tsv/enrichment" or "image/network".
        params: Dict of request parameters.
        base: API base URL.

    Returns:
        The response body as bytes.
    """
    url = f"{base}/{endpoint}"
    data = urlencode(params).encode("utf-8")
    req = Request(url, data=data)
    req.add_header("User-Agent", "msflow-skills/1.0 (proteomics workflow tool)")
    with urlopen(req, timeout=120) as response:
        return response.read()


def get_enrichment(identifiers, species, caller_identity, base=STRING_API_BASE):
    """
    Call the STRING functional enrichment endpoint and parse the result.

    Args:
        identifiers: List of gene/protein identifiers.
        species: NCBI taxonomy id.
        caller_identity: Identifier for your application/script.
        base: API base URL.

    Returns:
        A pandas.DataFrame of enrichment results sorted by FDR.
    """
    params = build_api_params(identifiers, species, caller_identity)
    raw = post_string("tsv/enrichment", params, base=base)
    return parse_enrichment_tsv(raw.decode("utf-8"))


def get_network_image(
    identifiers,
    species,
    caller_identity,
    add_white_nodes=0,
    network_flavor="evidence",
    base=STRING_API_BASE,
):
    """
    Call the STRING network image endpoint and return PNG bytes.

    Args:
        identifiers: List of gene/protein identifiers.
        species: NCBI taxonomy id.
        caller_identity: Identifier for your application/script.
        add_white_nodes: Number of additional interactors to add.
        network_flavor: Edge style ("evidence", "confidence", "actions").
        base: API base URL.

    Returns:
        PNG image bytes.
    """
    params = build_api_params(identifiers, species, caller_identity)
    params["add_white_nodes"] = str(add_white_nodes)
    params["network_flavor"] = network_flavor
    return post_string("image/network", params, base=base)


def get_permalink(identifiers, species, caller_identity, base=STRING_API_BASE):
    """
    Call the STRING get_link endpoint and return a permanent shareable URL.

    Args:
        identifiers: List of gene/protein identifiers.
        species: NCBI taxonomy id.
        caller_identity: Identifier for your application/script.
        base: API base URL.

    Returns:
        A stable STRING URL string.
    """
    params = build_api_params(identifiers, species, caller_identity)
    raw = post_string("tsv-no-header/get_link", params, base=base)
    return raw.decode("utf-8").strip()


def main():
    parser = argparse.ArgumentParser(
        description="Run STRING-DB functional enrichment from DEG results"
    )
    parser.add_argument(
        "--input",
        required=True,
        help="DEG results file (CSV/TSV/Excel) with a gene column",
    )
    parser.add_argument(
        "--gene_column",
        default="Gene",
        help="Column holding gene/protein identifiers (default: Gene)",
    )
    parser.add_argument(
        "--logfc_column",
        default=None,
        help="Optional column with log2 fold-change values (used to rank top_n)",
    )
    parser.add_argument(
        "--fdr_column",
        default=None,
        help="Optional column with FDR/adjusted p-values (used for filtering)",
    )
    parser.add_argument(
        "--fdr_threshold",
        type=float,
        default=None,
        help="Optional FDR cutoff; keep rows with FDR <= threshold",
    )
    parser.add_argument(
        "--top_n",
        type=int,
        default=None,
        help="Optional cap on number of identifiers (by |log2FC|)",
    )
    parser.add_argument(
        "--species",
        default="9606",
        help="NCBI taxonomy id (default: 9606 for human)",
    )
    parser.add_argument(
        "--caller_identity",
        default="msflow-skills",
        help="Caller identity sent to the STRING API (default: msflow-skills)",
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        help="Output directory for results",
    )

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print(f"Loading DEG results from: {args.input}")
    df = load_data(args.input)
    print(f"Loaded {len(df)} rows")

    identifiers = extract_identifiers(
        df,
        gene_column=args.gene_column,
        logfc_column=args.logfc_column,
        top_n=args.top_n,
        fdr_column=args.fdr_column,
        fdr_threshold=args.fdr_threshold,
    )
    print(f"Extracted {len(identifiers)} unique identifiers")

    if not identifiers:
        print("Error: no identifiers extracted; check column names and filters")
        sys.exit(1)

    # Functional enrichment.
    results_path = os.path.join(args.output_dir, "enrichment_results.csv")
    try:
        print("Requesting functional enrichment from STRING...")
        enrichment_df = get_enrichment(identifiers, args.species, args.caller_identity)
        enrichment_df.to_csv(results_path, index=False)
        print(
            f"Enrichment results saved to: {results_path} ({len(enrichment_df)} terms)"
        )
    except (HTTPError, URLError) as e:
        print(f"Warning: could not fetch enrichment (network error): {e}")
    except Exception as e:
        print(f"Warning: enrichment request failed: {e}")

    # Network image.
    image_path = os.path.join(args.output_dir, "network.png")
    try:
        print("Requesting network image from STRING...")
        png_bytes = get_network_image(identifiers, args.species, args.caller_identity)
        with open(image_path, "wb") as f:
            f.write(png_bytes)
        print(f"Network image saved to: {image_path}")
    except (HTTPError, URLError) as e:
        print(f"Warning: could not fetch network image (network error): {e}")
    except Exception as e:
        print(f"Warning: network image request failed: {e}")

    # Permanent link.
    link_path = os.path.join(args.output_dir, "string_link.txt")
    try:
        print("Requesting permanent STRING link...")
        link = get_permalink(identifiers, args.species, args.caller_identity)
        with open(link_path, "w") as f:
            f.write(link + "\n")
        print(f"Permanent link saved to: {link_path}")
        print(f"  {link}")
    except (HTTPError, URLError) as e:
        print(f"Warning: could not fetch permanent link (network error): {e}")
    except Exception as e:
        print(f"Warning: permanent link request failed: {e}")

    print(f"\nDone. Outputs written to: {args.output_dir}")


if __name__ == "__main__":
    main()
