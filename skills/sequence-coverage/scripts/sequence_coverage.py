#!/usr/bin/env python3
"""
Compute and visualize protein sequence coverage from identified peptides.

Given a protein sequence (from a FASTA file or supplied directly) and a list
of identified peptides, this script maps each peptide back to the protein,
computes the percentage of residues covered, and draws a coverage track.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd


def load_data(path):
    """
    Load a tabular peptide table based on its extension.

    Parameters:
    path (str): Path to input file (.csv, .tsv, .txt, .xlsx, .xls).

    Returns:
    pd.DataFrame: Loaded dataframe.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    elif ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    raise ValueError(f"Unsupported file format: {ext}")


def parse_fasta(path):
    """
    Parse a FASTA file into a dict of header-id -> sequence.

    The header id is taken as the first whitespace-delimited token after the
    '>' character (e.g. "sp|P12345|NAME" from a UniProt header).

    Parameters:
    path (str): Path to FASTA file.

    Returns:
    dict: Mapping of header id -> uppercase sequence string.
    """
    sequences = {}
    header = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    sequences[header] = "".join(chunks).upper()
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        sequences[header] = "".join(chunks).upper()
    return sequences


def compute_coverage(protein_seq, peptides):
    """
    Compute sequence coverage for a protein given matching peptides.

    Each peptide is located in the protein sequence (all occurrences) and the
    spanned residues are marked as covered.

    Parameters:
    protein_seq (str): Full protein sequence.
    peptides (list[str]): Peptide sequences to map.

    Returns:
    tuple: (percent_covered, covered_mask) where ``percent_covered`` is a
        float 0-100 and ``covered_mask`` is a list[bool] per residue.
    """
    seq = protein_seq.upper()
    n = len(seq)
    covered = [False] * n
    for pep in peptides:
        if not pep:
            continue
        p = str(pep).upper()
        start = seq.find(p)
        while start != -1:
            for i in range(start, start + len(p)):
                covered[i] = True
            start = seq.find(p, start + 1)
    percent = (sum(covered) / n * 100.0) if n else 0.0
    return percent, covered


def plot_coverage_map(
    protein_seq, covered_mask, output_file, title="Sequence coverage"
):
    """
    Draw a coverage track highlighting covered residues.

    Parameters:
    protein_seq (str): Protein sequence (defines length).
    covered_mask (list[bool]): Per-residue coverage.
    output_file (str): Output image path.
    title (str): Plot title.

    Returns:
    str: The output file path.
    """
    n = len(protein_seq)
    fig, ax = plt.subplots(figsize=(10, 1.6))
    for i, cov in enumerate(covered_mask):
        if cov:
            ax.axvspan(i, i + 1, color="#2c7fb8")
    ax.set_xlim(0, max(n, 1))
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlabel("Residue position", fontweight="bold")
    pct = (sum(covered_mask) / n * 100.0) if n else 0.0
    ax.set_title(f"{title} ({pct:.1f}% covered)", fontweight="bold")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description="Compute protein sequence coverage from peptides."
    )
    parser.add_argument("--fasta", help="FASTA file containing the protein")
    parser.add_argument("--sequence", help="Protein sequence given directly")
    parser.add_argument("--protein_id", help="Header id to select from the FASTA file")
    parser.add_argument("--peptides_file", help="Peptide table file")
    parser.add_argument("--peptides", help="Comma-separated list of peptide sequences")
    parser.add_argument(
        "--peptide_column", default="Peptide", help="Peptide column (default: Peptide)"
    )
    parser.add_argument(
        "--protein_column",
        default="Protein",
        help="Protein column to filter peptides_file (default: Protein)",
    )
    parser.add_argument("--output", help="Output coverage map PNG")
    parser.add_argument(
        "--coverage_output", help="Output CSV with overall coverage summary"
    )

    args = parser.parse_args()

    try:
        # Resolve the protein sequence.
        if args.sequence:
            protein_seq = args.sequence.strip().upper()
        elif args.fasta:
            seqs = parse_fasta(args.fasta)
            if args.protein_id:
                if args.protein_id not in seqs:
                    matches = [k for k in seqs if args.protein_id in k]
                    if not matches:
                        raise ValueError(
                            f"protein_id '{args.protein_id}' not found in FASTA"
                        )
                    protein_seq = seqs[matches[0]]
                else:
                    protein_seq = seqs[args.protein_id]
            else:
                protein_seq = next(iter(seqs.values()))
        else:
            raise ValueError("Provide --sequence or --fasta")

        # Resolve peptides.
        if args.peptides:
            peptides = [p.strip() for p in args.peptides.split(",") if p.strip()]
        elif args.peptides_file:
            pdf = load_data(args.peptides_file)
            if args.protein_id and args.protein_column in pdf.columns:
                pdf = pdf.loc[
                    pdf[args.protein_column]
                    .astype(str)
                    .str.contains(args.protein_id, na=False)
                ]
            peptides = pdf[args.peptide_column].dropna().astype(str).tolist()
        else:
            raise ValueError("Provide --peptides or --peptides_file")

        percent, covered = compute_coverage(protein_seq, peptides)
        print(f"Protein length: {len(protein_seq)} residues")
        print(f"Peptides mapped: {len(peptides)}")
        print(f"Sequence coverage: {percent:.2f}%")

        if args.output:
            plot_coverage_map(protein_seq, covered, args.output)
            print(f"Coverage map saved to {args.output}")

        if args.coverage_output:
            summary = pd.DataFrame(
                [
                    {
                        "protein_id": args.protein_id or "sequence",
                        "length": len(protein_seq),
                        "n_peptides": len(peptides),
                        "percent_coverage": percent,
                    }
                ]
            )
            summary.to_csv(args.coverage_output, index=False)
            print(f"Coverage summary saved to {args.coverage_output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
