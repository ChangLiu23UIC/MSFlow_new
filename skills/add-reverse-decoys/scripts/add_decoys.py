#!/usr/bin/env python3
"""
Add reverse decoys to FASTA file for false discovery rate (FDR) estimation.

This script checks if a FASTA file already contains decoy sequences
(prefixed with "DECOY_" or "REV_").
If not, it adds reverse decoys for each protein sequence.
"""

import argparse
import shutil
import sys
from pathlib import Path


def has_decoys(fasta_file):
    """
    Check if FASTA file already contains decoy sequences.

    Args:
        fasta_file (str): Path to FASTA file

    Returns:
        bool: True if file contains decoys, False otherwise
    """
    decoy_prefixes = ["DECOY_", "REV_", "decoy_", "rev_", "REVERSE_", "reverse_"]

    try:
        with open(fasta_file) as f:
            for line in f:
                if line.startswith(">"):
                    # Check if header contains decoy prefix
                    header = line.strip()
                    if any(prefix in header for prefix in decoy_prefixes):
                        return True
    except Exception as e:
        print(f"Error reading FASTA file: {e}")
        return False

    return False


def add_reverse_decoys(input_fasta, output_fasta, decoy_prefix="rev_"):
    """
    Add reverse decoys to FASTA file.

    Args:
        input_fasta (str): Input FASTA file path
        output_fasta (str): Output FASTA file path
        decoy_prefix (str): Prefix for decoy protein headers

    Returns:
        bool: True if successful, False otherwise
    """
    try:
        with open(input_fasta) as infile, open(output_fasta, "w") as outfile:
            current_header = None
            current_sequence = []

            for line in infile:
                line = line.rstrip("\n")

                if line.startswith(">"):
                    # Process previous sequence if exists
                    if current_header and current_sequence:
                        # Write original protein
                        outfile.write(f"{current_header}\n")
                        outfile.write("".join(current_sequence) + "\n")

                        # Write reverse decoy
                        decoy_header = f">{decoy_prefix}{current_header[1:]}"
                        reverse_sequence = "".join(current_sequence)[::-1]

                        outfile.write(f"{decoy_header}\n")
                        outfile.write(f"{reverse_sequence}\n")

                    # Start new protein
                    current_header = line
                    current_sequence = []
                else:
                    # Accumulate sequence
                    current_sequence.append(line)

            # Process last protein
            if current_header and current_sequence:
                # Write original protein
                outfile.write(f"{current_header}\n")
                outfile.write("".join(current_sequence) + "\n")

                # Write reverse decoy
                decoy_header = f">{decoy_prefix}{current_header[1:]}"
                reverse_sequence = "".join(current_sequence)[::-1]

                outfile.write(f"{decoy_header}\n")
                outfile.write(f"{reverse_sequence}\n")

        print(f"Successfully added reverse decoys to {output_fasta}")
        return True

    except Exception as e:
        print(f"Error adding decoys: {e}")
        return False


def main():
    parser = argparse.ArgumentParser(
        description="Add reverse decoys to FASTA file for FDR estimation"
    )
    parser.add_argument("--input", required=True, help="Input FASTA file")
    parser.add_argument("--output", required=True, help="Output FASTA file with decoys")
    parser.add_argument(
        "--prefix", default="DECOY_", help="Prefix for decoy protein headers"
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Force regeneration even if input already has decoys",
    )

    args = parser.parse_args()

    # Check if input file exists
    if not Path(args.input).exists():
        print(f"Error: Input file '{args.input}' not found")
        sys.exit(1)

    # Check if file already has decoys
    if has_decoys(args.input) and not args.force:
        print(f"Input FASTA file '{args.input}' already contains decoys.")
        print("Use --force flag to regenerate decoys anyway.")

        # Copy file to output if user wants to keep existing decoys
        shutil.copy2(args.input, args.output)
        print(f"Copied original file to '{args.output}'")
        sys.exit(0)

    # Add reverse decoys
    success = add_reverse_decoys(args.input, args.output, args.prefix)

    if success:
        print(f"\nDecoy FASTA file created: {args.output}")
        print(f"Decoy prefix used: {args.prefix}")

        # Count proteins
        with open(args.output) as f:
            decoy_count = sum(
                1 for line in f if line.startswith(">") and args.prefix in line
            )
            f.seek(0)
            total_count = sum(1 for line in f if line.startswith(">"))

        print(f"Total proteins: {total_count}")
        print(f"Decoy proteins: {decoy_count}")
        print(f"Target proteins: {total_count - decoy_count}")
        print(f"Target:Decoy ratio: {(total_count - decoy_count)}:{decoy_count}")

        sys.exit(0)
    else:
        print("Failed to add decoys")
        sys.exit(1)


if __name__ == "__main__":
    main()
