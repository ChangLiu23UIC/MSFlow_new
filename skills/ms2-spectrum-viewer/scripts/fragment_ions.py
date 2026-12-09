#!/usr/bin/env python3
"""
Compute theoretical b/y fragment ions for a peptide and annotate an MS2 spectrum.

Calculates monoisotopic b- and y-ion m/z values (singly charged) for a peptide
sequence and, optionally, matches them against an observed peak list (mz,
intensity) within a mass tolerance to verify identification by fragmentation.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

# Monoisotopic residue masses (Da) for the 20 standard amino acids.
RESIDUE_MASSES = {
    "G": 57.02146,
    "A": 71.03711,
    "S": 87.03203,
    "P": 97.05276,
    "V": 99.06841,
    "T": 101.04768,
    "C": 103.00919,
    "L": 113.08406,
    "I": 113.08406,
    "N": 114.04293,
    "D": 115.02694,
    "Q": 128.05858,
    "K": 128.09496,
    "E": 129.04259,
    "M": 131.04049,
    "H": 137.05891,
    "F": 147.06841,
    "R": 156.10111,
    "Y": 163.06333,
    "W": 186.07931,
}

WATER = 18.010565
PROTON = 1.007276


def peptide_mass(seq):
    """
    Compute the neutral monoisotopic mass of a peptide.

    Parameters:
    seq (str): Peptide sequence (one-letter codes).

    Returns:
    float: Neutral monoisotopic mass (sum of residues + one water).
    """
    seq = seq.upper()
    return sum(RESIDUE_MASSES[a] for a in seq) + WATER


def compute_by_ions(seq):
    """
    Compute singly-charged b- and y-ion m/z values for a peptide.

    For a peptide of length n there are n-1 b-ions and n-1 y-ions.

    Parameters:
    seq (str): Peptide sequence (one-letter codes).

    Returns:
    dict: {"b": [b1, b2, ...], "y": [y1, y2, ...]} of m/z values.
    """
    seq = seq.upper()
    n = len(seq)
    masses = [RESIDUE_MASSES[a] for a in seq]

    b_ions = []
    cumulative = 0.0
    for i in range(n - 1):
        cumulative += masses[i]
        b_ions.append(cumulative + PROTON)

    y_ions = []
    cumulative = 0.0
    for i in range(n - 1):
        cumulative += masses[n - 1 - i]
        y_ions.append(cumulative + WATER + PROTON)

    return {"b": b_ions, "y": y_ions}


def annotate_spectrum(by_ions, peaks, tolerance_da=0.5):
    """
    Match theoretical b/y ions to observed peaks within a tolerance.

    Parameters:
    by_ions (dict): {"b": [...], "y": [...]} from ``compute_by_ions``.
    peaks (list): Iterable of (mz, intensity) pairs.
    tolerance_da (float): Match tolerance in Da.

    Returns:
    list[dict]: One entry per matched ion with ion label, theoretical and
        observed m/z, intensity, and mass error.
    """
    peak_list = [(float(mz), float(inten)) for mz, inten in peaks]
    annotations = []
    for ion_type, mzs in by_ions.items():
        for idx, theo in enumerate(mzs, start=1):
            best = None
            for mz, inten in peak_list:
                err = abs(mz - theo)
                if err <= tolerance_da and (best is None or err < best[2]):
                    best = (mz, inten, err)
            if best is not None:
                annotations.append(
                    {
                        "ion": f"{ion_type}{idx}",
                        "theoretical_mz": theo,
                        "observed_mz": best[0],
                        "intensity": best[1],
                        "error_da": best[0] - theo,
                    }
                )
    return annotations


def plot_annotated_spectrum(peaks, annotations, output_file, title="MS2 spectrum"):
    """
    Draw an MS2 stem plot with matched b/y ions labeled.

    Parameters:
    peaks (list): Iterable of (mz, intensity) pairs.
    annotations (list[dict]): Output of ``annotate_spectrum``.
    output_file (str): Output image path.
    title (str): Plot title.

    Returns:
    str: The output file path.
    """
    mzs = [float(mz) for mz, _ in peaks]
    intensities = [float(inten) for _, inten in peaks]

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.vlines(mzs, 0, intensities, color="#999999", linewidth=0.8)
    for ann in annotations:
        color = "#d7191c" if ann["ion"].startswith("b") else "#2c7fb8"
        ax.vlines(ann["observed_mz"], 0, ann["intensity"], color=color, linewidth=1.4)
        ax.text(
            ann["observed_mz"],
            ann["intensity"],
            ann["ion"],
            color=color,
            fontsize=8,
            ha="center",
            va="bottom",
        )
    ax.set_xlabel("m/z", fontweight="bold")
    ax.set_ylabel("Intensity", fontweight="bold")
    ax.set_title(title, fontweight="bold")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    return output_file


def _load_peaks(path):
    """Load an MS2 peak list (CSV/TSV with mz and intensity columns)."""
    ext = os.path.splitext(path)[1].lower()
    sep = "\t" if ext in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    cols = {c.lower(): c for c in df.columns}
    mz_col = cols.get("mz") or cols.get("m/z") or df.columns[0]
    int_col = cols.get("intensity") or cols.get("int") or df.columns[1]
    return list(zip(df[mz_col].astype(float), df[int_col].astype(float)))


def main():
    parser = argparse.ArgumentParser(
        description="Compute b/y fragment ions and optionally annotate a spectrum."
    )
    parser.add_argument("--peptide", required=True, help="Peptide sequence")
    parser.add_argument("--spectrum", help="MS2 peak list CSV/TSV (mz, intensity)")
    parser.add_argument(
        "--tolerance", type=float, default=0.5, help="Match tolerance in Da"
    )
    parser.add_argument("--output_table", help="Output CSV of ions / matches")
    parser.add_argument("--output_plot", help="Output annotated spectrum PNG")

    args = parser.parse_args()

    try:
        by_ions = compute_by_ions(args.peptide)
        print(f"Peptide: {args.peptide}  (mass {peptide_mass(args.peptide):.4f} Da)")

        rows = []
        for ion_type, mzs in by_ions.items():
            for idx, mz in enumerate(mzs, start=1):
                rows.append({"ion": f"{ion_type}{idx}", "theoretical_mz": mz})
        table = pd.DataFrame(rows)

        if args.spectrum:
            peaks = _load_peaks(args.spectrum)
            annotations = annotate_spectrum(by_ions, peaks, args.tolerance)
            print(f"Matched {len(annotations)} of {len(table)} theoretical ions.")
            if annotations:
                ann_df = pd.DataFrame(annotations)
                table = table.merge(ann_df, on=["ion", "theoretical_mz"], how="left")
            if args.output_plot:
                plot_annotated_spectrum(peaks, annotations, args.output_plot)
                print(f"Annotated spectrum saved to {args.output_plot}")

        if args.output_table:
            table.to_csv(args.output_table, index=False)
            print(f"Ion table saved to {args.output_table}")
        else:
            print(table.to_string(index=False))

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
