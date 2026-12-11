#!/usr/bin/env python3
"""Protein-by-channel matrix from the reporter-ion intensities in a PSM table.

Reads the PSM table the database search writes for isobaric labels (FragPipe's psm.tsv,
with one "Intensity <sample>" column per channel), keeps the PSMs fit for quantification,
adds them up per protein and evens out the channels.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd

PLEX = {"tmt6": 6, "tmt10": 10, "tmt11": 11, "tmt16": 16, "tmt18": 18, "itraq4": 4, "itraq8": 8}
LABEL = re.compile(r"(1[1-3]\d[NC]?)$")


def fail(message):
    print("Error: " + message)
    sys.exit(1)


def channel_of(name):
    """'channel_127N' or 'Intensity 127N' -> '127N'; None if the name does not end in a channel label."""
    found = LABEL.search(name.strip())
    return found.group(1) if found else None


def main():
    parser = argparse.ArgumentParser(description="Reporter-ion protein quantification")
    parser.add_argument("--input", required=True, help="PSM table with reporter-ion intensities")
    parser.add_argument("--output", required=True, help="Protein matrix to write (csv)")
    parser.add_argument("--plex", required=True, choices=sorted(PLEX))
    parser.add_argument("--channel_map", default="", help='JSON, channel to sample name: {"126": "control_1"}')
    parser.add_argument("--reference_channel", default="")
    parser.add_argument("--normalization", default="median", choices=["median", "sum", "none"])
    parser.add_argument("--min_reporter_intensity", default="0")
    args = parser.parse_args()

    source = Path(args.input)
    if source.is_dir():
        found = sorted(source.glob("*search_results.tsv")) or sorted(source.glob("psm*.tsv"))
        if not found:
            fail(f"No PSM table in {source}.")
        source = found[0]
    out = Path(args.output)
    if out.suffix.lower() != ".csv":
        out = out / "protein_matrix.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    log = []

    psm = pd.read_csv(source, sep=None, engine="python")
    columns = [c for c in psm.columns if c.startswith("Intensity ") and c != "Intensity "]
    if not columns:
        fail(f"{source.name} has no reporter-ion columns ('Intensity <sample>'). Run the database search with "
             "quantification set to the label used (tmt10, tmt16, ...), and give this step its PSM table.")
    names = [c[len("Intensity "):] for c in columns]
    if len(columns) != PLEX[args.plex]:
        log.append(f"Note: {args.plex} has {PLEX[args.plex]} channels, and the table has {len(columns)}.")
    protein = next((c for c in ("Protein ID", "Protein", "protein") if c in psm.columns), None)
    if not protein:
        fail(f"{source.name} has no protein column.")
    log.append(f"PSMs read: {len(psm)} from {source.name}")

    keep = pd.Series(True, index=psm.index)
    for column, test, why in (("Is Decoy", lambda s: s.astype(str).str.lower() != "true", "decoys"),
                              ("Is Contaminant", lambda s: s.astype(str).str.lower() != "true", "contaminants"),
                              ("Is Unique", lambda s: s.astype(str).str.lower() == "true", "PSMs shared between proteins"),
                              ("Purity", lambda s: pd.to_numeric(s, errors="coerce").fillna(0) >= 0.5, "PSMs with precursor purity below 0.5")):
        if column in psm.columns:
            passed = test(psm[column])
            log.append(f"Left out {int((keep & ~passed).sum())} {why}")
            keep &= passed
    values = psm[columns].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    try:
        floor = float(args.min_reporter_intensity)
    except ValueError:
        fail("min_reporter_intensity must be a number.")
    strong = (values.sum(axis=1) > 0) & (values.max(axis=1) >= floor)
    log.append(f"Left out {int((keep & ~strong).sum())} PSMs with no reporter signal" + (f" or none reaching {floor:g}" if floor else ""))
    keep &= strong
    if not keep.any():
        fail("No PSM is left to quantify.")

    renamed = dict(zip(columns, names))
    if args.channel_map.strip():
        try:
            wanted = {str(k).strip(): str(v).strip() for k, v in json.loads(args.channel_map).items()}
        except (ValueError, AttributeError):
            fail("channel_map must be JSON such as {\"126\": \"control_1\", \"127N\": \"treated_1\"}.")
        for column, name in zip(columns, names):
            label = channel_of(name)
            new = wanted.get(name) or wanted.get(label or "") or next((v for k, v in wanted.items() if label and label.rstrip("NC") == k), None)
            if new:
                renamed[column] = new
        log.append("Channels named: " + ", ".join(f"{n} = {renamed[c]}" for c, n in zip(columns, names)))

    kept = values[keep].rename(columns=renamed)
    kept.insert(0, "Protein", psm.loc[keep, protein].values)
    psm_out = kept.copy()
    for column in ("Peptide", "Spectrum"):
        if column in psm.columns:
            psm_out.insert(1, column, psm.loc[keep, column].values)
    psm_out.to_csv(out.with_name("psm_reporter_intensities.csv"), index=False)

    matrix = kept.groupby("Protein").sum()
    counts = kept.groupby("Protein").size()
    samples = list(matrix.columns)
    empty = [s for s in samples if (matrix[s] > 0).mean() < 0.05]
    if empty:
        log.append(f"Note: almost no signal in {', '.join(empty)}. Those channels were probably not used; they are left out of the normalization.")
    used = [s for s in samples if s not in empty]
    if args.normalization != "none" and used:
        level = matrix[used].where(matrix[used] > 0)
        centre = level.median() if args.normalization == "median" else level.sum()
        factors = centre.mean() / centre
        matrix[used] = matrix[used] * factors
        log.append(f"Normalization ({args.normalization}): each channel multiplied by " + ", ".join(f"{s} {factors[s]:.3f}" for s in used))
    if args.reference_channel.strip():
        ref = args.reference_channel.strip()
        column = next((s for s in samples if s == ref or channel_of(s) == ref or s == renamed.get("Intensity " + ref)), None)
        if not column:
            fail(f"reference_channel '{ref}' is not one of the channels: {', '.join(samples)}.")
        matrix = matrix.div(matrix[column].where(matrix[column] > 0), axis=0).drop(columns=[column])
        log.append(f"Values are ratios to {column} (not log-transformed). Proteins with no signal in {column} are empty.")
    else:
        log.append("Values are summed reporter intensities (not log-transformed); empty means no signal.")
    matrix = matrix.where(matrix > 0)          # no signal is missing, not a measured zero
    if "Gene" in psm.columns:
        genes = psm.loc[keep].groupby(protein)["Gene"].first()
        matrix.insert(0, "Gene", genes)
    matrix.to_csv(out)
    counts.rename("PSMs").to_csv(out.with_name("psm_counts.csv"))
    log.append(f"Proteins quantified: {len(matrix)} from {int(keep.sum())} PSMs")
    out.with_name("tmt_quant_log.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()
