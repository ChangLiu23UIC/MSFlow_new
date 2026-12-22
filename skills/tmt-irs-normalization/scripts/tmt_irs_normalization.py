#!/usr/bin/env python3
"""Put several TMT plexes on one scale: sample-loading normalisation, then internal reference scaling (IRS).

Plubell et al. 2017, Mol Cell Proteomics 16:873, as in P. Wilmarth's published notebooks:
  sample loading   every channel is multiplied by target / (its column total), so that all channels
                   carry the same total signal
  IRS              per protein and plex, the reference is the mean of the pooled-reference channels of
                   that plex (or of all its channels when there is no pool). Every channel of the plex is
                   multiplied by (geometric mean of the references over the plexes) / (reference of its plex).
"""

import argparse
import json
import re
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cbook

YES = {"yes", "y", "true", "1", "ref", "reference", "pool", "pooled", "bridge"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def read_json(text, what, example):
    try:
        value = json.loads(Path(text).read_text(encoding="utf-8") if not text.lstrip().startswith("{") and Path(text).is_file() else text)
        assert isinstance(value, dict) and value
    except (ValueError, AssertionError, OSError):
        sys.exit(f"Error: {what} must be JSON like {example}; got: {text[:200]}")
    return {str(k): [v] if isinstance(v, str) else [str(x) for x in v] for k, v in value.items()}


def read_annotation(path):
    """Columns (any case): sample, plex, and if wanted group and reference."""
    notes = read_table(path)
    names = {str(c).strip().lower(): c for c in notes.columns}

    def find(*options):
        return next((names[o] for o in options if o in names), None)

    sample, plex = find("sample", "channel", "column", "sample_name"), find("plex", "batch", "set", "mixture", "experiment")
    if sample is None or plex is None:
        sys.exit(f"Error: the annotation table {Path(path).name} needs the columns 'sample' and 'plex'. Its columns: {', '.join(map(str, notes.columns))}")
    group, reference = find("group", "condition"), find("reference", "pool", "is_reference")
    notes[sample] = notes[sample].astype(str)
    plexes, groups, pooled = {}, {}, []
    for _, row in notes.iterrows():
        plexes.setdefault(str(row[plex]), []).append(row[sample])
        is_pool = reference is not None and str(row[reference]).strip().lower() in YES
        if is_pool:
            pooled.append(row[sample])
        elif group is not None and pd.notna(row[group]):
            groups.setdefault(str(row[group]), []).append(row[sample])
    return plexes, groups, pooled


def cv_percent(frame):
    """CV of each row over the columns, in per cent; rows with fewer than two values have none."""
    return (100 * frame.std(axis=1, ddof=1) / frame.mean(axis=1)).where(frame.notna().sum(axis=1) >= 2)


def main():
    parser = argparse.ArgumentParser(description="TMT sample-loading normalisation and internal reference scaling")
    parser.add_argument("--input", required=True, help="Protein matrix with the channels of every plex as columns")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--plex_dict", help='JSON: plex name -> its channel columns, e.g. {"plex1": ["p1_126","p1_127N"], "plex2": [...]}')
    parser.add_argument("--input_annotation", help="Table with columns sample, plex and optionally group, reference")
    parser.add_argument("--reference_channels", nargs="+", help="Columns that hold the pooled reference, one or more per plex")
    parser.add_argument("--group_dict", help="JSON: group name -> sample columns, for the CV before and after")
    parser.add_argument("--sample_loading", default="sum", choices=["sum", "median", "none"])
    parser.add_argument("--sl_target", default="plex", choices=["plex", "global"])
    parser.add_argument("--irs", default="auto", choices=["auto", "reference", "plex_average", "none"])
    parser.add_argument("--require_all_plexes", action="store_true")
    parser.add_argument("--ratio_to_reference", action="store_true")
    parser.add_argument("--drop_reference", action="store_true")
    parser.add_argument("--log2_input", action="store_true")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    args = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    plexes, groups, pooled = {}, {}, []
    if args.input_annotation:
        plexes, groups, pooled = read_annotation(args.input_annotation)
    if args.plex_dict:
        plexes = read_json(args.plex_dict, "--plex_dict", '{"plex1": ["p1_126", "p1_127N"], "plex2": ["p2_126", "p2_127N"]}')
    if not plexes:
        sys.exit("Error: say which channel is in which plex, with --plex_dict (JSON) or --input_annotation (a table with columns sample and plex).")
    if args.group_dict:
        groups = read_json(args.group_dict, "--group_dict", '{"control": ["p1_126", "p2_126"], "treated": ["p1_127N", "p2_127N"]}')
    if args.reference_channels:
        pooled = [v.strip() for item in args.reference_channels for v in item.split(",") if v.strip()]
    channels = [c for members in plexes.values() for c in members]
    named = {"plex": channels, "reference": pooled, "group": [s for members in groups.values() for s in members]}
    for what, columns in named.items():
        missing = [c for c in columns if c not in table.columns]
        if missing:
            sys.exit(f"Error: {what} column(s) not in the table: {', '.join(missing)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    twice = sorted({c for c in channels if channels.count(c) > 1})
    if twice:
        sys.exit(f"Error: channel(s) listed in more than one plex: {', '.join(twice)}")
    outside = [c for c in pooled if c not in channels]
    if outside:
        sys.exit(f"Error: reference channel(s) {', '.join(outside)} are not in any plex.")
    plex_of = {c: plex for plex, members in plexes.items() for c in members}
    mode = args.irs if args.irs != "auto" else ("reference" if pooled else "plex_average")
    if mode == "reference":
        without = [plex for plex, members in plexes.items() if not set(members) & set(pooled)]
        if without or not pooled:
            sys.exit(f"Error: no reference channel in plex {', '.join(without) or '(none named)'}. Name one per plex with "
                     "--reference_channels, or use --irs plex_average to scale on the average of all channels.")
    ids = [c for item in args.id_columns for c in re.split(r"[,\s]+", item) if c in table.columns and c not in channels]
    if not ids:
        ids = [c for c in table.columns if c not in channels and not pd.api.types.is_numeric_dtype(table[c])]

    values = table[channels].apply(pd.to_numeric, errors="coerce")
    raw = 2.0 ** values if args.log2_input else values.where(values > 0)        # a reporter intensity of 0 is no measurement

    # Sample loading. Totals are taken over the proteins measured in every channel of the plex, so that a
    # channel with more missing values is not scaled up for it.
    factors = pd.DataFrame({"channel": channels, "plex": [plex_of[c] for c in channels], "is_reference": [c in pooled for c in channels]}).set_index("channel")
    total = pd.Series(np.nan, index=channels)
    for plex, members in plexes.items():
        complete = raw[members].notna().all(axis=1)
        block = raw.loc[complete, members] if complete.any() else raw[members]
        total[members] = block.median() if args.sample_loading == "median" else block.sum()
    factors["column_total"] = total
    if args.sample_loading == "none":
        factors["sl_factor"] = 1.0
    elif args.sl_target == "global":
        factors["sl_factor"] = total.mean() / total
    else:
        factors["sl_factor"] = factors.groupby("plex")["column_total"].transform("mean") / total
    sl = raw * factors["sl_factor"]
    print(f"{len(plexes)} plexes ({', '.join(f'{p}: {len(m)} channels' for p, m in plexes.items())}); "
          f"sample loading: {args.sample_loading}" + (f", target per {args.sl_target}" if args.sample_loading != "none" else ""))

    # Internal reference scaling.
    reference = pd.DataFrame({plex: sl[[c for c in members if mode != "reference" or c in pooled]].mean(axis=1)
                              for plex, members in plexes.items()})
    reference = reference.where(reference > 0)
    keep = pd.Series(True, index=table.index)
    if mode == "none":
        irs_factor = pd.DataFrame(1.0, index=table.index, columns=list(plexes))
    else:
        if args.require_all_plexes:
            keep = reference.notna().all(axis=1)
            print(f"Kept {int(keep.sum())} of {len(keep)} proteins that have a reference value in every plex")
        target = 2.0 ** np.log2(reference).mean(axis=1)         # geometric mean over the plexes that have the protein
        irs_factor = reference.rdiv(target, axis=0)
        unscaled = int((reference.isna() & pd.DataFrame({p: raw[m].notna().any(axis=1) for p, m in plexes.items()})).to_numpy().sum())
        print(f"IRS on {'the pooled reference channels (' + ', '.join(pooled) + ')' if mode == 'reference' else 'the average of all channels of each plex'}"
              + (f"; {unscaled} protein-plex blocks have values but no reference and are left empty" if unscaled else ""))
    irs = pd.concat([sl[members].mul(irs_factor[plex], axis=0) for plex, members in plexes.items()], axis=1)[channels]

    if not groups:
        groups = {"all samples": [c for c in channels if c not in pooled]}
    stages = {"raw": raw, "sample_loading": sl, "irs": irs}
    rows = []
    for group, members in groups.items():
        for stage, data in stages.items():
            cv = cv_percent(data.loc[keep, members])
            rows.append({"group": group, "n_samples": len(members), "stage": stage, "n_proteins": int(cv.notna().sum()),
                         "median_cv_pct": cv.median(), "mean_cv_pct": cv.mean()})
    cv_summary = pd.DataFrame(rows)

    # Box plot of log10 intensities per channel at the three stages; the CSV holds the numbers that are drawn.
    colours = dict(zip(plexes, plt.get_cmap("tab10").colors * (len(plexes) // 10 + 1)))
    figure, axes = plt.subplots(3, 1, figsize=(max(6, 0.35 * len(channels) + 2), 9), sharex=True, sharey=True)
    drawn = []
    for axis, (stage, data) in zip(axes, stages.items()):
        logged = np.log10(data.loc[keep])
        stats = cbook.boxplot_stats([logged[c].dropna().to_numpy() for c in channels], labels=channels)
        boxes = axis.bxp(stats, showfliers=False, patch_artist=True)
        for patch, channel in zip(boxes["boxes"], channels):
            patch.set_facecolor(colours[plex_of[channel]])
        for channel, s in zip(channels, stats):
            drawn.append({"stage": stage, "channel": channel, "plex": plex_of[channel], "n": int(logged[channel].notna().sum()),
                          "whisker_low": s["whislo"], "q1": s["q1"], "median": s["med"], "q3": s["q3"], "whisker_high": s["whishi"]})
        axis.set_ylabel("log10 intensity")
        axis.set_title({"raw": "Before", "sample_loading": "After sample loading", "irs": "After internal reference scaling"}[stage], fontsize=10)
    axes[-1].set_xticks(range(1, len(channels) + 1), channels, rotation=90, fontsize=7)
    figure.tight_layout()

    def scaled(data, rows_kept=keep):
        data = np.log2(data) if args.log2_input else data
        columns = [c for c in channels if not (args.drop_reference and c in pooled)]
        return pd.concat([table.loc[rows_kept, ids], data.loc[rows_kept, columns]], axis=1)

    folder = Path(args.output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    scaled(irs).to_csv(folder / "irs_normalized.csv", index=False)
    scaled(sl).to_csv(folder / "sl_normalized.csv", index=False)
    factors.reset_index().to_csv(folder / "channel_factors.csv", index=False)
    pd.concat([table.loc[keep, ids], irs_factor[keep].add_prefix("irs_factor_")], axis=1).to_csv(folder / "irs_factors.csv", index=False)
    cv_summary.to_csv(folder / "cv_summary.csv", index=False)
    figure.savefig(folder / "intensity_boxplot.png", dpi=200)
    pd.DataFrame(drawn).to_csv(folder / "intensity_boxplot.csv", index=False)
    written = ["irs_normalized.csv", "sl_normalized.csv", "channel_factors.csv", "irs_factors.csv", "cv_summary.csv",
               "intensity_boxplot.png", "intensity_boxplot.csv"]
    if args.ratio_to_reference:
        ratio = pd.concat([np.log2(sl[members].div(reference[plex], axis=0)) for plex, members in plexes.items()], axis=1)[channels]
        pd.concat([table.loc[keep, ids], ratio[keep]], axis=1).to_csv(folder / "log2_ratio_to_reference.csv", index=False)
        written.append("log2_ratio_to_reference.csv")
    for group in groups:
        medians = cv_summary[cv_summary["group"] == group].set_index("stage")["median_cv_pct"]
        print(f"Median CV in {group}: {medians['raw']:.1f}% raw, {medians['sample_loading']:.1f}% after sample loading, {medians['irs']:.1f}% after IRS")
    print(f"Wrote {', '.join(written)} in {folder.name}")


if __name__ == "__main__":
    main()
