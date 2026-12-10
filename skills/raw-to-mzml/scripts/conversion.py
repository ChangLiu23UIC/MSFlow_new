#!/usr/bin/env python3
"""Convert vendor raw files to mzML with ProteoWizard's msconvert.

msconvert is found from MSFLOW_TOOL_MSCONVERT (MSFlow sets it from tools.yaml), or from
PATH. One mzML is written per raw file, into --output_dir.

    python conversion.py --input_path run1.raw --output_dir mzml/
    python conversion.py --input_path raw_folder/ --output_dir mzml/ --file_pattern "*.raw"
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

VENDOR_ENDINGS = (".raw", ".d", ".wiff", ".yep", ".baf")


def yes(value: str) -> bool:
    return str(value).strip().lower() in ("true", "yes", "1", "on")


def find_inputs(source: Path, pattern: str, recursive: bool) -> list[Path]:
    if source.is_file() or source.suffix.lower() == ".d":
        return [source]
    if "/" in pattern or "\\" in pattern or ".." in pattern:      # a file name pattern, never a path
        print(f"Ignoring the file pattern {pattern!r}: it may not contain a folder. Using *.raw.", file=sys.stderr)
        pattern = "*.raw"
    root = source.resolve()
    found = source.rglob(pattern) if recursive else source.glob(pattern)
    return sorted(p for p in found if p.suffix.lower() in VENDOR_ENDINGS and root in p.resolve().parents)


def main() -> int:
    parser = argparse.ArgumentParser(description="Convert raw files to mzML with msconvert")
    parser.add_argument("--input_path", required=True, help="A raw file, or a folder of them")
    parser.add_argument("--output_dir", required=True, help="Folder for the mzML files")
    parser.add_argument("--vendor", default="auto", help="Not needed: msconvert detects the vendor")
    parser.add_argument("--peak_picking", default="true", help="Centroid with the vendor's own peak picking")
    parser.add_argument("--centroiding", default="true", help="Same as --peak_picking; either one turns it on")
    parser.add_argument("--compression", default="true", help="zlib-compress the peak lists")
    parser.add_argument("--recursive", default="true", help="Look in sub-folders too")
    parser.add_argument("--file_pattern", default="*.raw", help="Which files in the folder to convert")
    args = parser.parse_args()

    msconvert = os.environ.get("MSFLOW_TOOL_MSCONVERT") or shutil.which("msconvert")
    if not msconvert or not Path(msconvert).exists():
        print("msconvert was not found. Set its path under programs: msconvert in tools.yaml.", file=sys.stderr)
        return 2
    source = Path(args.input_path)
    if not source.exists():
        print(f"No such file or folder: {source}", file=sys.stderr)
        return 2
    inputs = find_inputs(source, args.file_pattern, yes(args.recursive))
    if not inputs:
        print(f"No files matching {args.file_pattern} in {source}", file=sys.stderr)
        return 2
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    command = [msconvert, *map(str, inputs), "--mzML", "-o", str(out)]
    if yes(args.peak_picking) or yes(args.centroiding):
        command += ["--filter", "peakPicking vendor msLevel=1-"]
    if yes(args.compression):
        command += ["--zlib"]
    print("Running:", subprocess.list2cmdline(command), flush=True)
    code = subprocess.call(command)

    written = [out / (p.stem + ".mzML") for p in inputs if (out / (p.stem + ".mzML")).is_file()]
    with open(out / "conversion_log.txt", "w", encoding="utf-8") as log:
        log.write(f"msconvert: {msconvert}\nexit code: {code}\n")
        for p in inputs:
            log.write(f"{p.name}\t{'converted' if out / (p.stem + '.mzML') in written else 'FAILED'}\n")
    print(f"Converted {len(written)} of {len(inputs)} files")
    return 0 if code == 0 and len(written) == len(inputs) else 1


if __name__ == "__main__":
    sys.exit(main())
