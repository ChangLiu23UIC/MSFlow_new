---
name: download-pride-files
description: Download a dataset's files from the PRIDE / ProteomeXchange archive by its accession (PXD followed by six digits). Use as the first step whenever the paper deposited its mass spectrometry data in PRIDE or ProteomeXchange and the raw files are needed for conversion and database search. Downloads the instrument raw files by default; can also fetch peak lists, search results or the authors' result tables.
inputs: []
outputs:
  - "*.raw"
  - "*.d.zip"
  - "*.wiff"
  - "*.mzML"
  - "pride_files.tsv"
  - "download_log.txt"
parameters:
  - name: accession
    type: string
    description: ProteomeXchange / PRIDE dataset accession, e.g. "PXD012345"
    required: true
  - name: output_dir
    type: string
    description: Folder the files are downloaded into
    required: true
  - name: file_type
    type: enum
    values: ["raw", "peak", "search", "result", "fasta", "other", "all"]
    description: Which kind of file to download. raw = instrument files, peak = peak lists (mzML, mgf), search = search engine output, result = processed result tables
    default: "raw"
  - name: file_pattern
    type: string
    description: Only download files whose name fits this pattern, e.g. "*_F1_*" or "*.raw". Leave out to take every file of the chosen type
  - name: max_files
    type: number
    description: Download at most this many files (0 = no limit). Useful for a trial run on a large dataset
    default: "0"
  - name: max_total_gb
    type: number
    description: Stop before downloading if the chosen files add up to more than this many gigabytes
    default: "50"
---

# Download PRIDE files

Fetch the files of a public PRIDE dataset over HTTPS.

## Usage

```bash
python scripts/download_pride.py --accession PXD012345 --output_dir raw_files
python scripts/download_pride.py --accession PXD012345 --output_dir raw_files --file_pattern "*_F1_*" --max_files 2
```

## What it does

1. Asks PRIDE for the dataset's file list and writes it to `pride_files.tsv` (name, type, size, whether it was downloaded).
2. Keeps the files of the chosen type whose name fits the pattern.
3. Refuses to start if they add up to more than `max_total_gb`, and says how big the set is.
4. Downloads each file from `ftp.pride.ebi.ac.uk` over HTTPS. A file already there with the right size is skipped, so a stopped download can be run again.

## Notes

- Only public datasets can be downloaded. A dataset still under embargo has no file list.
- Raw sets are often tens of gigabytes. Use `file_pattern` or `max_files` for a trial.
- Next step is usually `raw-to-mzml`, or `mzml-database-search` directly (it reads Thermo raw files too).
