---
name: generate-report
description: >
  Assemble a single shareable report (HTML, Markdown, or PDF) from the tables
  and figures produced by upstream workflow steps. Use as a final sink node to
  collect plots, result tables, and run parameters into one human-readable
  document summarizing the analysis. Gathers artifacts from a directory or an
  explicit list of inputs.
inputs:
  - "*.png"
  - "*.pdf"
  - "*.svg"
  - "*.csv"
  - "*.tsv"
outputs:
  - "report.html"
  - "report.md"
  - "report.pdf"
parameters:
  - name: input_dir
    type: string
    description: Directory containing figures and tables to include
    required: true
  - name: output
    type: string
    description: Output path for the report
    required: true
  - name: title
    type: string
    description: Report title
    default: "Proteomics Analysis Report"
  - name: format
    type: enum
    values: ["html", "md", "pdf"]
    description: Output document format
    default: "html"
  - name: include
    type: string
    description: Glob or comma-separated list of artifacts to include (default all)
    default: "*"
  - name: summary
    type: string
    description: Optional free-text summary / methods paragraph to embed
---

# Generate Report

Collect workflow outputs into one document for sharing or archiving.

## Usage

```bash
python scripts/generate_report.py --input_dir results/ --output report.html \
  --title "Plasma DIA — DEP case vs control" --format html
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input_dir | string | yes | - | Directory of figures/tables |
| output | string | yes | - | Output report path |
| title | string | no | Proteomics Analysis Report | Report title |
| format | enum | no | html | html, md, pdf |
| include | string | no | * | Artifacts to include |
| summary | string | no | - | Embedded summary text |

## Process

1. Discover figures and tables under `input_dir` matching `include`.
2. Order them by workflow stage and render captions.
3. Embed an optional summary and the run parameters.
4. Write the report in the requested format.

## Output Files

- `report.html` / `report.md` / `report.pdf` — the assembled report.

## Notes

- Typically the final sink node; connect every figure/table producer to it.
