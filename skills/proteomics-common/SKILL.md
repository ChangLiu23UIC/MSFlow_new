---
name: proteomics-common
description: >
  Internal shared utility library for the proteomics analysis skills. Provides
  column detection (identifier vs. sample columns) and output file-naming
  helpers that are imported by zero-filling, log2-transform, correlation-analysis,
  deg-analysis, statistical-testing, and pathway-enrichment. This is not a
  user-facing skill and is not invoked directly; it ships so those skills can
  import `column_detection` and `file_utils` from the shared namespace.
inputs: []
outputs: []
parameters: []
---

# Proteomics Common Utilities

Shared helper modules used across the split proteomics skills. These are
implementation details, not standalone tools — the agent should not invoke this
skill directly. They are kept in one place so there is a single source of truth
(and to avoid duplicate module names that would break type checking).

## Modules

### `scripts/column_detection.py`
Heuristics for separating identifier columns (e.g. `Protein`, `Gene`,
`Accession`) from numeric sample/intensity columns in a proteomics table.

Public functions:
- `detect_identifier_columns(df, ...)`
- `detect_sample_columns(df, ...)`
- `detect_columns(df) -> (id_columns, sample_columns)`
- `validate_columns(...)`
- `get_column_info(df) -> dict`
- `print_column_report(df)`

### `scripts/file_utils.py`
Output path and parameter-bookkeeping helpers.

Public functions:
- `get_output_filename(...)`
- `get_analysis_filenames(...)`
- `save_parameters(...)`

## Usage from other skills

The analysis scripts import these by module name from the shared namespace:

```python
from column_detection import detect_columns, print_column_report
from file_utils import get_output_filename
```

## Notes

- These modules carry no command-line entry point.
- Reference material that previously lived alongside the analysis scripts is in
  `references/example_usage.md`.
