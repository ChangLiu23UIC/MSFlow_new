---
name: mzml-database-search
description: Search mzML files against protein databases using black box search engine. Use when the user needs to perform database searches on mzML files for peptide/protein identification. This skill handles DIA/DDA search methods, enzyme specificity, PTM modifications, and batch processing of multiple files.
inputs:
  - "*.mzML"
  - "*.fasta"
  - "*.fa"
outputs:
  - "*_search_results.tsv"
  - "search_summary.txt"
parameters:
  - name: mzml_input
    type: string
    description: Input mzML file or directory containing mzML files
  - name: fasta_db
    type: string
    description: FASTA database file (should contain decoys for FDR estimation)
  - name: output
    type: string
    description: Output file (for single file) or directory (for batch search)
  - name: search_type
    type: enum
    values: ["dda", "dia"]
    description: DDA (Data Dependent Acquisition) or DIA (Data Independent Acquisition) search
    default: "dda"
  - name: enzyme
    type: enum
    values: ["trypsin", "lysc", "glu-c", "arg-c", "asp-n", "chymotrypsin", "none"]
    description: Digestion enzyme for in silico digestion
    default: "trypsin"
  - name: missed_cleavages
    type: string
    description: Number of allowed missed cleavages
    default: "2"
  - name: fixed_mods
    type: string
    description: Fixed modifications (comma-separated, e.g., "Carbamidomethyl (C)")
    default: "Carbamidomethyl (C)"
  - name: variable_mods
    type: string
    description: Variable modifications (comma-separated, e.g., "Oxidation (M),Acetyl (Protein N-term)")
    default: "Oxidation (M),Acetyl (Protein N-term)"
  - name: precursor_tolerance
    type: string
    description: Precursor mass tolerance in ppm (DDA) or in Da (DIA)
    default: "20.0"
  - name: fragment_tolerance
    type: string
    description: Fragment mass tolerance in Da
    default: "0.5"
  - name: fdr_threshold
    type: string
    description: False discovery rate threshold for results filtering
    default: "0.01"
---

# mzML Database Search

Search mzML mass spectrometry files against protein FASTA databases for peptide and protein identification. Supports both DDA (Data Dependent Acquisition) and DIA (Data Independent Acquisition) search methods with configurable digestion parameters and PTM modifications.

## Usage

Run the search with required parameters:

```bash
python scripts/search_engine.py --mzml_input sample.mzML --fasta_db database.fasta --output results.tsv
```

For batch processing:

```bash
python scripts/search_engine.py --mzml_input /data/mzml_files --fasta_db /data/database.fasta --output /data/search_results
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| mzml_input | string | yes | - | mzML file or directory |
| fasta_db | string | yes | - | FASTA database with decoys |
| output | string | yes | - | Output file or directory |
| search_type | enum | no | dda | DDA or DIA search |
| enzyme | enum | no | trypsin | Digestion enzyme |
| missed_cleavages | string | no | 2 | Allowed missed cleavages |
| fixed_mods | string | no | Carbamidomethyl (C) | Fixed modifications |
| variable_mods | string | no | Oxidation (M),Acetyl (Protein N-term) | Variable modifications |
| precursor_tolerance | string | no | 20.0 | Precursor tolerance (ppm/Da) |
| fragment_tolerance | string | no | 0.5 | Fragment tolerance (Da) |
| fdr_threshold | string | no | 0.01 | FDR threshold |

## Search Methods

### DDA (Data Dependent Acquisition)
- **Purpose**: Identify peptides from MS/MS spectra
- **Typical Engines**: Comet, MS-GF+, X!Tandem
- **Parameters**: Precursor tolerance in ppm, MS/MS matching

### DIA (Data Independent Acquisition)
- **Purpose**: Quantify peptides from multiplexed spectra
- **Typical Engines**: DIA-NN, Spectronaut, Skyline
- **Parameters**: Library generation, chromatogram extraction

## Enzyme Specificity

### Common Enzymes
- **Trypsin**: Cuts after K or R (except before P)
- **Lys-C**: Cuts after K
- **Glu-C**: Cuts after E or D (pH dependent)
- **Arg-C**: Cuts after R
- **Chymotrypsin**: Cuts after F, Y, W, L

### Special Cases
- **Semi-tryptic**: Allow non-enzymatic cleavage at one end
- **Non-specific**: No enzyme specificity
- **Custom**: User-defined cleavage rules

## PTM Modifications

### Common Fixed Modifications
- `Carbamidomethyl (C)`: Cysteine alkylation (iodoacetamide)
- `TMT (K)`: TMT labeling on lysine
- `iTRAQ (K)`: iTRAQ labeling on lysine

### Common Variable Modifications
- `Oxidation (M)`: Methionine oxidation
- `Acetyl (Protein N-term)`: N-terminal acetylation
- `Phospho (STY)`: Phosphorylation on S, T, Y
- `Deamidation (NQ)`: Asparagine/glutamine deamidation

## Output Format

### Single File Search
- **Output**: `<output>.tsv` file with search results
- **Columns**: Peptide sequence, protein accession, score, q-value, modifications, etc.

### Batch Search
- **Output Directory**: Contains individual result files for each mzML
- **File naming**: `<mzml_basename>_search_results.tsv`
- **Summary file**: `search_summary.txt` with processing statistics

## Examples

### Example 1: Basic DDA Search
```bash
python scripts/search_engine.py \
  --mzml_input experiment.mzML \
  --fasta_db human_with_decoys.fasta \
  --output dda_results.tsv \
  --search_type dda \
  --enzyme trypsin \
  --missed_cleavages 2 \
  --fixed_mods "Carbamidomethyl (C)" \
  --variable_mods "Oxidation (M),Acetyl (Protein N-term)"
```

### Example 2: DIA Search with Custom Parameters
```bash
python scripts/search_engine.py \
  --mzml_input /data/dia_files \
  --fasta_db yeast_decoy.fasta \
  --output /results/dia_search \
  --search_type dia \
  --enzyme lysc \
  --missed_cleavages 1 \
  --precursor_tolerance 25.0 \
  --fdr_threshold 0.05
```

### Example 3: Batch DDA Search
```bash
python scripts/search_engine.py \
  --mzml_input /data/mzml_batch \
  --fasta_db /databases/human_rev_decoys.fasta \
  --output /results/batch_output \
  --search_type dda \
  --fixed_mods "Carbamidomethyl (C),TMT (K)" \
  --variable_mods "Oxidation (M),Phospho (STY)"
```

## Database Requirements

### Decoy Strategy
- FASTA database must contain decoy sequences for FDR estimation
- Common prefixes: `DECOY_`, `REV_`, `rev_`
- Target:Decoy ratio should be 1:1

### Database Content
- Standard protein sequences (UniProt, RefSeq, etc.)
- Contaminants and common proteins if desired
- Reverse decoys appended to target sequences

## Performance Considerations

### Memory Usage
- DIA searches typically require more memory than DDA
- Large databases increase memory requirements
- Batch processing may benefit from parallelization

### Processing Time
- DIA searches are generally slower than DDA
- Number of modifications affects search space
- Precursor/fragment tolerance settings impact speed

### Disk Space
- Output files can be large for DIA with many precursors
- Intermediate files may be generated during processing
- Consider compression for long-term storage

## Error Handling

### Common Issues
1. **Missing Decoys**: Warn if FASTA doesn't contain decoy sequences
2. **Invalid mzML**: Validate mzML file format before processing
3. **Parameter Conflicts**: Check for incompatible parameter combinations
4. **Memory Errors**: Suggest reducing search space or using smaller batches

### Validation Steps
1. Verify mzML files are valid and readable
2. Check FASTA format and decoy presence
3. Validate modification syntax
4. Ensure output directory is writable

## Integration with Workflow

### Upstream Steps
1. **RAW to mzML conversion** (using `raw-to-mzml` skill)
2. **Database preparation** (using `add-reverse-decoys` skill)
3. **Parameter optimization** (test with small dataset)

### Downstream Analysis
1. **FDR filtering**: Apply threshold to results
2. **Protein inference**: Group peptides to proteins
3. **Quantification**: Extract intensities for quantitative analysis
4. **Statistical analysis**: Differential expression, etc.

## Notes

- This skill uses a black box search engine placeholder
- Actual implementation requires specific search engine software
- Parameters may need adjustment for different search engines
- Always validate results with decoy-based FDR estimation