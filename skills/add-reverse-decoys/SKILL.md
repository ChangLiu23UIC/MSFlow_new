---
name: add-reverse-decoys
description: Add reverse decoys to FASTA files for false discovery rate (FDR) estimation in proteomics searches. Use when the user needs to prepare a protein database for database search engines that require decoy sequences for FDR calculation. This skill checks if decoys already exist and only adds them if needed.
inputs:
  - "*.fasta"
  - "*.fa"
  - "*.faa"
outputs:
  - "*_with_decoys.fasta"
  - "decoy_stats.txt"
parameters:
  - name: input_fasta
    type: string
    description: Path to input FASTA file
  - name: output_fasta
    type: string
    description: Path for output FASTA file with decoys
  - name: decoy_prefix
    type: string
    description: Prefix for decoy protein headers (e.g., "DECOY_", "REV_")
    default: "DECOY_"
  - name: force_regenerate
    type: boolean
    description: Force regeneration even if input already has decoys
    default: "false"
run:
  script: add_decoys.py
  flags: {input_fasta: input, output_fasta: output, decoy_prefix: prefix, force_regenerate: force}
---

# Add Reverse Decoys to FASTA

Add reverse decoy sequences to FASTA files for false discovery rate (FDR) estimation in proteomics database searches. Reverse decoys are created by reversing the amino acid sequence of each target protein.

## Usage

Run the script with required parameters:

```bash
python scripts/add_decoys.py --input proteins.fasta --output proteins_with_decoys.fasta
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input_fasta | string | yes | - | Path to input FASTA file |
| output_fasta | string | yes | - | Path for output FASTA file with decoys |
| decoy_prefix | string | no | DECOY_ | Prefix for decoy protein headers |
| force_regenerate | boolean | no | false | Force regeneration even if input has decoys |

## Process

1. **Check for Existing Decoys**: Scan input FASTA for decoy prefixes (DECOY_, REV_, decoy_, rev_)
2. **Skip if Decoys Exist**: If decoys found and force_regenerate=false, copy file to output
3. **Add Reverse Decoys**: For each target protein:
   - Keep original protein sequence
   - Create decoy by reversing amino acid sequence
   - Add decoy with prefix (e.g., ">DECOY_original_header")
4. **Generate Statistics**: Calculate target:decoy ratio and write to stats file

## Examples

### Example 1: Basic Decoy Addition
```bash
python scripts/add_decoys.py \
  --input human_proteome.fasta \
  --output human_proteome_with_decoys.fasta
```

### Example 2: Custom Decoy Prefix
```bash
python scripts/add_decoys.py \
  --input yeast.fasta \
  --output yeast_decoy.fasta \
  --prefix REV_
```

### Example 3: Force Regeneration
```bash
python scripts/add_decoys.py \
  --input database.fasta \
  --output database_new_decoys.fasta \
  --force
```

## Output Files

1. **`<output_fasta>`**: FASTA file with target and decoy sequences
   - Original proteins keep their headers
   - Decoy proteins have prefix added (e.g., ">DECOY_sp|P12345|...")
   - Reverse sequences for decoys

2. **`decoy_stats.txt`**: Statistics file containing:
   - Total number of proteins
   - Number of target proteins
   - Number of decoy proteins
   - Target:Decoy ratio
   - Decoy prefix used

## Decoy Strategy

### Reverse Decoys
- **Method**: Reverse the amino acid sequence
- **Example**: "MSEVTR" → "RTVESM"
- **Advantages**: Simple, maintains amino acid composition
- **Limitations**: May create biologically plausible sequences

### Common Decoy Prefixes
- `DECOY_` (default)
- `REV_`
- `REVERSE_`
- `decoy_`
- Custom prefixes supported

## Integration with Search Engines

This skill prepares FASTA files for:
- **MS-GF+**: Requires decoys for FDR calculation
- **Comet**: Supports decoy databases
- **X!Tandem**: Can use decoy databases
- **MaxQuant**: Uses decoy sequences for FDR

## Best Practices

1. **Check Existing Decoys**: Always check if decoys already exist to avoid duplicates
2. **Consistent Prefix**: Use the same prefix across all analyses for consistency
3. **Target:Decoy Ratio**: Aim for 1:1 ratio (equal number of targets and decoys)
4. **Validation**: Verify decoy sequences are properly reversed

## Error Handling

### Common Issues

1. **File Not Found**
   - Check file path and extension
   - Verify file permissions

2. **Invalid FASTA Format**
   - Ensure file follows FASTA format (headers start with ">")
   - Check for empty lines in sequences

3. **Memory Issues with Large Files**
   - Process large files in chunks if needed
   - Ensure sufficient disk space for output

4. **Duplicate Decoys**
   - Use `--force` flag to regenerate if unsure
   - Check output for correct target:decoy ratio

## Performance Notes

- Processing time scales with file size
- Memory usage depends on largest protein sequence
- Output file is approximately 2× input file size
- Statistics generation adds minimal overhead

## Validation

After generating decoys, verify:
1. Total protein count = 2 × original protein count
2. All decoy headers contain the specified prefix
3. Decoy sequences are exact reverses of target sequences
4. No duplicate protein IDs