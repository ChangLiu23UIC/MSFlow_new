---
name: raw-to-mzml
description: Convert mass spectrometry RAW files to mzML format using black box conversion tool. Use when the user needs to convert Thermo, Bruker, Sciex, Agilent, or Waters RAW files to mzML format for downstream analysis. This skill handles vendor-specific conversion parameters, peak picking, centroiding, and compression options.
inputs:
  - "*.raw"
  - "*.d"
  - "*.wiff"
  - "*.yep"
  - "*.baf"
outputs:
  - "*.mzML"
  - "conversion_log.txt"
parameters:
  - name: input_path
    type: string
    description: Path to input RAW file or directory containing RAW files
  - name: output_dir
    type: string
    description: Directory for output mzML files
  - name: vendor
    type: enum
    values: ["thermo", "bruker", "sciex", "agilent", "waters", "auto"]
    description: Vendor name for RAW files (auto for automatic detection)
    default: "auto"
  - name: peak_picking
    type: boolean
    description: Enable peak picking during conversion
    default: "true"
  - name: centroiding
    type: boolean
    description: Enable centroiding (convert profile to centroid data)
    default: "true"
  - name: compression
    type: boolean
    description: Enable compression to reduce file size
    default: "true"
  - name: recursive
    type: boolean
    description: Search recursively in subdirectories for RAW files
    default: "true"
  - name: file_pattern
    type: string
    description: File pattern to match (e.g., "*.raw", "*.d")
    default: "*.raw"
---

# RAW to mzML Converter

Convert mass spectrometry RAW files from various vendors (Thermo, Bruker, Sciex, Agilent, Waters) to mzML format using a black box conversion tool. mzML is an open, XML-based format for mass spectrometry data that is widely supported by downstream analysis tools.

## Usage

Run the conversion with required parameters:

```bash
python scripts/conversion.py --input_path /path/to/raw/files --output_dir /path/to/mzml/output
```

For batch conversion of a directory:

```bash
python scripts/conversion.py --input_path /data/raw_experiments --output_dir /data/mzml_converted --vendor thermo --peak_picking true
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input_path | string | yes | - | Path to input RAW file or directory |
| output_dir | string | yes | - | Directory for output mzML files |
| vendor | enum | no | auto | Vendor name (thermo, bruker, sciex, agilent, waters, auto) |
| peak_picking | boolean | no | true | Enable peak picking during conversion |
| centroiding | boolean | no | true | Enable centroiding (profile to centroid) |
| compression | boolean | no | true | Enable compression to reduce file size |
| recursive | boolean | no | true | Search recursively in subdirectories |
| file_pattern | string | no | *.raw | File pattern to match |

## Vendor Support

This skill supports conversion from the following vendor formats:

### Thermo Scientific (.raw)
- Requires: Thermo RAW file libraries
- Recommended parameters: vendor="thermo", peak_picking=true

### Bruker Daltonics (.d)
- Requires: Bruker CompassXport or similar
- Recommended parameters: vendor="bruker", centroiding=true

### Sciex (.wiff, .wiff.scan)
- Requires: AB SCIEX MS Data Converter
- Recommended parameters: vendor="sciex", compression=true

### Agilent (.d)
- Requires: Agilent MassHunter
- Recommended parameters: vendor="agilent", peak_picking=true

### Waters (.raw)
- Requires: Waters MassLynx
- Recommended parameters: vendor="waters", centroiding=true

## Conversion Process

1. **Input Validation**: Check that input files exist and are readable
2. **Vendor Detection**: Auto-detect vendor if not specified
3. **Parameter Setup**: Configure conversion parameters based on vendor and user preferences
4. **Conversion**: Convert each RAW file to mzML format
5. **Quality Check**: Verify output files are valid mzML
6. **Log Generation**: Create conversion log with details

## Examples

### Example 1: Single File Conversion
```bash
python scripts/conversion.py \
  --input_path /data/experiment.raw \
  --output_dir /data/mzml_output \
  --vendor thermo \
  --peak_picking true \
  --centroiding true
```

### Example 2: Batch Directory Conversion
```bash
python scripts/conversion.py \
  --input_path /data/raw_files \
  --output_dir /data/mzml_converted \
  --vendor auto \
  --recursive true \
  --file_pattern "*.raw"
```

### Example 3: Bruker Data Conversion
```bash
python scripts/conversion.py \
  --input_path /data/bruker_experiment.d \
  --output_dir /data/mzml_output \
  --vendor bruker \
  --centroiding true \
  --compression false
```

## Output Files

For each conversion, the following files are generated:

1. **`<basename>.mzML`**: The converted mzML file
2. **`conversion_log.txt`**: Log file with conversion details including:
   - Input file paths
   - Output file paths
   - Conversion parameters
   - Success/failure status
   - Any errors or warnings

## Error Handling

### Common Issues and Solutions

1. **File Not Found**
   - Check file path and permissions
   - Verify file extension matches expected format

2. **Vendor Detection Failure**
   - Specify vendor explicitly using `--vendor` parameter
   - Check file header for vendor signatures

3. **Conversion Failure**
   - Check disk space in output directory
   - Verify vendor libraries are installed
   - Try different conversion parameters

4. **Invalid Output**
   - Validate mzML file with mzML validator
   - Check conversion log for warnings

## Performance Considerations

### Memory Usage
- Large RAW files may require significant memory
- Consider converting in batches for very large datasets

### Disk Space
- mzML files are typically larger than RAW files
- Enable compression to reduce file size
- Ensure sufficient disk space in output directory

### Processing Time
- Conversion time depends on file size and complexity
- Peak picking and centroiding increase processing time
- Batch processing can be parallelized for efficiency

## Best Practices

1. **Test Conversion**: Convert a small subset first to verify parameters
2. **Backup Data**: Keep original RAW files as backup
3. **Document Parameters**: Save conversion parameters for reproducibility
4. **Validate Output**: Check mzML files with validation tools
5. **Monitor Resources**: Watch memory and disk usage during batch conversion

## Integration with Downstream Analysis

mzML files can be used with:
- **Search engines**: MS-GF+, Comet, X!Tandem
- **Quantification tools**: MaxQuant, Skyline
- **Visualization**: TOPPView, MSnbase
- **Proteomics pipelines**: OpenMS, Trans-Proteomic Pipeline

## Notes

- The actual conversion is handled by a black box tool (`conversion.py`)
- Vendor-specific libraries may need to be installed separately
- Conversion parameters may need adjustment for specific instrument types
- Always validate converted files before downstream analysis