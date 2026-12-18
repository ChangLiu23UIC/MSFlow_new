---
name: download-fasta
description: Download protein FASTA databases from UniProt, NCBI, or custom URLs. Use when the user needs to obtain a reference proteome or protein database for downstream analysis such as database searching or decoy generation. Supports downloading by organism (e.g., human, mouse, yeast) from UniProt proteomes, by NCBI taxonomy ID, or from a direct URL.
inputs: []
outputs:
  - "*.fasta"
  - "download_log.txt"
parameters:
  - name: source
    type: enum
    values: ["uniprot", "ncbi", "url"]
    description: Download source (uniprot for UniProt proteomes, ncbi for NCBI RefSeq, url for a direct download link)
    default: "uniprot"
  - name: organism
    type: string
    description: Organism name (e.g., "human", "Mus musculus", "ecoli") or UniProt proteome ID (e.g., "UP000005640"). For a sample of several organisms give them all in this one step, separated by commas ("Homo sapiens, Mus musculus"); they are written as one database
  - name: output
    type: string
    description: Output file path for the downloaded FASTA file
  - name: include_isoforms
    type: boolean
    description: Include protein isoforms in the download (UniProt only)
    default: "false"
  - name: reviewed_only
    type: boolean
    description: Download only reviewed (Swiss-Prot) entries instead of full proteome (UniProt only)
    default: "false"
  - name: url
    type: string
    description: Direct URL to a FASTA file (required when source is "url")
  - name: include_contaminants
    type: boolean
    description: Append common contaminant proteins (cRAP database) to the downloaded FASTA
    default: "false"
---

# Download FASTA Database

Download protein FASTA databases from UniProt, NCBI, or a direct URL. This skill provides a convenient way to obtain reference proteomes and protein databases needed for proteomics workflows like database searching and decoy generation.

## Usage

Download a UniProt reference proteome by organism name:

```bash
python scripts/download_fasta.py --source uniprot --organism human --output human_proteome.fasta
```

Download from a direct URL:

```bash
python scripts/download_fasta.py --source url --url "https://example.com/database.fasta" --output database.fasta
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| source | enum | no | uniprot | Download source (uniprot, ncbi, url) |
| organism | string | conditional | - | Organism name or proteome ID (required for uniprot/ncbi) |
| output | string | yes | - | Output FASTA file path |
| include_isoforms | boolean | no | false | Include isoforms (UniProt only) |
| reviewed_only | boolean | no | false | Swiss-Prot only (UniProt only) |
| url | string | conditional | - | Direct URL (required when source=url) |
| include_contaminants | boolean | no | false | Append cRAP contaminants |

## Supported Organisms (UniProt)

Common organism names are mapped to UniProt proteome IDs:

| Name | Proteome ID | Description |
|------|-------------|-------------|
| human | UP000005640 | Homo sapiens |
| mouse | UP000000589 | Mus musculus |
| rat | UP000002494 | Rattus norvegicus |
| yeast | UP000002311 | Saccharomyces cerevisiae |
| ecoli | UP000000625 | Escherichia coli K-12 |
| arabidopsis | UP000006548 | Arabidopsis thaliana |
| drosophila | UP000000803 | Drosophila melanogaster |
| zebrafish | UP000000437 | Danio rerio |

You can also pass a UniProt proteome ID directly (e.g., `UP000005640`).

## Process

1. **Resolve Organism**: Map organism name to proteome ID or taxonomy ID
2. **Build Download URL**: Construct the appropriate API URL for the source
3. **Download FASTA**: Stream download the file with progress reporting
4. **Validate**: Check that the downloaded file is valid FASTA format
5. **Append Contaminants** (optional): Add cRAP contaminant sequences
6. **Generate Log**: Write download metadata to log file

## Examples

### Example 1: Human Proteome from UniProt
```bash
python scripts/download_fasta.py \
  --source uniprot \
  --organism human \
  --output human_proteome.fasta
```

### Example 2: Reviewed Swiss-Prot with Isoforms
```bash
python scripts/download_fasta.py \
  --source uniprot \
  --organism human \
  --output human_swissprot.fasta \
  --reviewed_only \
  --include_isoforms
```

### Example 3: Yeast with Contaminants
```bash
python scripts/download_fasta.py \
  --source uniprot \
  --organism yeast \
  --output yeast_with_contaminants.fasta \
  --include_contaminants
```

### Example 4: Download from Direct URL
```bash
python scripts/download_fasta.py \
  --source url \
  --url "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz" \
  --output custom_database.fasta
```

### Example 5: NCBI RefSeq Proteome
```bash
python scripts/download_fasta.py \
  --source ncbi \
  --organism human \
  --output human_refseq.fasta
```

## Output Files

1. **`<output>`**: Downloaded FASTA file containing protein sequences
   - Standard FASTA format with `>` header lines and sequence lines
   - May be decompressed from `.gz` if source provides compressed files

2. **`download_log.txt`**: Log file containing:
   - Source and URL used
   - Organism and proteome ID
   - Download timestamp
   - Number of protein sequences downloaded
   - File size
   - Options used (isoforms, reviewed_only, contaminants)

## Error Handling

### Common Issues

1. **Network Errors**
   - Check internet connectivity
   - Verify the source URL is accessible
   - Retry on transient failures

2. **Invalid Organism**
   - Check organism name spelling
   - Use UniProt proteome ID directly if name not recognized
   - Check UniProt for available proteomes

3. **Empty Download**
   - Verify the proteome exists on the source
   - Check if reviewed_only filter is too restrictive
   - Try without filters first

4. **Corrupted Download**
   - Re-download the file
   - Check disk space
   - Validate FASTA format after download

## Integration with Workflow

### Downstream Skills
- **add-reverse-decoys**: Add decoy sequences for FDR estimation
- **mzml-database-search**: Use as the search database

### Typical Workflow
```
download-fasta → add-reverse-decoys → mzml-database-search
```

## Notes

- Large proteomes (e.g., human) may take time to download depending on network speed
- UniProt REST API is used for UniProt downloads
- Compressed files (.gz) are automatically decompressed
- Always validate the downloaded FASTA before using in searches
