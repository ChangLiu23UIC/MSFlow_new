---
name: stringdb-enrichment
description: Run STRING-DB functional enrichment from differential-expression results. Use when the user has a DEG/differential-expression table (gene or protein identifiers, optionally with log2 fold-change and FDR) and wants to map those genes to STRING-DB, run functional (GO/KEGG/Reactome) enrichment, export the interaction network image, and save a permanent, shareable STRING link. Identifiers can be filtered to significant rows by FDR and limited to the top genes by absolute log2 fold-change.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.xlsx"
outputs:
  - "enrichment_results.csv"
  - "network.png"
  - "string_link.txt"
parameters:
  - name: input
    type: string
    description: DEG/differential-expression results file (CSV/TSV/Excel) containing a gene column and optional log2FC and FDR columns
    required: true
  - name: gene_column
    type: string
    description: Column holding gene/protein identifiers
    default: "Gene"
  - name: logfc_column
    type: string
    description: Optional column with log2 fold-change values, used to rank and select the top_n genes by absolute value
  - name: fdr_column
    type: string
    description: Optional column with FDR/adjusted p-values, used together with fdr_threshold to keep only significant rows
  - name: fdr_threshold
    type: number
    description: Optional FDR cutoff; only rows with FDR <= threshold are submitted to STRING
  - name: top_n
    type: number
    description: Optional cap on the number of identifiers, selecting the largest absolute log2 fold-changes
  - name: species
    type: string
    description: NCBI taxonomy id (e.g. 9606 human, 10090 mouse)
    default: "9606"
  - name: caller_identity
    type: string
    description: Caller identity string sent to the STRING public API
    default: "msflow-skills"
  - name: output_dir
    type: string
    description: Output directory for the enrichment results, network image, and permanent link
    required: true
---

# STRING-DB Enrichment

Import genes/proteins (and their log2 fold-change values) from a
differential-expression analysis into [STRING-DB](https://string-db.org), run
functional enrichment, export the network image, and save a permanent
shareable link to the network.

## Usage

```bash
python scripts/stringdb_enrichment.py \
  --input deg_results.csv \
  --gene_column Gene \
  --logfc_column log2FC \
  --fdr_column fdr \
  --fdr_threshold 0.05 \
  --top_n 100 \
  --species 9606 \
  --output_dir results/string
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | DEG results file (CSV/TSV/Excel) |
| gene_column | string | no | Gene | Column with gene/protein identifiers |
| logfc_column | string | no | - | log2 fold-change column (ranks top_n) |
| fdr_column | string | no | - | FDR/adjusted p-value column (for filtering) |
| fdr_threshold | number | no | - | Keep rows with FDR <= threshold |
| top_n | number | no | - | Cap identifiers by largest absolute log2FC |
| species | string | no | 9606 | NCBI taxonomy id |
| caller_identity | string | no | msflow-skills | Caller identity for the STRING API |
| output_dir | string | yes | - | Output directory |

## Process

1. **Load DEG results** from CSV/TSV/Excel.
2. **Extract identifiers** from the gene column, optionally filtering to
   significant rows (`fdr_threshold` on `fdr_column`) and limiting to the
   `top_n` genes with the largest absolute log2 fold-change.
3. **Functional enrichment**: POST the identifiers to the STRING `enrichment`
   endpoint and save the parsed, FDR-sorted results.
4. **Network image**: request the STRING network PNG for the identifiers.
5. **Permanent link**: request a stable STRING URL that reopens the same
   network on the website.

All STRING requests are independent and wrapped in error handling, so a
network failure in one step does not abort the whole run.

## Examples

### Example 1: All genes, human, default column
```bash
python scripts/stringdb_enrichment.py \
  --input deg_results.csv \
  --output_dir results/string
```

### Example 2: Significant genes only
```bash
python scripts/stringdb_enrichment.py \
  --input deg_results.csv \
  --gene_column Gene \
  --fdr_column adj_pvalue \
  --fdr_threshold 0.05 \
  --output_dir results/string
```

### Example 3: Top 50 genes by |log2FC| in mouse
```bash
python scripts/stringdb_enrichment.py \
  --input deg_results.tsv \
  --gene_column Gene \
  --logfc_column log2FoldChange \
  --top_n 50 \
  --species 10090 \
  --output_dir results/string
```

## Output Files

1. **`enrichment_results.csv`**: STRING functional enrichment terms with
   columns `category`, `term`, `number_of_genes`,
   `number_of_genes_in_background`, `ncbiTaxonId`, `inputGenes`,
   `preferredNames`, `p_value`, `fdr`, `description`, sorted by FDR.
2. **`network.png`**: STRING interaction network image for the input genes.
3. **`string_link.txt`**: a permanent, shareable STRING URL that reopens the
   same network on the website.

## API Notes / Rate Limits

This skill uses the public STRING REST API at `https://string-db.org/api`.
See `references/stringdb_api.md` for full endpoint and parameter details.

- Be polite to the public service: a meaningful `caller_identity` is always
  sent, and all identifiers are submitted in a single batched request rather
  than one request per gene.
- Avoid running large jobs in tight loops; heavy automated users should
  consider a local STRING installation.

## Dependencies

- Standard library only for HTTP (`urllib.request` / `urllib.parse`); no
  third-party HTTP client is required.
- `pandas` for tabular I/O.

## Notes

- Network calls are made only from `main()`; the helper functions
  (`extract_identifiers`, `build_api_params`, `parse_enrichment_tsv`) are pure
  and importable for offline testing.
- Identifiers are joined with carriage returns as required by the STRING API.
- The permanent link is stable and can be embedded in reports or notebooks for
  later interactive exploration on the STRING website.
