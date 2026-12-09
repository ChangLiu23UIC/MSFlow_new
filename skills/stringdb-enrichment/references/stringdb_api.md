# STRING-DB REST API Reference

Base URL: `https://string-db.org/api`

Requests take the form `{base}/{output_format}/{endpoint}` with parameters
passed as a GET query string or as a POST body. This skill uses POST so that
large identifier lists are not constrained by URL length.

Common output formats: `tsv`, `tsv-no-header`, `json`, `image`.

## Shared parameters

| Parameter | Description |
|-----------|-------------|
| `identifiers` | Gene/protein identifiers, separated by a carriage return (`%0d` when URL-encoded; newline-joined before encoding). |
| `species` | NCBI taxonomy id (e.g. `9606` for human). |
| `caller_identity` | A short string identifying your application/script. Always send this so STRING can contact you about heavy use. |

## Endpoints used by this skill

### Map identifiers — `get_string_ids`

`GET/POST {base}/{format}/get_string_ids`

Parameters: `identifiers`, `species`, `limit`, `echo_query`, `caller_identity`.

Resolves free-text gene/protein names to canonical STRING identifiers. STRING
also performs this mapping implicitly for the enrichment and network endpoints,
so it is optional for this workflow.

### Functional enrichment — `enrichment`

`GET/POST {base}/tsv/enrichment`

Parameters: `identifiers`, `species`, `caller_identity`.

Performs over-representation (functional enrichment) analysis against GO,
KEGG, Reactome, Pfam, InterPro and other annotation categories. Returns TSV
with the following columns:

| Column | Description |
|--------|-------------|
| `category` | Annotation source (e.g. `Process`, `KEGG`, `RCTM`). |
| `term` | Term identifier within the category. |
| `number_of_genes` | Number of input genes annotated to the term. |
| `number_of_genes_in_background` | Term size in the background genome. |
| `ncbiTaxonId` | Species taxonomy id. |
| `inputGenes` | Input identifiers matched to the term. |
| `preferredNames` | STRING preferred names for those genes. |
| `p_value` | Raw enrichment p-value. |
| `fdr` | Benjamini-Hochberg corrected false-discovery rate. |
| `description` | Human-readable term description. |

Results in this skill are sorted ascending by `fdr`.

### Network image — `network`

`GET/POST {base}/image/network`

Parameters: `identifiers`, `species`, `add_white_nodes`, `network_flavor`,
`caller_identity`.

Returns PNG image bytes of the interaction network. `add_white_nodes` adds
extra interactors beyond the input set; `network_flavor` selects the edge
style (`evidence`, `confidence`, or `actions`).

### Permanent link — `get_link`

`GET/POST {base}/tsv-no-header/get_link`

Parameters: `identifiers`, `species`, `caller_identity`.

Returns a single stable URL string that reopens the same network on the STRING
website. The link is permanent and shareable, so it can be stored in reports
or lab notebooks for later interactive exploration.

## Common species taxonomy ids

| Organism | Taxon id |
|----------|----------|
| Human (Homo sapiens) | 9606 |
| Mouse (Mus musculus) | 10090 |
| Rat (Rattus norvegicus) | 10116 |
| Yeast (S. cerevisiae) | 4932 |
| E. coli K-12 | 511145 |
| Zebrafish (Danio rerio) | 7955 |
| Fruit fly (D. melanogaster) | 7227 |
| Arabidopsis thaliana | 3702 |

## Rate limits and etiquette

The STRING REST API is a free public service. Be polite:

- Always send a meaningful `caller_identity`.
- Batch identifiers into a single request rather than one request per gene.
- Avoid hammering the server in tight loops; add delays for large batch jobs.
- Heavy or automated users should consider a local STRING installation.
