# MSFlow validation at 2e50b52

The current workflow can propose a reconstruction. A successful run alone does not establish agreement with the paper.

## Findings

1. Dataset choice can redirect every later step. Replaying msflow/jobs.py with the 100 cached MinerU Markdown and content-list pairs gave 81 catalogue accessions ranked first, 12 ranked lower, 4 missing while another PXD was found and 3 with no match. The catalogue links a paper to a dataset and does not identify which experiment produced each panel. Review the 33 ambiguous or unmatched cases in pxd-review.csv against data availability and methods. Require an explicit dataset-to-experiment mapping for these cases.
2. Granite runs behind a separate service. msflow/search_params.py accepts a successful JSON response without verifying the returned accession. msflow/spec.py applies rules including reclassifying carbamidomethylation as fixed. Compare the original record, effective settings and actual search configuration against the published protocol. Record conflicts and require review before execution.
3. msflow/analyses.py clean() keeps only one analysis per recognized type and accepts evidence strings without checking that the quoted passage exists. Two contrasts using the same test can collapse into one. Preserve separate comparisons and panel IDs, and verify each quote against the cited passage. msflow/jobs.py continues building when analysis reading fails. Mark those builds as partial.
4. The README documents Claude reading 100 papers and correcting labels. The saved tuning splits have 71 training, 10 validation and 19 test accessions with no overlap. All 100 catalogue DOI strings are distinct. Running python labelling/score.py 100-papers served best reproduced the reported scores on 52 of 57 shared examples across 18 papers. Test selection F1 was 43% served and 42% tuned. Capability F1 was 44% and 53%. Different schema constraints and model-generated reference labels limit interpretation. The application uses a separate prompt and does not explicitly load the adapter. Evaluate the deployed pipeline on independently annotated papers.
5. The README reports 379 versus 443 proteins for PXD059551 and recovery of eight targets. This is historical evidence for one endpoint. Validate a paper with multiple contrasts using matched sample assignments, protein identifiers, effect directions, log2 fold changes, adjusted p-values and panel-level outputs. Define acceptable discrepancies before running.

## Scope

All 268 active tests under tests/ passed in 293 seconds with a fresh temporary directory. Repository-wide pytest stopped during collection with 16 errors in archive/.

Cached files and saved predictions were checked locally. Neither default model port accepted a connection. No fresh PDF inference, model weights, raw search or published numerical results were independently verified. The repository cannot establish historical Claude account settings, transmission, retention or institutional authorization. Preserve prior session and provider audit records for that review.

## Four catalogue accessions missing from PDF text

The original PDFs under `100-papers/pdf/` were checked independently of MinerU using PyMuPDF text extraction and a case-insensitive search for PXD followed by optional whitespace and six digits. Page numbers count from the first PDF page. The filenames reflect the catalogue accession. The PDF files stay local.

| Local PDF | Paper | PDF pages | Accessions in the paper |
|---|---|---|---|
| PXD026560.pdf | [Virus-Receptor Interactions of Glycosylated SARS-CoV-2 Spike and Human ACE2 Receptor](https://doi.org/10.1016/j.chom.2020.08.004) | 19–20 | PXD019937, PXD019940, PXD019938, PXD019939 |
| PXD039848.pdf | [Structure of the ceramide-bound SPOTS complex](https://doi.org/10.1038/s41467-023-41747-z) | 10 | PXD044586 |
| PXD013356.pdf | [Parallel Evolution of Complex Centipede Venoms Revealed by Comparative Proteotranscriptomic Analyses](https://doi.org/10.1093/molbev/msz181) | 13 | PXD006253 |
| PXD016981.pdf | [LncRNA-encoded microproteins: A new form of cargo in cell culture-derived and circulating extracellular vesicles](https://doi.org/10.1002/jev2.12123) | 13 | PXD019486 |

In each case the automatic selection appears in the PDF text. The catalogue association remains unresolved. Check the PRIDE publication links, experiment descriptions and supplementary files before changing any labels. For the first paper, map each of the four accessions to the relevant experiment. The full review list is in [pxd-review.csv](pxd-review.csv).
