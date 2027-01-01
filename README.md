# MSFlow

Reproduce a proteomics paper from its PDF, then extend the analysis by chat.

See [validation and four PDF accession mismatches](VALIDATION.md) for the catalogue audit.

### Reviewing file assignments

After search settings load, open **File assignments** to inspect species, conditions and source rows. MSFlow reads SDRF first, then fills gaps from PRIDE-listed metadata, sample sheets and experimental design tables downloaded over HTTPS from the PRIDE FTP archive. It recognizes CSV, TSV, delimited TXT and XLSX (requires openpyxl) up to 16 MB each. Tables need a filename column and an explicit assignment such as condition, species or experiment. MSFlow matches basenames ignoring case and trailing .gz or .zip. A metadata filename without its extension must match exactly one listed file. Conflicts need review. Missing fields fall back to filename tokens such as human, mouse, ctrl and treated.

Workflow generation uses `dataset.sample_manifest.rows` to supply matrix columns and JSON sample groups. For filename-only conditions, MSFlow looks for an extracted design label in a sentence mentioning mass spectrometry or proteomics and matches that label or a known alias to a filename token. The review panel shows the supporting excerpt. This is a heuristic. Check that the passage describes the intended experiment. Unsupported guesses block affected steps until reviewed. SDRF labels retain priority.

The Spec editor accepts `experiment` on each row to override inferred MSQ identifiers, `include: false` to exclude a row from downstream groups, and `confirmed: true` after resolving a filename conflict. Rebuild after editing. Download and database search still use the full dataset. Mixed experiments or species, unresolved conditions, duplicate columns and unsupported channels block affected steps. File counts alone cannot establish independent biological replication or pairing.

### Workflow preflight

**Sample repair.** A label such as `c2` is resolved through `design.conditions` and matched to one manifest group. For an unambiguous two-group comparison, group 1 is the denominator and group 2 the numerator when the lists are missing. Review file membership before execution. For unpublished mappings, fill in the file-level conditions only from verified evidence and rebuild. Replicate files alone do not prove biological replication.

**Enrichment.** For a `pathway_enrichment` analysis the builder looks for a supported selection rule in the quoted paper passage. A generic GO mention requires review. In the Spec, set `selection` on that analysis to match the original method.

| Selection | Required evidence and inputs |
|---|---|
| `significance` | A differential table with Gene, significant and direction |
| `fold_change` | A linear fold_change column, Gene and an explicit symmetric `fold_threshold` above 1. A threshold of 2 selects ratios ≥2 and ≤0.5 |
| `author_list` | `inputs/author_genes.csv` with Gene or Protein identifiers that map to genes in the upstream table |
| `gsea` | Ranked data and `inputs/gene_sets.gmt` or an Enrichr library. Check `rank_by` against the paper. The prerank default is log2FC |

The first three modes use Enrichr and send selected gene symbols to the service when executed. Verify organism, gene sets and selection rules before running. Local GMT-based GSEA runs offline.

**Abundance scale.** Select a step to see its expected output scale. MSFlow tracks known raw LFQ, normalized log2 isobaric matrices, log transforms, normalization and fold changes through supported processing steps. Missing scale options are filled from the parent. Contradictions and repeated normalization or log transforms require review. Unknown scales, including external tables without provenance, require manual verification.

After the graph is built, the workflow notice lists incompatible steps. Select a node for details. The runner recomputes the report before starting scripts, including checks for external files in the run's inputs folder. The graph and run JSON expose the results under `preflight`, keyed by node ID. A successful graph build can still have blocked steps.

Every installed skill contributes its declared input patterns, outputs and parameter requirements. Preflight checks dependencies, required values, enums, numeric types, sample group JSON and file compatibility. It distinguishes selected roles including spectra, FASTA, expression matrices and differential results. Steps without runnable scripts need supplied outputs. Declared patterns cannot prove that a future file contains the right data.

Graph generation can restore a missing PRIDE accession from the spec, connect a heatmap to the unique matrix upstream of its test and insert raw-to-mzML conversion for an explicitly raw-only DIA feed. A conversion does not make a placeholder analysis executable. The runner skips downloads, conversion and searches when every downstream endpoint is blocked by preflight. Other branches can still run. Fix problems in the Spec and rebuild before retrying.

### How tables pass between steps

For matrix inputs with explicit sample columns or JSON groups, MSFlow checks the headers of candidate tables supplied by upstream nodes. It keeps the original column spelling, matches case and common spectrum filename extensions, and rejects missing or ambiguous samples. See the step's wiring notes for the selected file. Group-independent normalization can proceed with known columns while condition labels are unresolved. Species, experiment and channel conflicts still need review.

For a fold-change-only analysis with two groups and one identified control, MSFlow uses that control as the denominator when no comparison is supplied. Two-group statistical tests also write direction from the signed log2 fold change. The pathway enrichment skill requires Gene, significant and direction. A ratio alone cannot supply those significance calls. An incompatible input blocks the affected branch and its dependents while independent steps continue. The overall run still reports incomplete work.

## What works today

1. **Read the PDF** with MinerU (`pipeline` backend) into markdown, cached by content hash.
2. **Find the dataset**: the PXD accession the paper names most often.
3. **Get the search settings** for that PXD from the Paper_model service (fine-tuned Granite).

4. **Work out the analyses** (`msflow/analyses.py`): Gemma 4 E4B reads the parts of the
   paper about data analysis and the figure captions, and fills in `processing`,
   `design.conditions`, `design.comparisons` and `analyses` in the spec. Code checks the
   answer: an analysis is kept only if the paper uses the words for it. Each figure
   legend is then read on its own, panel by panel: what plot it is, and whether it shows
   the mass spectrometry data or something else (RNA data, western blots, cell assays).
   Only the mass spectrometry panels become analyses; the others are listed on the page
   as skipped. It is a small model, so check what it found (left side of the page,
   "After the search" and "Figure panels"). Command line:
   `python -m msflow.analyses data/pdf_cache/<hash>-pipeline/doc/auto/doc.md`.
5. **Build the workflow graph** from the paper spec (`msflow/dag.py`): Gemma calls four
   checked tools to add skills and connect them. On the page the graph is drawn as it
   grows; click a step to see its parameters. The Spec tab is editable: change the
   spec, press **Rebuild workflow**, and the edit is saved and the graph built again.
   From the command line:
   `python -m msflow.dag templates/paper-spec.PXD043814.yaml --runs 10`.
   On the sample spec 8 of 10 builds passed the graph checks (2026-12-09); the parameter
   values it fills in are not yet reliable.
6. **Review and start manually** (`msflow/execute.py`). Upload builds a graph and looks up
   repository metadata. Raw downloads and workflow scripts wait for **Review & run**.
   Inspect the graph and preflight, choose a results subfolder, confirm and press
   **Start workflow**. Cancel leaves the run unstarted. Rebuild after editing the spec.
   The browser URL reopens the job while this app process is running.
   Each step runs in a separate folder under `data/runs/<optional subfolder>/<paper>/`.
   The paper key is the first 16 characters of the PDF's SHA-256 hash. The file
   paths the model wrote are ignored: outputs go in the step's folder and inputs come
   from the steps that feed it (the step's panel says which file went where). A failed
   step stops only the steps that depend on it. Click a step to see its files, pictures,
   command and log. From the command line: `python -m msflow.execute workflow.json run_folder`.
   - Files of your own (raw files, a protein table) go in `inputs/` under the displayed destination.
     A first step reads from there.
   - A step whose skill has no working script cannot run. Put its output files in its
     folder and run again: the run carries on from there.
   - A folder whose name starts with `_` inside a step's folder holds that step's working
     files (FragPipe's are in `_fragpipe/`) and is not passed to the next step.
   - Checked on 2026-12-10 with real scripts on made-up data (log2, differential test,
     volcano, heatmap) and one real Thermo raw file converted by msconvert.
   - Checked on 2026-12-11 on PRIDE dataset PXD000001 (one TMT 6-plex raw file): download,
     FragPipe search with TMT quantification (485 proteins), reporter-ion protein matrix
     and log2 transform ran as one workflow. An identification-only search of a human raw
     file also ran (3,409 proteins).
   - Checked on 2026-12-11 on a whole paper from its PDF (Cell Reports 2025, PXD059551, 16 DIA
     raw files, E. coli): download, conversion, DIA search and identification count ran;
     379 proteins against the authors' 443, 342 genes shared, and all eight proteins of the
     paper's pull-down result found. The search settings read from PRIDE had to be
     corrected by hand in that run. The paper has no differential test, so the analysis
     steps (differential test, volcano, heatmap) are still untested on real data.
   - Checked on 2026-12-20 on four raw files of PXD000644 (B. subtilis, iTRAQ 4-plex, LTQ Orbitrap
     Velos): download, conversion, database and the FragPipe iTRAQ4 search ran as one workflow;
     864 proteins, 841 with reporter abundances in the four channels. The settings were written
     by hand (the models were off), only 4 of the 18 fractions were searched, and the result
     was not compared with the authors'. Channels are still named channel_114 to channel_117.
   - Rerun on 2026-12-14 after two corrections, with no hand edits (raw files reused from
     the first download): same result, 379 proteins, 342 genes shared, eight of eight.
     The corrections: carbamidomethylation is always a fixed modification, a modification
     the SDRF calls fixed is fixed, and one PRIDE lists or the protocol text names is added
     as variable (`msflow/spec.py`); the search step's settings are copied from the spec
     by code, and what the model wrote for them is dropped (`msflow/dag.py`). A value the
     spec marks as a default is not passed on, so a default edited by hand in the spec
     counts only when its entry under `sources` is changed too.
   - Checked on 2026-12-17 on a second whole paper from its PDF (Molecular Cell 2024, PXD044261,
     18 label-free DDA raw files, human and mouse, 13.6 GB), with no hand edits: download,
     conversion and two label-free searches ran. Against the authors' three MaxQuant tables,
     by lead gene: 90% of theirs found in the human experiment, 89% and 87% in the two mouse
     ones; rank correlation of LFQ intensities 0.81 to 0.89 per sample; p62 enrichment
     reproduced. The run stopped at `merge-tables` (no script then), so the differential test,
     volcano and heatmap did not run. What went wrong:
     - The download needed four passes: PRIDE dropped connections and three tries per file
       were not enough. Each pass repeated the FASTA and decoy steps that had finished.
     - The graph searched all 18 files against human and again against mouse; the paper
       searched each cell line against its own species. The mouse search was wired to two
       database files.
     - Missed from the paper: the ubiquitin (GlyGly) variable modification, the two bait
       sequences added to the database, the HEK293 comparison, and that Figures 4D and 4E
       show the mass spectrometry data. The title was read as the journal's name.
     - `search_summary.txt` gives protein and peptide counts added up over the samples
       (46,396 proteins where the matrix has 4,925).
   - Fixed on 2026-12-18, from that test: the download carries on through dropped
     connections; a run started again skips the steps that finished; several species get
     one combined database and one search, by code (`dag.tidy`); `merge-tables` has a
     script; ubiquitin in the protocol text adds GlyGly (K); the summary counts each
     protein once; the journal's name is not taken as the title; a figure legend includes
     the panel paragraphs under its title line (not yet reread by the model).
   - Rerun on 2026-12-18 with the corrected graph (raw files reused; the graph was the
     model's from the first run, put through `dag.tidy` by hand, as the model services
     were off): download, combined human and mouse database (75,386 entries with decoys),
     conversion and one search ran, 7,254 proteins, 80 PSMs with GlyGly on lysine. It
     stopped at the differential test, which was given condition names where it needs
     sample names. **The combined database reproduces this paper less well than a search
     per species.** By gene, whatever the species, 89 to 90% of the authors' lead genes
     are still found. But in each sample about a third of the proteins are assigned to
     the other species (1,283 mouse proteins in the human cells), so counting only the
     right species it is 78% (human) and 74% and 71% (mouse), against 90%, 89% and 87%
     when each file was searched against its own species; p62 is missing from two mouse
     samples. Human and mouse proteins share too many peptides for one database to tell
     them apart. What is needed is to know each file's species and search it against that
     one alone; that is not built.
   - Checked on 2026-12-29 on a third whole paper from its PDF (Science Advances 2023, PXD038364,
     4 label-free DDA raw files of pull-downs, human, 5.5 GB), drawn at random from `100-papers/`.
     Reading, download, database, conversion and search ran; the run stopped at
     `filter-valid-values`, which was given no sample groups, so no analysis step ran. The search
     needed two hand edits: reviewed proteins only and no Phospho (S/T/Y). As read (all 264,000
     human UniProt entries, GlyGly and the SDRF's Phospho) the index was over 70 GB and the search
     ran out of memory at 16 GB and at 10 GB. The paper says "Swissprot/Trembl", but the authors'
     MaxQuant table holds reviewed entries only, searched with GlyGly and oxidation. Result: 2,636
     proteins. Against the authors' table for the two Q Exactive files: 72% and 58% of their
     protein groups found (144 and 38 groups); of their three GlyGly sites on α-synuclein (K45,
     K58, K60) only K60 was found. Ubiquitin K63- and K11-linked peptides were seen with wild-type
     ubiquitin and not with the ΔGG control, K48 nine times higher, in line with Fig. 2a.
     What went wrong: the search script did not know the SDRF's name `GG` (fixed); the model put
     the blots' ANOVA and Tukey test onto the mass spectrometry data, and seven of its nine
     conditions and all four comparisons are not in that data; the graph lives only in the app's
     memory and was lost when the app was stopped. The database is now the reviewed proteins
     only unless the paper names TrEMBL or unreviewed entries (`spec.build`).
   - Not yet run: iTRAQ, TMT sets above 6-plex.

Known gaps: nothing says which raw file is which sample, so a differential test cannot
run unaided; `deg-analysis` with its default test gives wrong fold changes on
log-transformed input; `normalize-matrix`, `pca-analysis` and
`generate-report` have no script; nothing compares the result with the paper's numbers.

Not read from the paper yet: the acquisition method, the sample files and which sample
belongs to which condition (so the sample names in a differential test are made up),
and the numbers to check a reproduction against. Chat is not built yet either.

## Where the programs are

Copy `tools.example.yaml` to `tools.yaml` and fill in where MSFragger, MSBooster,
Philosopher, msconvert and the rest are installed. `tools.yaml` is not committed.
A skill script gets each path from the environment (`msconvert` is
`MSFLOW_TOOL_MSCONVERT`), and `GET /api/tools` says which were found.

Three skills drive outside programs or services:

| Skill | What it runs |
|---|---|
| `download-pride-files` | Downloads a dataset's files from PRIDE over HTTPS by its PXD accession. Stops before starting if the files exceed `max_total_gb` (50 by default) |
| `raw-to-mzml` | msconvert |
| `mzml-database-search` | FragPipe without its window: MSFragger, MSBooster, Percolator, ProteinProphet, and IonQuant or TMT-Integrator. Only `programs: fragpipe` is needed; the other FragPipe paths in `tools.yaml` are for scripts that call a program directly |

`tmt-reporter-quant` needs no outside program: it builds the protein matrix from the search's PSM table.

The paper does not say which file is which sample, so the search reads two optional files
put beside the spectra: `samples.tsv` (`file`, `experiment`, `replicate`) and, for TMT or
iTRAQ, a file ending `annotation.txt` (`channel sample` per line). Without them each file is
a sample (label-free) and each channel is named after itself.

## Run it

Three processes. Paper_model needs the GPU and its own environment, so it stays separate.

```powershell
# 1. Paper_model (about a minute to load)
cd G:\UIC_PHD\Paper_model
.venv-win\Scripts\python serve.py --port 8010

# 2. Gemma for the analyses and the workflow graph (llama.cpp; the first run downloads about 8 GB)
$env:LLAMA_CACHE = "G:\UIC_PHD\Paper_model\models\gguf"
E:\llama-b9101-bin-win-cuda-13.1-x64\llama-server.exe -hf ggml-org/gemma-4-E4B-it-GGUF `
  --no-mmproj --jinja --reasoning off -c 24576 -np 1 -ngl 99 --host 127.0.0.1 --port 8020

# 3. MSFlow
cd G:\UIC_PHD\MSFlow_New
python -m uvicorn msflow.app:app --port 8100
```

Open http://127.0.0.1:8100.

MSFlow needs `fastapi uvicorn python-multipart requests` and a `mineru` executable
(`pip install "mineru[pipeline]>=3.4,<4" six`).

| Variable | Meaning | Default |
|---|---|---|
| `MSFLOW_PAPER_MODEL_URL` | Paper_model base URL | `http://127.0.0.1:8010` |
| `MSFLOW_MINERU_CMD` | MinerU executable, if not on PATH | `mineru` on PATH |
| `MSFLOW_DAG_URL` | OpenAI-style endpoint of the model that reads the analyses and builds the graph | `http://127.0.0.1:8020/v1` |
| `MSFLOW_DAG_MODEL` | Model name sent to that endpoint | `gemma-4-E4B-it` |
| `MSFLOW_DAG_API_KEY` | Only for a hosted model | none |
| `MSFLOW_SKILLS` | Folder of skills | `skills/` |
| `MSFLOW_DATA` | Uploads, the PDF cache and workflow runs | `data/` |
| `MSFLOW_RUNS_DIR` | Root for downloaded raw files, intermediate files and results. Set before starting the app, e.g. `$env:MSFLOW_RUNS_DIR = 'D:\MSFlowResults'`. Choose one subfolder in the review dialog. | `<MSFLOW_DATA>/runs/` |
| `MSFLOW_TOOLS` | The file of program paths | `tools.yaml` |

## Papers to label by hand

To measure (and later train) the reading of a paper's statistics, a set of papers is labelled by hand:

```bash
python labelling/fetch_papers.py 100-papers --count 100 --seed 2026   # random PRIDE projects, open-access PDFs
python labelling/parse_papers.py 100-papers                          # MinerU on each (about 1 minute a paper)
python labelling/guess.py 100-papers                                 # optional: Gemma's first guess (needs the model server)
python labelling/review.py 100-papers                                # the page: http://127.0.0.1:8200
```

The page shows each paper's statistics passages, figures, tables and full text beside a form; what is
entered is saved to `100-papers/labels/<PXD>.json` as it is typed. The folder `100-papers/` is not in git.
A paper not yet labelled starts from the model's guess (`100-papers/guesses/<PXD>.json`), which stays
apart from the labels so the two can be compared. Code drops a choice the paper has no words for.
Drawn on 2026-12-21: 100 papers (2013 to 2026), all read by MinerU, all with a guess, none labelled yet.

### A second reading, and the skills that came out of it

All 100 papers were then read in full by Claude Fable 5.2 (20 readers, 5 papers each), which corrected the
form and listed every statistic, processing step and plot each paper uses, each with a quote that code
checks against the paper word for word:

```bash
python labelling/corrected.py 100-papers check      # every corrected file: choices, figure ids, quotes
python labelling/corrected.py 100-papers install    # -> 100-papers/corrected/, which the page shows in place of Gemma's guess
python labelling/catalogue.py 100-papers            # the methods grouped into capabilities, with the skill for each
```

Against that reading, Gemma said "has statistics" for 94 papers where 82 have them, ticked "fold change
only" 37 times against 9, put tests from blots and qPCR onto the proteomics, and never found limma (7
papers), Perseus permutation FDR (7) or MSstats (1). The corrections are a second opinion, not labels: a
person still checks them on the page.

The 1,728 method uses on mass spectrometry data fall into 81 capabilities. 69 of them (1,177 uses) have a
skill that runs; 11 (492 uses) are not graph nodes (quantification and filters done inside the search
program, tests the paper does not name, drawn pathway maps, structural mass spectrometry, custom search
databases, phylogeny, licensed tools such as IPA); 59 uses are one-off methods. To get there, 41 skills
were written or given their missing script, each with tests on small made-up tables that check the numbers
against scipy, statsmodels or a case worked by hand. None has been run on a real dataset or inside a whole
workflow yet. `skills/<name>/SKILL.md` says for each what it does not do and where it differs from the
program it stands in for (limma, Perseus, MSstats, ROTS, ComBat, vsn, edgeR, mixOmics, the TPP package).

With 77 skills the full list no longer fits Gemma's context, so the graph model is shown in full only
the skills a spec calls for (`dag.in_full`: by analysis type and by the words of the spec) and one line for
each of the others. The analysis reader (`msflow/analyses.py`) still names only its 15 kinds of analysis;
widening that list to the new skills is the next step and needs the model server to test.

### Tuning Gemma on the second reading

The corrected papers are also training data for the model itself (a LoRA adapter on Gemma 4 E4B):

```bash
python labelling/trainset.py 100-papers            # -> 100-papers/tune/data/{train,val,test}.jsonl (71 / 10 / 19 papers)
PY=G:/UIC_PHD/Paper_model/.venv-win/Scripts/python.exe     # the Python with torch and peft
$PY labelling/tune.py 100-papers --max-len 5120    # train, about 50 minutes -> 100-papers/tune/run/best
$PY labelling/tune.py 100-papers --answers best    # the tuned model's answers for the held-out papers
python labelling/served.py 100-papers served       # the untuned model's, through the model server and its schema
python labelling/score.py 100-papers served best
```

Each paper gives three examples: the form, the methods as capabilities of `labelling/catalogue.py` (each maps
to a skill) with a quote, and the figures. The model is shown the excerpt MSFlow sends (`analyses.excerpt`,
cut to 14,000 characters: longer examples ran out of a 16 GB card), and an answer is kept only as far as that
excerpt supports it. First run, 2026-12-22, on 52 examples of 18 held-out papers (the server was stopped for
low memory before the last 5):

| | untuned, schema enforced | tuned, no schema |
|---|---|---|
| has statistics right | 15/18 | 18/18 |
| form choices ticked (F1) | 62% | 68% |
| of those, tests (F1) | 43% | 42% |
| methods as capabilities (F1) | 44% | 53% |
| figures: kind of plot right | 52/112 | 61/112 |
| figures: shows mass spec data right | 82/112 | 95/112 |

The gain is small and 18 papers cannot tell most of these differences from chance; naming the test is no
better. The answers it is scored against are the second reader's, not a person's. The adapter is not used by
MSFlow yet: llama.cpp needs it converted to GGUF (`convert_lora_to_gguf.py` of the llama.cpp source at the
server's version), which has not been run, and `msflow/analyses.py` still asks its own questions.

## Layout

```
msflow/      pdf.py (step 1), paper.py (step 2), search_params.py (step 3),
             jobs.py (runs the steps), app.py (web API),
             skills.py (reads skills/), dag.py (builds the workflow graph),
             execute.py (runs it)
tools.example.yaml   where the outside programs are; copy to tools.yaml
skills/      one folder per skill: SKILL.md plus scripts/
frontend/    the page (one file, no build step)
labelling/   draw papers from PRIDE, read them, and the page to label them by hand
tests/       python -m pytest tests -q
mockup/      clickable picture of the intended full flow; not connected to anything
archive/     the previous attempt, read-only reference
data/        uploads and caches; safe to delete
```
