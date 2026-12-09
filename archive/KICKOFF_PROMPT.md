# Kickoff prompt for the restart agent

Paste the block below as the first message in the new, empty repo. Written 2026-12-09.
Append "Skip the clarifying questions; the archive answers them." if you want it to start
without asking anything.

---

I'm restarting **MSFlow** in this empty repo. Everything you need to know about the previous attempt is in `G:\UIC_PHD\MSFlow\archive\` — read `README.md`, then `STATE.md`, then skim `FILE_GUIDE.md` before writing anything. Treat the archive as read-only history.

**The product:** take a published proteomics paper (PDF), reproduce its result end-to-end, then let the user extend the analysis. Four stages:
1. PDF → MinerU (CPU `pipeline` backend) → structured experiment spec (`spec.yaml`)
2. The paper's PXD accession → our fine-tuned Paper_model service → search parameters + species → merged into the same spec
3. Spec → a DAG where **every node is a skill** (`SKILL.md` + scripts). Some nodes wrap external software (MSFragger/FragPipe, DIA-NN, ThermoRawFileParser…), others are statistical/plotting (DEG, heatmap, volcano, PCA, Venn…). An executor agent runs the DAG.
4. Re-run the paper's search on its own PRIDE data and compare the reproduced result with the paper's claims.

**What already works and should be carried over, not rewritten:** the spec engine (`archive/1_pdf_to_spec/` — slot/tier resolution, SDRF parser, MinerU wrapper, closed vocabularies, `score.py`), the tool-call-based DAG builder and conformance check (`archive/3_dag_construction/backend/agent/`), the executor shape, and the four real skills in `archive/4_skills/`.

**What is missing (in priority order):**
1. A real `mzml-database-search` skill (FragPipe/MSFragger first; DIA-NN later) and a real `raw-to-mzml` — both are placeholders today
2. A `download-pride` skill (list + fetch raw files for a PXD)
3. Paper_model → spec integration — design and TDD plan are already approved in `archive/1_pdf_to_spec/docs/superpowers/`; implement that plan, don't redesign it
4. Conformance repair loop (currently log-only) and a claims-vs-results comparison step
5. A new UI (the old React frontend was deliberately not archived)

**Layout for this repo:** one repo — spec engine as a package, skills as a directory, backend + executor; Paper_model stays a separate HTTP service (GPU, its own torch stack). No vendored wheel, no external skills release.

**Non-negotiable constraints:** `STATE.md` §2 lists ten decisions already made (SDRF is design truth; Paper_model wins for search params and species; defaults are not extractions; one general profile; MinerU in its own venv — never in the backend's; spec building never blocks; etc.). Do not re-open them. `STATE.md` §4 lists the dependency traps that cost days — read it before any `pip install`.

Start by proposing the repo skeleton and the order you'd tackle the missing pieces. Don't write code until I've agreed to the skeleton.
