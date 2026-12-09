# Paper_model search parameters — progress & handoff

Last updated: 2026-12-09. Repo: `yaml_workflow_gen` (the `msflow-spec` engine, vendored into
MSFlow as a wheel).

## Where things stand

| Stage | Status |
|---|---|
| Brainstorm / requirements | **Done** (conversation with owner, 2026-11-12 → 11-18) |
| Design doc | **Done, approved** — `docs/superpowers/specs/2026-11-12-paper-model-search-parameters-design.md` |
| Builder check of the design | Done; 5 questions sorted (4 settled as my calls, 1 answered by owner — see design §"Calls I made") |
| Implementation plan | **Done, awaiting owner review** — `docs/superpowers/plans/2026-11-18-paper-model-search-parameters.md` |
| Implementation | **Not started.** No product code written. Nothing committed yet (both docs are untracked). |

## What the feature is (one paragraph)

When `spec_gen.build_spec` has found a PXD accession (reproduce mode only), it calls the
**Paper_model** service (`G:\UIC_PHD\Paper_model\serve.py`, granite-4.2-3b + LoRA
`runs/granite-species-v6/best`, fine-tuned on PRIDE protocol text) at
`GET {MSFLOW_PAPER_MODEL_URL}/extract/{PXD}` and takes its **search parameters and species**.
The OpenRouter model stops extracting search parameters (it is not fine-tuned for that).
Unset env var or any failure → the search fields come from the SDRF only; the build never
fails because of Paper_model.

## Decisions already made (do not re-open)

Owner's decisions:
- Paper_model **always wins** over SDRF and paper for search parameters.
- Paper_model **species also wins over the SDRF organism** ("SDRF could be wrong"); the
  disagreement is flagged in provenance with `REVIEW`.
- OpenRouter is no longer asked for search parameters at all.
- Keep it an easy, self-contained feature inside `yaml_workflow_gen` — not a new MSFlow service.

My calls (marked in the design doc, owner read them):
1. **Defaults are not extractions.** Paper_model backfills every field from
   `schema/default_template.json` and `fdr` is always `fixed` 1%. Only `protocol`/`api`/`sdrf`
   sources fill `verification.original_method`, `experimental_design`, `inputs.fasta`; the
   complete set (defaults included) goes into a new top-level `search_parameters` block with
   per-field `provenance`.
2. `experimental_design.acquisition` stays with SDRF/OpenRouter — Paper_model's
   `acquisition_method` is a *search mode* that folds PRM/SRM into DDA.
3. Quant `type`/`plex` resolved per subfield; the paper regex may still supply a plex.
4. Paper_model skipped in `de_novo` mode.
5. Several species → prefer the one matching the current organism, not alphabetical `[0]`.
6. No `/health` call; no `adapter` key in the block.

## Next step

1. Owner reviews the plan and picks an execution approach. My recommendation: **Native**
   (implement in-session, one fresh reviewer at the end) — tasks share tight interfaces and
   the tests pin every behaviour.
2. Then start at **Task 1** of the plan (`msflow_spec/paper_model.py: fetch` + fixture copy).
   Run tests from the repo root: `python -m pytest tests -q`.
3. Task 6 is the only one touching MSFlow (`G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired`,
   branch `dev`): `.env.example`, `.claude/CLAUDE.md`, then
   `bash scripts/vendor-spec.sh && uv lock --upgrade-package msflow-spec && uv sync --reinstall-package msflow-spec`.

## Facts worth not rediscovering

- Paper_model record shape and a real example: `G:\UIC_PHD\Paper_model\runs\serve_cache\granite-species-v6\PXD043814.json`
  (to be copied to `tests/fixtures/paper_model_PXD043814.json` in Task 1). In it: SDRF said
  *Rattus norvegicus*, PRIDE/Paper_model say *Homo sapiens*; enzyme `Trypsin/P`, 7 ppm / 0.5 Da,
  `fdr` source `fixed`, `peptide_length.max` and `max_variable_mods` are defaults.
- `serve.py` defaults to port **8000 = MSFlow backend's port**. Docs use `--port 8010`.
  From inside Docker the host is `http://host.docker.internal:8010`.
- Start the service: `cd G:\UIC_PHD\Paper_model && .venv-win\Scripts\python serve.py --port 8010`
  (GPU, ~1 min load; `GET /health` shows `"model": true`).
- `examples/1.sdrf.tsv` → organism `Homo sapiens`, enzyme `Trypsin`, mods Carbamidomethyl /
  Acetyl + Oxidation, quant LFQ. Tests that need a disagreeing SDRF do a string replace.
- Current OpenRouter keys: `llm._METHOD_KEYS` (`llm.py:124`) — shrinks to
  `instrument, search_engine, acquisition, fractionation, quant_method`.
- `score.py` reads `verification.original_method.*` as strings via `_same_fact`; shapes must
  stay `"Trypsin/P"`, `"2"`, `"1%"`, `"7 ppm"`, `"0.5 Da"`.
- Running engine scripts: put `G:\UIC_PHD\MSFlow\yaml_workflow_gen` on `PYTHONPATH` or the
  installed wheel shadows the source (see MSFlow CLAUDE.md Gotchas).
- `yaml_workflow_gen` working tree already has unrelated uncommitted changes
  (`llm.py`, `msflow_spec/pdf.py`, `spec_gen.py`, `tests/test_pdf.py`, untracked `score.py`
  and several tests). Stage only this feature's files when committing.

## Related repos

- Engine (this repo): `G:\UIC_PHD\MSFlow\yaml_workflow_gen`
- Paper_model service: `G:\UIC_PHD\Paper_model`
- MSFlow app: `G:\UIC_PHD\MSFlow\MSFlow_copy_Chris_dev_wired` (branch `dev`)
- Test papers + answer keys: `G:\UIC_PHD\MSFlow\Test_papers\*.answer.yaml`
