"""One uploaded paper = one job that walks the steps and records what each one found.

Jobs live in memory: a restart forgets them, but the slow parts (MinerU, Paper_model)
are cached on disk by their own keys, so re-uploading the same PDF is fast.
"""

from __future__ import annotations

import copy
import threading
import uuid
from pathlib import Path
from typing import Callable

import yaml

from . import analyses, config, dag, execute, paper, pdf, search_params, skills, spec
from . import samples

STEPS = [("read", "Read the PDF"), ("dataset", "Find the dataset"), ("search", "Get the search settings"),
         ("analyses", "Work out the analyses"), ("build", "Draw the workflow")]


class Job:
    def __init__(self, filename: str, pdf_path: Path):
        self.id = uuid.uuid4().hex[:12]
        self.pdf_path = pdf_path
        self.run_root = config.runs_dir()
        self.run_folder = ""
        self.markdown = ""
        self.title: str | None = None
        self.spec_yaml = ""
        self._lock = threading.Lock()
        self._state = {
            "id": self.id, "filename": filename, "status": "running",
            "run_root": str(self.run_root), "paper_key": pdf_path.stem, "run_folder": "",
            "steps": [{"key": k, "label": label, "state": "pending", "detail": ""} for k, label in STEPS],
            "paper": None, "dataset": None, "search": None, "spec": None,
            "analyses": None, "workflow": None, "build": None, "run": None,
        }
        self.stop_run = threading.Event()
        self._spec_version = 0

    def write_spec(self, accession: str | None, record: dict | None, reading: dict | None = None) -> None:
        """The paper spec as far as the steps got, kept on the job and saved to disk."""
        built = spec.build(self.title, self._state["filename"], self.markdown[:4000], accession, record, reading,
                           description=self.markdown)
        mapping = (record or {}).get("sample_manifest")
        if mapping:
            built["dataset"]["sample_manifest"] = mapping
            names = list(dict.fromkeys(r["file"] for r in mapping["rows"]))
            if names:
                built["dataset"]["files"] = names
                built["sources"]["dataset.files"] = "PRIDE"
                built["missing"] = [m for m in built["missing"] if m["field"] != "dataset.files"]
        self._save_spec(spec.to_yaml(built), len(built["missing"]), len(built["conflicts"]))

    def replace_spec(self, text: str) -> None:
        """The person edited the spec on the page. ValueError if it is not a usable spec."""
        try:
            edited = yaml.safe_load(text)
        except yaml.YAMLError as e:
            raise ValueError(f"The spec is not valid YAML: {e}") from None
        if not isinstance(edited, dict):
            raise ValueError("The spec must be a YAML mapping, like the one MSFlow wrote.")
        conflicts = edited.get("conflicts")
        self._save_spec(text, spec.count_missing(edited), len(conflicts) if isinstance(conflicts, list) else 0)

    def _save_spec(self, text: str, missing: int, conflicts: int) -> None:
        self.spec_yaml = text
        folder = config.data_dir() / "specs"
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"{self.pdf_path.stem}.yaml"
        path.write_text(text, encoding="utf-8")
        self._spec_version += 1   # the page reloads the spec when this changes
        self.update(spec={"path": str(path), "missing": missing, "conflicts": conflicts,
                          "version": self._spec_version})

    def run_dir(self) -> Path:
        """Where this paper's workflow runs. Named by the PDF's content, so files put there
        by hand are still found after a restart."""
        return self.run_root / self.run_folder / self.pdf_path.stem

    def snapshot(self) -> dict:
        with self._lock:
            return copy.deepcopy(self._state)

    def update(self, **fields) -> None:
        with self._lock:
            self._state.update(fields)

    def step(self, key: str, state: str, detail: str = "") -> None:
        with self._lock:
            for s in self._state["steps"]:
                if s["key"] == key:
                    s["state"], s["detail"] = state, detail


class Runner:
    """The steps themselves. `read_pdf`, `fetch`, `read_analyses` and `build` are parameters
    so tests can run without MinerU, the Paper_model service or the model behind steps 4 and 5."""

    def __init__(self, read_pdf: Callable | None = None, fetch: Callable | None = None,
                 build: Callable | None = None, read_analyses: Callable | None = None,
                 timeout: float | None = None, lookup_samples: Callable | None = None):
        self.lookup_samples = lookup_samples or (samples.lookup if fetch is None else None)
        self.read_analyses = read_analyses or analyses.read
        self.read_pdf = read_pdf or (lambda path: pdf.parse_pdf(path, cache_dir=config.data_dir() / "pdf_cache"))
        self.fetch = fetch or search_params.fetch
        self.build = build or (lambda paper_spec, on_change: dag.build(
            paper_spec, skills.load(config.skills_dir()), on_change=on_change))
        self.jobs: dict[str, Job] = {}
        self.timeout = timeout

    def start(self, filename: str, pdf_path: Path) -> Job:
        job = Job(filename, pdf_path)
        self.jobs[job.id] = job
        threading.Thread(target=self.run, args=(job,), daemon=True).start()
        return job

    def restart_from_accession(self, job: Job, accession: str) -> None:
        """The person named the dataset (none found, the wrong one picked, or a retry)."""
        job.update(status="running", search=None, analyses=None, workflow=None, build=None, run=None)
        job.step("analyses", "pending")
        job.step("build", "pending")
        threading.Thread(target=self._search, args=(job, accession, []), daemon=True).start()

    def rebuild(self, job: Job) -> None:
        """Build the workflow again from the job's spec as it is now (the person may have edited it)."""
        job.update(status="running", run=None)
        threading.Thread(target=self._build, args=(job,), daemon=True).start()

    def execute(self, job: Job) -> None:
        """Run the job's workflow, step by step, in the background. The page watches `run`."""
        workflow = job.snapshot()["workflow"]
        job.stop_run.clear()
        job.update(run={"status": "running", "folder": str(job.run_dir()), "inputs": str(job.run_dir() / "inputs"),
                        "order": [], "steps": {}})

        def work() -> None:
            try:
                execute.run(workflow, skills.load(config.skills_dir()), config.skills_dir(), job.run_dir(),
                            config.tools(), on_change=lambda state: job.update(run=copy.deepcopy(state)),
                            stop=job.stop_run, timeout=self.timeout)
            except Exception as e:  # the run folder cannot be written, the skills folder is gone, ...
                job.update(run={**(job.snapshot()["run"] or {}), "status": "failed", "error": str(e)})

        threading.Thread(target=work, daemon=True).start()

    def run(self, job: Job) -> None:
        job.step("read", "running", "Reading with MinerU. A few minutes for a new paper, instant after that.")
        try:
            doc = self.read_pdf(job.pdf_path)
        except Exception as e:  # MinerU missing, crashed, or not a PDF
            job.step("read", "failed", str(e))
            job.update(status="failed")
            return
        job.markdown = doc.markdown or doc.text
        job.title = doc.title
        job.update(paper={"title": doc.title, "pages": doc.pages})
        job.step("read", "done", f"Read {doc.pages} pages")

        accessions = paper.find_accessions(job.markdown + "\n" + doc.text)
        if not accessions:
            job.step("dataset", "failed", "No PXD accession in the paper. Type one to continue.")
            job.write_spec(None, None)
            job.update(status="failed")
            return
        self._search(job, accessions[0], accessions[1:])

    def _search(self, job: Job, accession: str, others: list[str]) -> None:
        job.update(dataset={"accession": accession, "others": others})
        job.step("dataset", "done", f"Found {accession}" + (f" (also mentions {', '.join(others)})" if others else ""))
        job.step("search", "running", f"Asking Paper_model about {accession}")
        try:
            record = self.fetch(accession)
            summary = search_params.summarize(record)
        except Exception as e:
            job.step("search", "failed", str(e))
            job.write_spec(accession, None)
            job.update(status="failed")
            return
        if self.lookup_samples:
            job.step("search", "running", "Checking PRIDE filenames, SDRF and sample metadata")
            try:
                mapping = self.lookup_samples(accession, summary["species"])
            except Exception as error:
                mapping = {"rows": [], "warnings": [f"File mapping unavailable: {error}"]}
            summary["sample_manifest"] = mapping
            record = {**record, "sample_manifest": mapping}
        job.step("search", "done", f"Got {len(summary['rows'])} search settings")
        job.write_spec(accession, record)
        job.update(search=summary)
        reading = self._analyses(job)
        if reading:
            if summary.get("sample_manifest"):
                grounded = samples.ground_conditions(summary["sample_manifest"], reading.get("conditions"),
                                                     analyses._body(job.markdown))
                record = {**record, "sample_manifest": grounded}
                job.update(search={**summary, "sample_manifest": grounded})
            job.write_spec(accession, record, reading)
        self._build(job)

    def _analyses(self, job: Job) -> dict | None:
        """Step 4: a model reads what the paper did after the search. A failure here does not
        stop the job: the workflow is still built, as far as the search."""
        job.step("analyses", "running", "Reading the methods, then each figure legend. About a minute.")
        try:
            reading = self.read_analyses(job.markdown)
        except Exception as e:
            job.step("analyses", "failed", str(e))
            return None
        found = reading.get("analyses") or []
        figures = reading.get("figures") or []
        panels = [p for f in figures for p in f["panels"]]
        job.update(analyses={"items": found, "processing": reading.get("processing"),
                             "figures": figures, "dropped": reading.get("dropped") or []})
        detail = (f"Found {len(found)}: " + ", ".join(a["id"] for a in found) if found
                  else "Found none in the paper. Add them to the spec by hand.")
        if panels:
            ms = sum(p["data"] == "mass_spectrometry" for p in panels)
            detail += f". {ms} of {len(panels)} figure panels show the mass spec data"
        job.step("analyses", "done", detail)
        return reading

    def _build(self, job: Job) -> None:
        """Step 4: the model turns the spec into a graph; the page sees it grow."""
        job.update(status="running", workflow=None, build=None)
        job.step("build", "running", "Asking the model for the first step")

        def on_change(workflow: dict) -> None:
            job.update(workflow=copy.deepcopy(workflow))
            job.step("build", "running", _size(workflow) + " so far")

        try:
            paper_spec = yaml.safe_load(job.spec_yaml)
            result = self.build(paper_spec, on_change)
        except Exception as e:  # the skills folder is missing, the spec will not load, ...
            job.step("build", "failed", str(e))
            job.update(status="failed", build={"ok": False, "summary": "", "problems": [str(e)],
                                               "calls": 0, "rejected": 0, "adjusted": [], "no_analyses": False})
            return
        workflow = result["workflow"]
        job.update(review_id=uuid.uuid4().hex)
        job.update(workflow=workflow, build={
            "ok": result["ok"], "summary": result["summary"], "problems": result["problems"],
            "calls": result["calls"], "rejected": result["rejected"], "adjusted": result.get("adjusted") or [],
            "no_analyses": not paper_spec.get("analyses"),
        })
        if result["ok"]:
            job.step("build", "done", "Drew " + _size(workflow))
            job.update(status="done")
        else:
            job.step("build", "failed", "Not finished: " + "; ".join(result["problems"][:2]))
            job.update(status="failed")


def _size(workflow: dict) -> str:
    nodes, edges = len(workflow["nodes"]), len(workflow["edges"])
    return f"{nodes} step{'' if nodes == 1 else 's'}, {edges} link{'' if edges == 1 else 's'}"
