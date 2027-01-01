"""Run a workflow graph: each step runs its skill's script in a folder of its own.

    data/runs/<paper>/inputs/        files you supply (raw files, a protein table, ...)
    data/runs/<paper>/01_<step>/     what the step wrote, plus _step.log and _command.txt

The model chose the steps and the plain parameter values (thresholds, column names). The
file paths it wrote are ignored: every output goes into the step's folder, and every input
is taken from the folders of the steps that feed it (or from inputs/). The workflow comes
from a model that read a PDF, so nothing in it may name a file elsewhere on the computer,
and no value may pass for an option of the script. Which file went to which parameter is
recorded with the step, because that match is a guess when a step reads two files.

A step whose skill has no working script cannot run. Put its output files in its folder
and the run carries on from there.
"""

from __future__ import annotations

import fnmatch
import json
import os
import re
import subprocess
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import yaml

from .skills import Skill
from . import matrix_input

_INPUT_NAMES = {"inputs", "deg_results", "expression_data", "mzml_input", "fasta_db", "fasta", "library",
                "dda_results", "set1", "set2", "set3", "peptides_file", "query_file", "spectrum"}
_MANY = {"input_path", "mzml_input", "input_dir"}      # take a whole folder when several files match
_SIDE_FILE = re.compile(r"log|summary|stats|report", re.I)
_GENERIC = {"input", "inputs", "file", "path", "dir", "data", "results", "db", "output"}
_TRUE = {"true", "yes", "1", "on"}
LOG, COMMAND = "_step.log", "_command.txt"
DONE = "_done.json"   # written when a step finishes: its command and the input files it read
LOG_LINES = 40


def _looks_like_option(value: str) -> bool:
    """'-x' or '--out' would be read by the script as an option. A negative number would not."""
    return value.startswith("-") and not re.fullmatch(r"-\d+(\.\d+)?", value)


# Hosts a step may download from: the sequence databases and the contaminant list.
DOWNLOAD_HOSTS = ("uniprot.org", "ebi.ac.uk", "ncbi.nlm.nih.gov", "thegpm.org")


def unsafe(value: str, link_allowed: bool = False) -> str:
    """Why a plain parameter value must not reach a script, or "" if it may.

    A plain value is a threshold, a column name, a title. One that is a path could make a
    script read a file elsewhere on the computer; one that is a link could make it fetch
    from anywhere. Scripts split some values on commas or semicolons, so every piece is
    checked as well as the whole. A link is let through only for a parameter that is a
    link (`url`), and only if it is https to a known database host.
    """
    for v in {value.strip(), *(piece.strip() for piece in re.split(r"[,;]", value))}:
        if ".." in re.split(r"[\\/]", v):
            return "it climbs out of its folder with '..'"
        if "://" in v:
            from urllib.parse import urlsplit
            link = urlsplit(v)
            host = (link.hostname or "").lower()
            if not (link_allowed and link.scheme == "https" and any(host == h or host.endswith("." + h) for h in DOWNLOAD_HOSTS)):
                return ("it is a link to somewhere other than the sequence databases" if link_allowed
                        else "it is a link, and this parameter does not take one")
        elif re.match(r"[A-Za-z]:", v) or v.startswith(("/", "\\", "~")):
            return "it is a file path, and steps only read files from the steps that feed them"
    return ""


def is_output(name: str) -> bool:
    return name == "output" or name.startswith("output_") or name.endswith("_output")


def is_input(name: str) -> bool:
    return name in _INPUT_NAMES or (name.startswith("input") and name != "input_scale")


@dataclass
class Script:
    path: Path
    flags: set[str] = field(default_factory=set)       # every --flag the script takes
    switches: set[str] = field(default_factory=set)    # flags that take no value
    lists: set[str] = field(default_factory=set)       # flags that take several values
    renamed: dict[str, str] = field(default_factory=dict)  # parameter name -> flag, from SKILL.md

    def flag(self, parameter: str) -> str | None:
        for name in (self.renamed.get(parameter), parameter, parameter.replace("_", "-")):
            if name and "--" + name.lstrip("-") in self.flags:
                return "--" + name.lstrip("-")
        return None


def script_for(folder: Path) -> Script | None:
    """The script a skill runs. SKILL.md may name it and rename flags:
    run: {script: add_decoys.py, flags: {input_fasta: input}}"""
    try:
        run = (yaml.safe_load((folder / "SKILL.md").read_text(encoding="utf-8").split("---", 2)[1]) or {}).get("run") or {}
    except (OSError, IndexError, yaml.YAMLError):
        run = {}
    scripts = sorted((folder / "scripts").glob("*.py")) if (folder / "scripts").is_dir() else []
    if run.get("script"):
        scripts = [p for p in scripts if p.name == run["script"]]
    for path in scripts:
        text = path.read_text(encoding="utf-8", errors="replace")
        calls = re.split(r"add_argument\(", text)[1:]
        if not calls:
            continue
        script = Script(path, renamed={str(k): str(v) for k, v in (run.get("flags") or {}).items()})
        for call in calls:
            names = re.findall(r"""["'](--[\w-]+)["']""", call[:160].split("help=")[0])
            if names:
                script.flags.add(names[-1])
                body = call.split("parse_args")[0]
                if re.search(r"""action\s*=\s*["']store_true["']""", body):
                    script.switches.add(names[-1])
                if re.search(r"""nargs\s*=\s*["'][+*]["']""", body):
                    script.lists.add(names[-1])
        return script
    return None


def order(workflow: dict) -> list[str]:
    """Step ids so that every step comes after the steps that feed it."""
    ids = [n["id"] for n in workflow["nodes"]]
    waiting = {i: {e["source"] for e in workflow["edges"] if e["target"] == i and e["source"] in ids} for i in ids}
    done: list[str] = []
    while len(done) < len(ids):
        ready = [i for i in ids if i not in done and waiting[i] <= set(done)]
        if not ready:            # a cycle; the builder forbids them, but never hang on one
            ready = [i for i in ids if i not in done][:1]
        done.extend(ready)
    return done


def _matches(name: str, patterns: list[str]) -> int | None:
    """Position of the first pattern the file name fits, or None."""
    return next((i for i, p in enumerate(patterns) if fnmatch.fnmatch(name.lower(), p.lower())), None)


def _files(folder: Path) -> list[Path]:
    """What a step wrote. Anything under a folder whose name starts with '_' is the step's own
    working files (a search engine leaves hundreds) and is not passed on."""
    if not folder.is_dir():
        return []
    return sorted(p for p in folder.rglob("*") if p.is_file() and p.name not in (LOG, COMMAND, DONE)
                  and not any(part.startswith("_") for part in p.relative_to(folder).parts[:-1]))


def _earlier(folder: Path):
    """What the step's last finished run recorded, or None."""
    try:
        return json.loads((folder / DONE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _left_later(run_dir: Path, path: Path) -> bool:
    """Whether a file in a finished step's folder was written after that step finished. A program
    that reads the folder may leave files of its own there (FragPipe writes `_uncalibrated` files
    beside the spectra); they are not what the step made, and must not make its readers run again."""
    try:
        step = run_dir / path.relative_to(run_dir).parts[0]
        return path.stat().st_mtime_ns > (step / DONE).stat().st_mtime_ns
    except (OSError, ValueError, IndexError):
        return False


def _output_name(node_id: str, skill: Skill, name: str, value, main: bool) -> str:
    """A file name for an output parameter: the model's own if it gave one with an ending."""
    given = Path(str(value or "")).name
    if Path(given).suffix:
        return given
    if main and skill.outputs:
        return next((p for p in skill.outputs if "*" in p), skill.outputs[0]).replace("*", node_id)
    ending = next((Path(p).suffix for p in skill.outputs if Path(p).suffix), ".csv")
    return f"{node_id}_{name}{ending}"


def _pick(name: str, value, skill: Skill, others: list[str], fed: list[tuple[Skill | None, Path]]) -> list[Path]:
    """The fed files that best fit an input parameter, best first. Empty if none fits."""
    words = {w for w in name.lower().split("_") if w not in _GENERIC}
    rival = {w for o in others for w in o.lower().split("_") if w not in _GENERIC} - words
    wanted = Path(str(value or "")).name.lower()
    from .preflight import patterns, compatible
    accepted = patterns(skill, name)
    scored = []
    for source, path in fed:
        if source and skill.name != "pathway-enrichment" and not compatible(source, skill, name):
            continue
        fits = _matches(path.name, accepted)
        if fits is None and path.suffix.lower().lstrip(".") not in words:
            continue
        text = (path.name + " " + (source.name if source else "")).lower()
        score = 10 * (path.name.lower() == wanted) + 3 * any(w in text for w in words) - 3 * any(w in text for w in rival)
        score -= 5 * bool(_SIDE_FILE.search(path.stem))
        if source and _matches(path.name, source.outputs) == 0:
            score += 1
        scored.append((score, path))
    return [p for _, p in sorted(scored, key=lambda x: (-x[0], str(x[1])))]


def _step_of(path: Path, run_dir: Path) -> str:
    """The step folder a fed file is in. A file put in `inputs/` by hand stands for itself."""
    try:
        parts = path.relative_to(run_dir).parts
    except ValueError:
        return str(path)
    return str(path) if len(parts) < 2 or parts[0] == "inputs" else parts[0]


def command(node: dict, skill: Skill, script: Script, folder: Path, fed: list[tuple[Skill | None, Path]],
            python: str) -> tuple[list[str] | None, list[str], str]:
    """The command for one step. Returns (command, notes on what was wired where, problem)."""
    given = dict(node.get("parameters") or {})
    sidecars = {}
    if skill.name == "pathway-enrichment":
        given.pop("input_author", None)
        if given.get("selection") == "author_list":
            sidecars["input_author"] = "author_genes.csv"
    if skill.name == "gsea":
        given.pop("input_gmt", None)
        if not given.get("enrichr_library"):
            sidecars["input_gmt"] = "gene_sets.gmt"
    given.update(sidecars)
    declared = [p.name for p in skill.parameters]
    outputs = [n for n in declared if is_output(n)]
    inputs = [n for n in declared if is_input(n)]
    names = list(dict.fromkeys(
        [n for n in declared if n in given or skill.parameter(n).required or n in outputs[:1] or n in inputs[:1]]))
    plain, files, notes, used = [], [], [], set()   # the file options go last, so nothing can override them
    selected = {}
    matrix_port = "expression_data" if "expression_data" in inputs else "input"
    if (matrix_port in inputs and skill.name != "tmt-irs-normalization"
            and any(given.get(k) for k in ("sample_columns", "group_dict", "group1_samples", "group2_samples"))):
        candidates = _pick(matrix_port, given.get(matrix_port), skill,
                           [n for n in inputs if n != matrix_port], fed)
        tables = [p for p in candidates if p.suffix.lower() in {".csv", ".tsv", ".txt", ".xlsx", ".xls"}]
        if tables:
            try:
                chosen, updates = matrix_input.select(tables, given)
            except (ValueError, TypeError) as error:
                return None, notes, str(error)
            selected[matrix_port] = chosen
            given.update(updates)
            used.add(chosen)
            notes.append(f"Checked sample columns in {chosen.name}")
    for name in names:
        flag, value = script.flag(name), given.get(name)
        if not flag:
            if name in given:
                notes.append(f"{name} was left out: the script has no such option")
            continue
        args = files if is_output(name) or is_input(name) else plain
        if is_output(name):
            value = folder if name.endswith("_dir") else folder / _output_name(node["id"], skill, name, value, name == outputs[0])
        elif is_input(name):
            if name in sidecars:
                sidecar = folder.parent / "inputs" / sidecars[name]
                if not sidecar.is_file():
                    return None, notes, f"Missing inputs/{sidecar.name}"
                files.append(f"{flag}={sidecar}")
                notes.append(f"{name} = inputs/{sidecar.name}")
                continue
            best = _pick(name, value, skill, [n for n in inputs if n != name], fed)
            if skill.name in ("gsea", "pathway-enrichment"):
                best = [p for p in best if p.name not in sidecars.values()]
            if skill.name == "pathway-enrichment" and name == "deg_results" and best:
                required = {"significance": {"Gene", "significant", "direction"},
                            "fold_change": {"Gene", "fold_change"},
                            "author_list": {"Gene"}}[given.get("selection", "significance")]
                compatible = []
                for candidate in best:
                    try:
                        if required.issubset(matrix_input.header(candidate)):
                            compatible.append(candidate)
                    except (OSError, ValueError):
                        continue
                if not compatible:
                    return None, notes, "Pathway enrichment needs " + ", ".join(sorted(required))
                best = compatible
            if not best:
                if skill.parameter(name).required or name == inputs[0]:
                    return None, notes, (f"No file to give to '{name}'. It reads {', '.join(skill.inputs) or 'a file'}, "
                                         "and no step that feeds this one wrote one.")
                continue
            if name == "inputs" and flag in script.lists:   # a step that reads many tables: the best one from each step that feeds it
                by_step = {}
                for path in best:
                    by_step.setdefault(_step_of(path, folder.parent), path)
                value = [by_step[k] for k in sorted(by_step)]
                used.update(value)
                notes.append(f"{name} = {', '.join('/'.join(v.parts[-2:]) for v in value)}")
                args += [flag, *map(str, value)]
                continue
            first = selected.get(name) or next((p for p in best if p not in used), None)
            if first is None:
                if skill.parameter(name).required:
                    return None, notes, f"Need a distinct file for {name}"
                continue
            used.add(first)
            same_place = [p for p in best if p.parent == first.parent and p.suffix.lower() == first.suffix.lower()]
            value = first.parent if name.endswith("_dir") or (name in _MANY and len(same_place) > 1) else first
            notes.append(f"{name} = {'/'.join(Path(value).parts[-2:])}")
        if flag in script.switches:
            if str(value).strip().lower() in _TRUE:
                args.append(flag)
            continue
        if value is None or str(value).strip() == "":
            continue
        if args is plain:
            link = name == "url" or name.endswith("_url")
            why = next(filter(None, (unsafe(str(v), link) for v in (value if isinstance(value, (list, tuple)) else [value]))), "")
            if why:
                notes.append(f"{name} was left out: {why}")
                continue
        many = [str(v).strip() for v in value] if isinstance(value, (list, tuple)) else None
        if flag in script.lists:     # the model writes "a,b,c"; the script wants a b c
            # "a,b,c", or "a b c" as the skills' own pages write it (names with spaces need the commas)
            items = many or [v.strip() for v in (str(value).split(",") if "," in str(value) else str(value).split()) if v.strip()]
            kept = [v for v in items if not _looks_like_option(v)]
            if len(kept) < len(items):
                notes.append(f"{name}: left out {len(items) - len(kept)} value(s) that look like options")
            if kept:
                args += [flag, *kept]
        else:                        # --flag=value: the value can never be read as another option
            args.append(f"{flag}={','.join(many) if many else value}")
    return [python, str(script.path), *plain, *files], notes, ""


def run(workflow: dict, skills: dict[str, Skill], skills_dir: Path, run_dir: Path, tools: dict,
        on_change: Callable[[dict], None] | None = None, stop: threading.Event | None = None,
        timeout: float | None = None) -> dict:
    """Run every step that can run, in order. Returns the state that `on_change` was last given:

    {"status": "running|done|failed|stopped", "folder": str, "inputs": str, "order": [id],
     "steps": {id: {"state": "waiting|running|done|supplied|failed|cannot_run|blocked|stopped",
                    "detail", "folder", "command", "wiring": [str], "files": [str], "log", "seconds"}}}
    """
    stop = stop or threading.Event()
    run_dir = Path(run_dir).resolve()   # each step runs inside its own folder, so the paths it is given must not be relative
    supplied = run_dir / "inputs"
    supplied.mkdir(parents=True, exist_ok=True)
    from .preflight import check, unused_expensive_steps
    checks = check(workflow, skills, _files(supplied))
    skipped = unused_expensive_steps(workflow, checks)
    nodes = {n["id"]: n for n in workflow["nodes"]}
    ids = order(workflow)
    folders = {i: run_dir / f"{n + 1:02d}_{re.sub(r'[^A-Za-z0-9_.-]+', '_', i)}" for n, i in enumerate(ids)}
    state = {"status": "running", "folder": str(run_dir), "inputs": str(supplied), "order": ids, "preflight": checks,
             "steps": {i: {"state": "waiting", "detail": "", "folder": str(folders[i]), "command": "",
                           "wiring": [], "files": [], "log": "", "seconds": None} for i in ids}}
    programs = {name: p["path"] for name, p in tools.get("programs", {}).items() if p.get("path")}
    env = {**os.environ, "PYTHONIOENCODING": "utf-8", "MPLBACKEND": "Agg",
           **{f"MSFLOW_TOOL_{name.upper()}": path for name, path in programs.items()},
           **{f"MSFLOW_{key.upper()}": str(value) for key, value in (tools.get("settings") or {}).items()}}

    def tell(step_id: str | None = None, **fields) -> None:
        if step_id:
            state["steps"][step_id].update(fields)
        if on_change:
            on_change(state)

    def rel(path: Path) -> str:
        return path.relative_to(run_dir).as_posix()

    def sentences(parts) -> str:
        return ". ".join(str(p).strip().rstrip(".") for p in parts if str(p).strip()) + "."

    def reach(step_id: str, ahead: bool) -> list[str]:
        """Every step after (or before) this one, in run order."""
        a, b = ("source", "target") if ahead else ("target", "source")
        found, todo = set(), [step_id]
        while todo:
            here = todo.pop()
            for e in workflow["edges"]:
                if e[a] == here and e[b] in nodes and e[b] not in found:
                    found.add(e[b])
                    todo.append(e[b])
        return [i for i in ids if i in found]

    tell()
    for step_id in ids:
        node, folder = nodes[step_id], folders[step_id]
        skill = skills.get(node.get("skill"))
        parents = [e["source"] for e in workflow["edges"] if e["target"] == step_id and e["source"] in nodes]
        if stop.is_set():
            tell(step_id, state="stopped", detail="The run was stopped before this step.")
            continue
        if step_id in skipped:
            causes = [f"“{i}” cannot run: {sentences(checks[i]['errors'])}"
                      for i in reach(step_id, ahead=True) if checks[i]["errors"]]
            tell(step_id, state="blocked", detail="Not run, to save the download and search time: every result this "
                 "step leads to is blocked before the run starts, so its output would not be used. "
                 + " ".join(causes) + " Fix that and run again; this step then runs.")
            continue
        if checks[step_id]["errors"]:
            status = "blocked" if parents or node.get("sample_block") else "failed"
            tell(step_id, state=status, detail="Blocked by the check before the run: " + sentences(checks[step_id]["errors"]))
            continue
        unfinished = [p for p in parents if state["steps"][p]["state"] not in ("done", "supplied")]
        if unfinished:
            roots = [i for i in reach(step_id, ahead=False) if state["steps"][i]["state"] in ("failed", "cannot_run")
                     or (state["steps"][i]["state"] == "blocked" and checks[i]["errors"])]
            first = f" The first problem is at “{roots[0]}”: {state['steps'][roots[0]]['detail']}" if roots else ""
            tell(step_id, state="blocked", detail=f"Not run, because {', '.join(unfinished)} did not finish.{first}")
            continue
        folder.mkdir(parents=True, exist_ok=True)
        script = script_for(Path(skills_dir) / skill.name) if skill and skill.runnable else None
        if not script:
            there = _files(folder)
            if there:
                tell(step_id, state="supplied", files=[rel(p) for p in there],
                     detail=f"Not run. Using the {len(there)} file{'' if len(there) == 1 else 's'} already in its folder.")
            else:
                why = "there is no such skill" if not skill else (skill.why_not_runnable or "its script could not be read")
                tell(step_id, state="cannot_run",
                     detail=f"Cannot run yet: {why}. To carry on from here, put its output files in {folder}.")
            continue

        fed = [(skills.get(nodes[p].get("skill")), run_dir / f) for p in parents for f in state["steps"][p]["files"]]
        if not parents:
            fed = [(None, p) for p in _files(supplied)]
        cmd, notes, problem = command(node, skill, script, folder, fed, programs.get("python") or "python")
        if not cmd:
            hint = f" Put the file in {supplied} and run again." if not parents else ""
            tell(step_id, state="blocked" if parents else "failed", wiring=notes, detail=problem + hint)
            continue
        text = subprocess.list2cmdline(cmd)
        if parents and skill.name in ("pathway-enrichment", "gsea"):
            fed.extend((None, p) for p in _files(supplied) if p.name in {"author_genes.csv", "gene_sets.gmt"})
        # A step that finished earlier with this command and these input files is not run again:
        # a run started again after a failure (a download that dropped, say) carries on from there.
        stamp = {"command": text, "inputs": sorted([rel(p), p.stat().st_size, p.stat().st_mtime_ns]
                                                   for _, p in fed if p.is_file() and not _left_later(run_dir, p))}
        there = _files(folder)
        if there and _earlier(folder) == stamp:
            log = (folder / LOG).read_text(encoding="utf-8", errors="replace") if (folder / LOG).is_file() else ""
            tell(step_id, state="done", command=text, wiring=notes, files=[rel(p) for p in there],
                 log="\n".join(log.splitlines()[-LOG_LINES:]),
                 detail="Not run again: it finished earlier with the same command and the same input files.")
            continue
        (folder / DONE).unlink(missing_ok=True)
        (folder / COMMAND).write_text(text + "\n", encoding="utf-8")
        tell(step_id, state="running", command=text, wiring=notes, detail="Running")
        started = time.time()
        with open(folder / LOG, "w", encoding="utf-8", errors="replace") as log:
            try:
                proc = subprocess.Popen(cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
            except OSError as e:
                tell(step_id, state="failed", detail=f"Could not start it: {e}")
                continue
            late = False
            while proc.poll() is None:
                late = bool(timeout) and time.time() - started > timeout
                if stop.is_set() or late:
                    proc.kill()
                    proc.wait()
                    break
                time.sleep(0.2)
        seconds = round(time.time() - started, 1)
        tail = "\n".join((folder / LOG).read_text(encoding="utf-8", errors="replace").splitlines()[-LOG_LINES:])
        wrote = [rel(p) for p in _files(folder)]
        if stop.is_set():
            tell(step_id, state="stopped", seconds=seconds, log=tail, files=wrote, detail="Stopped while it was running.")
        elif proc.returncode != 0:
            last = next((line.strip() for line in reversed(tail.splitlines()) if line.strip()), "no message")
            reason = "It ran past the time limit and was stopped." if late else f"The script failed: {last}"
            tell(step_id, state="failed", seconds=seconds, log=tail, files=wrote, detail=reason[:300])
        elif not wrote:
            tell(step_id, state="failed", seconds=seconds, log=tail, detail="The script finished but wrote no files.")
        else:
            (folder / DONE).write_text(json.dumps(stamp), encoding="utf-8")
            tell(step_id, state="done", seconds=seconds, log=tail, files=wrote,
                 detail=f"Wrote {len(wrote)} file{'' if len(wrote) == 1 else 's'} in {seconds:g} s")

    states = {s["state"] for s in state["steps"].values()}
    state["status"] = "stopped" if stop.is_set() else "done" if states <= {"done", "supplied"} else "failed"
    tell()
    return state


def main() -> None:
    """python -m msflow.execute workflow.json run_folder"""
    import argparse
    import json

    from . import config, skills as skill_files

    parser = argparse.ArgumentParser(description="Run a workflow graph saved as JSON")
    parser.add_argument("workflow", type=Path)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    workflow = json.loads(args.workflow.read_text(encoding="utf-8"))
    final = run(workflow, skill_files.load(config.skills_dir()), config.skills_dir(), args.run_dir, config.tools())
    for step_id in final["order"]:
        step = final["steps"][step_id]
        print(f"{step['state']:<11}{step_id}: {step['detail']}")
        for note in step["wiring"]:
            print(f"{'':<11}  {note}")
    print("Run", final["status"])


if __name__ == "__main__":
    main()
