"""The skills a workflow can be built from: one folder per skill under skills/.

Only the block at the top of each SKILL.md is read here (name, description, inputs,
outputs, parameters). That block is what the DAG model is shown and what its tool
calls are checked against.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import yaml

_PLACEHOLDER = re.compile(r"placeholder implementation|this is a placeholder", re.I)


@dataclass
class Parameter:
    name: str
    type: str = "string"
    description: str = ""
    required: bool = False
    values: list[str] | None = None  # for enums
    default: str | None = None


@dataclass
class Skill:
    name: str
    description: str
    inputs: list[str] = field(default_factory=list)
    outputs: list[str] = field(default_factory=list)
    parameters: list[Parameter] = field(default_factory=list)
    runnable: bool = False
    why_not_runnable: str = ""

    def parameter(self, name: str) -> Parameter | None:
        return next((p for p in self.parameters if p.name == name), None)


def _runnable(folder: Path) -> tuple[bool, str]:
    scripts = [p for p in (folder / "scripts").glob("*.py")] if (folder / "scripts").is_dir() else []
    if not scripts:
        return False, "no script yet"
    if any(_PLACEHOLDER.search(p.read_text(encoding="utf-8", errors="replace")) for p in scripts):
        return False, "the script is a placeholder that writes fake output"
    return True, ""


def _parse(path: Path) -> Skill | None:
    parts = path.read_text(encoding="utf-8").split("---", 2)
    if len(parts) < 3:
        return None
    data = yaml.safe_load(parts[1]) or {}
    # A step takes files in or puts files out; a folder with neither is shared helper code.
    if not data.get("name") or not (data.get("inputs") or data.get("outputs")):
        return None
    parameters = [
        Parameter(
            name=p["name"], type=p.get("type") or "string",
            description=" ".join(str(p.get("description") or "").split()),
            required=bool(p.get("required")),
            values=[str(v) for v in p["values"]] if p.get("values") else None,
            default=None if p.get("default") is None else str(p["default"]),
        )
        for p in data.get("parameters") or []
    ]
    runnable, why = _runnable(path.parent)
    return Skill(
        name=data["name"], description=" ".join(str(data.get("description") or "").split()),
        inputs=list(data.get("inputs") or []), outputs=list(data.get("outputs") or []),
        parameters=parameters, runnable=runnable, why_not_runnable=why,
    )


def load(skills_dir: Path) -> dict[str, Skill]:
    """Every skill under `skills_dir`, by name. Folders without a usable SKILL.md are skipped."""
    found = {}
    for path in sorted(Path(skills_dir).glob("*/SKILL.md")):
        skill = _parse(path)
        if skill:
            found[skill.name] = skill
    return found


def _first_sentence(text: str) -> str:
    return re.split(r"(?<=[.!?])\s", text, maxsplit=1)[0]


def describe(skills: dict[str, Skill], brief: set[str] | frozenset = frozenset()) -> str:
    """The skills as text for the model's instructions.

    Kept short, because a small local model has a small context: required parameters are
    described in full, optional ones only by name and type (add_node names the allowed
    values when a call gets one wrong). The skills named in `brief` get one line each, name
    and first sentence: there are too many skills to describe every one in full.
    """
    lines = []
    for s in skills.values():
        if s.name in brief:
            continue
        lines.append(f"## {s.name}" + ("" if s.runnable else f"  (NOT RUNNABLE YET: {s.why_not_runnable})"))
        lines.append(s.description)
        lines.append(f"reads: {', '.join(s.inputs) or 'nothing'} | writes: {', '.join(s.outputs) or 'nothing'}")
        optional = []
        for p in s.parameters:
            kind = f"one of {'/'.join(p.values)}" if p.values else p.type
            if p.required:
                lines.append(f"  - {p.name} ({kind}, REQUIRED): {_first_sentence(p.description)}")
            else:
                optional.append(f"{p.name} ({kind})")
        if optional:
            lines.append("  optional: " + ", ".join(optional))
        lines.append("")
    short = [s for s in skills.values() if s.name in brief]
    if short:
        lines.append("## Other skills (one line each; use one only when the paper calls for it)")
        lines += [f"- {s.name}{'' if s.runnable else ' (NOT RUNNABLE YET)'}: {_first_sentence(s.description)[:200]}" for s in short]
        lines.append("")
    return "\n".join(lines)
