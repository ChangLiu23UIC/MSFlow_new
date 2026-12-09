"""The slot registry — the contract that makes the spec model-robust.

Every field declares which evidence TIERS may fill it, per mode, most trusted first.
Read this table top to bottom and you can see exactly how little is left to a model.

Tiers:
  const     fixed by the schema
  input     supplied by the caller (paths, DOI, the user's stated intent)
  crossref  bibliographic data by DOI
  pdf       MinerU's typed blocks (title = text_level 1, sections = text_level 2)
  sdrf      parsed from the SDRF / sample sheet
  manifest  inferred from uploaded filenames (de-novo only)
  pride     PRIDE / ProteomeXchange API
  regex     pattern match over PDF text (reproduce only)
  derived   computed from other resolved slots
  extract   the model — retrieved window, typed answer, abstainable
"""

from __future__ import annotations

from dataclasses import dataclass

MODES = ("reproduce", "de_novo")


@dataclass(frozen=True)
class Slot:
    path: str
    tiers: dict[str, tuple[str, ...]]
    note: str = ""


def _s(path, reproduce, de_novo, note=""):
    return Slot(path=path, tiers={"reproduce": reproduce, "de_novo": de_novo}, note=note)


SLOTS: list[Slot] = [
    _s("meta.title", ("crossref", "pdf", "input"), ("input",),
       "reproduce: Crossref first, else the PDF's text_level-1 heading"),
    _s("meta.source.doi", ("input", "regex"), ("input",)),
    _s("meta.source.repository.accession", ("regex",), ("input",)),

    _s("objective.question", ("extract",), ("input",),
       "de_novo STATES the objective — strictly more reliable than extracting it"),

    _s("inputs.raw_data.files", ("sdrf", "pride"), ("manifest", "input")),
    _s("inputs.raw_data.format", ("sdrf", "pride"), ("manifest",)),
    _s("inputs.fasta.organism", ("sdrf", "extract"), ("input", "extract")),

    _s("experimental_design.quant_strategy", ("sdrf", "regex", "extract"),
       ("sdrf", "manifest", "extract")),
    _s("experimental_design.acquisition", ("sdrf", "regex", "extract"),
       ("sdrf", "input", "extract")),
    _s("experimental_design.instrument", ("sdrf", "extract"), ("sdrf", "input")),
    _s("experimental_design.groups", ("sdrf", "derived"), ("sdrf", "manifest", "derived")),
    _s("experimental_design.comparisons", ("derived",), ("derived",)),

    _s("analysis_plan.steps", ("extract",), ("extract",),
       "both modes choose from the closed analysis vocabulary"),

    _s("verification.claims", ("extract",), ("const",),
       "de_novo has no paper to verify against — const null"),
]
