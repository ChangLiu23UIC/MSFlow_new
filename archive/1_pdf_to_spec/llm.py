"""Minimal client for an OpenAI-compatible /v1 chat API.

Written for a local llama.cpp server; a hosted endpoint such as OpenRouter works the
same way once MSFLOW_LLM_API_KEY is set.

Used only for the residual, model-dependent fields (objective question, reported
claims). Everything structural is deterministic, so a small local model is enough —
and if the server is down or slow, generation still succeeds with these fields blank.
"""

from __future__ import annotations

import json
import logging
import os
import re

import requests

DEFAULT_BASE = "http://localhost:8080/v1"

# Output tokens a reasoning model may spend thinking before its answer. The free
# OpenRouter models probed used 700-1200 on a one-paragraph question and more than
# 2000 on a 4500-character paper excerpt; a cap is a cap, not a cost, so a model that
# does not reason is unaffected.
REASONING_ALLOWANCE = 8000

# Characters of paper a section-reading prompt (methods, results) is given: ~3k tokens.
# The caller cuts a longer section to its proteomics paragraphs first (spec_gen.
# focus_proteomics), so this is a ceiling, not the usual size. Abstract-level prompts
# (question, summary) keep their own, smaller caps.
SECTION_CHARS = 12000

logger = logging.getLogger(__name__)


def _auth_headers() -> dict[str, str]:
    """Bearer auth for a hosted endpoint (OpenRouter and the like).

    Read at call time, not import time, so a host that loads its .env after importing
    this module still gets the key. A local llama.cpp server takes no credentials:
    with nothing set, no header is sent.
    """
    key = (os.getenv("MSFLOW_LLM_API_KEY") or "").strip()
    return {"Authorization": f"Bearer {key}"} if key else {}


def list_models(base_url: str = DEFAULT_BASE, timeout: float = 8.0) -> list[str]:
    """Model ids the server exposes (llama.cpp usually serves one)."""
    try:
        r = requests.get(f"{base_url.rstrip('/')}/models", timeout=timeout)
        r.raise_for_status()
        data = r.json().get("data", [])
        return [m["id"] for m in data if isinstance(m, dict) and m.get("id")]
    except Exception:
        return []


def chat(base_url: str, model: str, system: str, user: str,
         max_tokens: int = 120, temperature: float = 0.2, timeout: float = 120.0) -> str | None:
    """One chat completion. Returns stripped text, or None on failure.

    `max_tokens` is the cap on the ANSWER. A reasoning model thinks before it answers
    and that thinking counts against the same limit, so the request allows
    REASONING_ALLOWANCE on top — otherwise the model stops mid-thought and the answer
    never comes (every free OpenRouter model probed did exactly that at 80 tokens). How
    long a model thinks varies run to run, so an answer cut off by the limit is asked
    for once more with twice the room.
    """
    if not base_url or not model:
        return None
    try:
        allowance = REASONING_ALLOWANCE
        for attempt in (1, 2):
            body = {
                "model": model,
                "temperature": temperature,
                "max_tokens": max_tokens + allowance,
                "messages": [{"role": "system", "content": system},
                             {"role": "user", "content": user}],
            }
            r = requests.post(f"{base_url.rstrip('/')}/chat/completions", json=body,
                              headers=_auth_headers(), timeout=timeout)
            r.raise_for_status()
            choice = r.json()["choices"][0]
            content = choice.get("message", {}).get("content")
            if content:
                break
            # Reasoning ate the whole budget, or the model simply said nothing.
            cut_off = choice.get("finish_reason") == "length"
            logger.warning("LLM call to %s (model %s) returned no answer "
                           "(finish_reason=%s, reasoning=%s)%s", base_url, model,
                           choice.get("finish_reason"),
                           "yes" if choice.get("message", {}).get("reasoning") else "no",
                           " — retrying with a bigger budget" if cut_off and attempt == 1 else "")
            if not cut_off:
                return None
            allowance *= 2
        else:
            return None
        # strip any leaked <think>…</think> / reasoning channel a small model may emit
        text = re.sub(r"<think>.*?</think>", "", content, flags=re.DOTALL | re.IGNORECASE).strip()
        return text or None
    except requests.HTTPError as exc:
        # The caller still gets None (the field stays blank), but a rejected key or an
        # unknown model must be visible — otherwise it looks like an empty paper.
        resp = exc.response
        logger.warning("LLM call to %s (model %s) failed: HTTP %s %s", base_url, model,
                       getattr(resp, "status_code", "?"),
                       (getattr(resp, "text", "") or "")[:200])
        return None
    except Exception as exc:
        logger.warning("LLM call to %s (model %s) failed: %s: %s", base_url, model,
                       type(exc).__name__, exc)
        return None


def extract_objective(base_url, model, abstract: str) -> str | None:
    sys = ("You read a scientific paper abstract and state its central question in ONE "
           "sentence. Reply with only the sentence, no preamble.")
    return chat(base_url, model, sys, f"ABSTRACT:\n{abstract[:3000]}\n\nThe central scientific question is:")


_METHOD_KEYS = ["instrument", "search_engine", "acquisition", "quant_strategy",
                "enzyme", "fixed_mods", "variable_mods", "fdr", "precursor_tolerance",
                "fragment_tolerance", "missed_cleavages", "fractionation", "quant_method"]


def extract_methods(base_url, model, methods: str) -> dict:
    """The agent reads the methods and returns ALL stated MS parameters as one JSON dict.
    This is the PRIMARY source for these fields (no regex tables) — it names any instrument
    or software, not a fixed list. Returns {} on failure."""
    if not base_url or not model or not methods:
        return {}
    sys = ("Extract mass-spec proteomics method parameters from the paper text as a JSON object "
           f"with keys: {', '.join(_METHOD_KEYS)}. Use null for anything not stated. "
           "instrument = the mass spectrometer model (e.g. 'Orbitrap Exploris 480', 'timsTOF Pro'). "
           "search_engine = the search / quantification software (e.g. MaxQuant, FragPipe, "
           "Spectronaut, DIA-NN, PEAKS, Proteome Discoverer). acquisition is one of 'DDA', 'DIA', "
           "'PRM'. quant_strategy is one of 'LFQ', 'TMT', 'iTRAQ', 'SILAC'. fixed_mods/variable_mods "
           "are lists of modification names. Output ONLY the JSON object, nothing else.")
    out = chat(base_url, model, sys, f"METHODS:\n{methods[:SECTION_CHARS]}\n\nJSON:", max_tokens=360)
    if not out:
        return {}
    t = out.strip()
    if "```" in t:
        t = re.sub(r"^```[a-zA-Z]*\n?|\n?```$", "", t.strip()).strip()
    try:
        d = json.loads(t)
    except Exception:
        s = t.find("{")
        try:
            d = json.loads(t[s:t.rfind("}") + 1]) if s >= 0 else {}
        except Exception:
            return {}
    return d if isinstance(d, dict) else {}


def interpret(base_url, model, methods: str, what: str, options=None) -> str | None:
    """One short factual answer about the methods section — used ONLY as a fallback
    when the deterministic extractor couldn't find a field."""
    opt = (f" Answer with exactly one of: {', '.join(options)}, or NONE."
           if options else " Answer with just the value (a few words), or NONE.")
    sys = f"You read a proteomics methods section and report ONE fact: {what}.{opt} Nothing else."
    out = chat(base_url, model, sys, f"METHODS:\n{methods[:SECTION_CHARS]}\n\n{what}:")
    if not out or out.strip().upper().startswith("NONE") or len(out) > 60:
        return None
    val = out.strip().strip(".")
    if options:  # constrain to the allowed set
        for o in options:
            if o.lower() in val.lower():
                return o
        return None
    return val


def summarize(base_url, model, abstract: str) -> str | None:
    sys = ("Summarize this study in ONE sentence: what was compared and the main finding. "
           "Reply with the sentence only.")
    return chat(base_url, model, sys, f"ABSTRACT:\n{abstract[:3000]}\n\nSummary:")


def classify_experiment(base_url, model, text: str) -> str | None:
    """Confirm/override the keyword-based experiment type. 'other' catches papers where
    proteomics is only a minor tool (drug/peptide characterization), not a proteome study."""
    types = ["discovery", "ap_ms", "targeted", "benchmark", "other"]
    sys = ("Classify the MS proteomics experiment in this paper as ONE word: "
           "discovery (global DDA/DIA differential expression of a proteome), "
           "ap_ms (affinity-purification / IP / pull-down interactome), "
           "targeted (PRM/SRM targeted quantification), "
           "benchmark (spike-in or software benchmark), or "
           "other (proteomics is only a minor measurement tool — e.g. drug-delivery, "
           "peptide/protein characterization — NOT a proteome-wide study). "
           "Reply with exactly one of those words.")
    out = chat(base_url, model, sys, f"PAPER:\n{text[:SECTION_CHARS]}\n\nExperiment type:")
    if not out:
        return None
    o = out.strip().lower()
    return next((t for t in types if t in o), None)


def extract_organism(base_url, model, text: str) -> str | None:
    """The PRIMARY organism whose proteome was analyzed, as a Latin binomial. Overrides
    keyword detection when the paper studies a species not in the small keyword list (e.g.
    a bacterial pathogen) or when a host/spike-in mention would otherwise win."""
    sys = ("Name the PRIMARY organism whose proteins were analyzed in this proteomics study, "
           "as a Latin binomial (e.g. 'Mycobacterium tuberculosis', 'Homo sapiens'). This is "
           "the species the proteome belongs to — NOT a host, vector, or spike-in standard. "
           "Reply with only the binomial, or NONE if unclear.")
    out = chat(base_url, model, sys, f"PAPER:\n{text[:SECTION_CHARS]}\n\nPrimary organism:")
    if not out or out.strip().upper().startswith("NONE"):
        return None
    val = out.strip().strip(".")
    # accept only a plausible binomial: two-or-three Latinate words, or a known viral name
    if re.fullmatch(r"[A-Z][a-z]+(?:[\s-][A-Za-z0-9.]+){1,2}", val) and len(val) <= 48:
        return val
    return None


def extract_analyses(base_url, model, text: str, vocab: list[str],
                     definitions: dict[str, str] | None = None) -> list[str]:
    """All analyses the paper performs, chosen from the canonical vocabulary. Catches
    what keyword detection misses (the agent reads the methods/results and recognizes).

    `definitions` says what each name means. Without them a model maps the paper's
    words to the nearest-sounding name — 'differential abundance' became
    abundance_comparison (a per-protein box plot) instead of deg (the proteome-wide test)."""
    if definitions:
        listing = "\n".join(f"- {v}: {definitions.get(v, '')}".rstrip(": ") for v in vocab)
        sys = ("You read the Results and Methods of a proteomics paper and list EVERY data "
               "analysis it reports performing — in the text or in a figure caption. Choose "
               "only from these names:\n" + listing + "\nAn analysis counts only if the paper "
               "did it; do not add analyses that would merely be sensible. Reply as "
               "comma-separated names from the list, or NONE.")
    else:
        sys = ("You read a proteomics paper and list EVERY data analysis it performs, choosing "
               f"only from this list: {', '.join(vocab)}. Reply as comma-separated names from the "
               "list, or NONE. Include all that apply.")
    out = chat(base_url, model, sys, f"TEXT:\n{text[:SECTION_CHARS]}\n\nAnalyses performed:", max_tokens=80)
    if not out or out.strip().upper().startswith("NONE"):
        return []
    allowed = {v.lower(): v for v in vocab}
    found = []
    for tok in re.split(r"[,;\n]", out.lower()):
        tok = tok.strip().replace(" ", "_")
        if tok in allowed and allowed[tok] not in found:
            found.append(allowed[tok])
    return found


def extract_groups(base_url, model, text: str) -> list[str]:
    """The experimental groups/conditions the paper compares (e.g. 'WT, KO'). For
    paper-only specs: defines the design before we bind real files to it."""
    sys = ("List the experimental groups or conditions compared in the MASS SPECTROMETRY "
           "proteomics experiment of this paper — the samples whose proteomes were measured "
           "(e.g. 'WT, knockout' or 'control, treatment'). Ignore groups used only in other "
           "assays. Comma-separated short names, or NONE.")
    out = chat(base_url, model, sys, f"TEXT:\n{text[:SECTION_CHARS]}\n\nGroups compared:")
    if not out or out.strip().upper().startswith("NONE"):
        return []
    return [g.strip() for g in re.split(r"[,;]", out) if 1 < len(g.strip()) <= 30][:6]


def extract_claims(base_url, model, results_text: str) -> list[dict]:
    """Best-effort: a few reported gene/protein symbols said to change. Flagged for review."""
    sys = ("List up to 4 gene or protein symbols the text reports as significantly changed "
           "(up/down/enriched). Reply as comma-separated symbols only, or NONE.")
    out = chat(base_url, model, sys, f"TEXT:\n{results_text[:SECTION_CHARS]}\n\nSymbols:")
    if not out or out.strip().upper().startswith("NONE"):
        return []
    _junk = {"none", "na", "n/a", "null", "nan", "and", "the", "etc"}
    syms = [s.strip() for s in re.split(r"[,;\n]", out)
            if re.fullmatch(r"[A-Za-z0-9\-]{2,12}", s.strip())
            and s.strip().lower() not in _junk]
    return [{"id": f"c{i+1}", "assertion": f"{s} is significantly changed.",
             "type": "direction", "entity": s, "expect": "unknown",
             "source": "extracted — VERIFY", "verdict": None}
            for i, s in enumerate(syms[:4])]
