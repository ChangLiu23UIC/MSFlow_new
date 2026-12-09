#!/usr/bin/env python3
"""Evaluate extract.py output against REVIEWED text labels.

Truth comes from the human review (the annotation app's records: a
downloaded annotations_batch1.json, or a directory of exported documents),
interpreted per field:
    confirm / edit   -> reported, with the reviewer's value
    not_reported     -> the protocol does not report the field
    multiple         -> several scoped settings (scored separately)
    trust            -> where SDRF and the protocol disagree, the reviewer's verdict
                        (text / sdrf / api / neither); reported in section 5
    unsure / absent  -> excluded
--provisional instead uses the unreviewed candidate labels (reported /
not_reported / multiple_settings; needs_review excluded) and says so on
every line of the report: those numbers are not accuracy.

Reported separately:
  1. EXTRACTION (text): for fields the reviewer says are reported:
     coverage (the extractor gave a value) and accuracy (value correct);
     for fields reviewed as not reported: false-extraction rate.
  2. COMPLETION (fallback) for fields reviewed as not reported: where the
     effective value came from (API / SDRF / default) and, for API / default
     values, their AGREEMENT with SDRF where SDRF has a value. Agreement is not accuracy: SDRF is an
     annotation, not ground truth, and DDA/LFQ defaults agreeing with SDRF
     does not show the gap was filled correctly.
  3. SDRF AGREEMENT of extracted values (both present).
  4. Breakdown of extraction accuracy by experimental category.
fdr is not scored: extract.py always sets it to 1% (extract.FIXED).

    python evaluate.py --pred runs/granite-text/test_extract.jsonl --reviewed annotations_batch1.json
    python evaluate.py --pred runs/granite-text/test_extract.jsonl --provisional
"""
import argparse
import collections
import json
import sys
from pathlib import Path

ROOT = Path(__file__).parent
sys.path.insert(0, str(ROOT))
from build_labels import search_mode  # noqa: E402
from text_labels import FIELDS, same  # noqa: E402
from extract import FIXED  # noqa: E402

FIELDS = [f for f in FIELDS if f not in FIXED]  # fdr is always 1%, not extracted: not scored
from train_lora import canon_mods  # noqa: E402

REVIEW_SET = ROOT / "data" / "review" / "batch1" / "review_batch1.jsonl"


def load_reviewed(path):
    """{accession: {field: annotation}} from the app's records."""
    p = Path(path)
    docs = []
    if p.is_dir():
        for f in p.rglob("*.json"):
            d = json.loads(f.read_text(encoding="utf-8"))
            docs.append(d.get("data", d) if isinstance(d, dict) else d)
    else:
        d = json.loads(p.read_text(encoding="utf-8"))
        docs = d if isinstance(d, list) else d.get("documents", [d])
    return {d["accession"]: d.get("fields", {}) for d in docs if isinstance(d, dict) and "accession" in d}


def truth_from_review(fa):
    d = (fa or {}).get("d")
    if d == "edit" and fa.get("trust") in ("sdrf", "api") and not fa.get("ev"):
        return "filled", fa.get("v")  # reviewer took the SDRF / API value; no protocol text states it
    if d in ("confirm", "edit"):
        return "reported", fa.get("v")
    if d == "not_reported":
        return "not_reported", None
    if d == "multiple":
        return "multiple", [m.get("v") for m in fa.get("m", [])]
    return None, None


def truth_from_candidates(x):
    if x["status"] == "reported":
        return "reported", x["extracted_value"]
    if x["status"] == "not_reported":
        return "not_reported", None
    if x["status"] == "multiple_settings":
        return "multiple", [c["value"] for c in x["candidates"]]
    return None, None


def pred_field(params, f):
    """(extracted value, effective value, main source) of one label field
    from an extract.py record (missed_cleavages / max_variable_mods live
    inside enzyme / modifications)."""
    host = {"missed_cleavages": "enzyme", "max_variable_mods": "modifications"}.get(f, f)
    x = params.get(host) or {}
    ext, eff, src = x.get("extracted_value"), x.get("effective_value") or {}, x.get("source") or {}
    if f in ("missed_cleavages", "max_variable_mods"):
        return (ext or {}).get(f), eff.get(f), src.get(f)
    if f == "enzyme":
        return ({"name": ext["name"]} if ext and ext.get("name") else None), {"name": eff.get("name")}, src.get("name")
    if f == "modifications" and ext is not None and not (ext.get("fixed") or ext.get("variable")):
        ext = None
    main = next(iter(src.values()), None) if src else None
    return ext, eff, main


def match(f, truth, pred):
    if pred is None or truth is None:
        return False
    if f in ("missed_cleavages", "max_variable_mods"):
        return int(truth) == int(pred)
    if f == "fdr":
        keys = [k for k in ("psm", "peptide", "protein") if truth.get(k) is not None]
        return bool(keys) and all(pred.get(k) is not None and abs(float(pred[k]) - float(truth[k])) < 1e-9 for k in keys)
    if f == "peptide_length":
        return all(truth.get(k) == pred.get(k) for k in ("min", "max") if truth.get(k) is not None)
    if f == "acquisition_method":  # search mode: PRM / SRM count as DDA
        return isinstance(truth, dict) and isinstance(pred, dict) and \
            search_mode(truth.get("value")) == search_mode(pred.get("value"))
    try:
        return same(f, truth, pred)
    except (KeyError, TypeError, ValueError, AttributeError):
        return False


def mods_any_type(truth, pred):
    if not truth or not pred:
        return False
    pool = lambda d: canon_mods((d.get("fixed") or []) + (d.get("variable") or []))
    return pool(truth) == pool(pred)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pred", required=True, help="extract.py output (JSONL)")
    ap.add_argument("--reviewed", help="annotation app export (JSON file or directory of documents)")
    ap.add_argument("--provisional", action="store_true", help="use unreviewed candidate labels (not accuracy)")
    ap.add_argument("--review-set", default=str(REVIEW_SET))
    ap.add_argument("--json", help="also write the metrics as JSON here")
    args = ap.parse_args()
    if not args.reviewed and not args.provisional:
        ap.error("give --reviewed (annotation export) or --provisional")

    rset = {json.loads(l)["accession"]: json.loads(l) for l in open(args.review_set, encoding="utf-8")}
    preds = {}
    for line in open(args.pred, encoding="utf-8"):
        r = json.loads(line)
        if r["accession"] in rset:
            preds[r["accession"]] = r
    reviewed = load_reviewed(args.reviewed) if args.reviewed else {}
    tag = "PROVISIONAL (unreviewed candidates — not accuracy)" if args.provisional else "reviewed labels"

    ext = collections.defaultdict(collections.Counter)   # field -> counts
    fb = collections.defaultdict(collections.Counter)    # field -> fallback counts
    agree = collections.defaultdict(collections.Counter)  # field -> sdrf agreement of extracted values
    cat = collections.defaultdict(collections.Counter)    # (category, value) -> extraction counts
    trust = collections.defaultdict(collections.Counter)  # field -> reviewer's protocol-vs-SDRF adjudication
    n_proj = 0
    for acc, rec in rset.items():
        if acc not in preds or (not args.provisional and acc not in reviewed):
            continue
        n_proj += 1
        params = preds[acc]["parameters"]
        cats = rec["categories"]
        for f in FIELDS:
            if f not in rec["fields"]:  # review set built before the field existed (species)
                continue
            x = rec["fields"][f]
            status, tv = truth_from_candidates(x) if args.provisional else truth_from_review(reviewed[acc].get(f))
            if not args.provisional and (reviewed[acc].get(f) or {}).get("trust"):
                trust[f][reviewed[acc][f]["trust"]] += 1
            if status is None:
                ext[f]["excluded"] += 1
                continue
            pe, eff, src = pred_field(params, f)
            sd = x.get("sdrf_value")
            if status == "reported":
                c = ext[f]
                c["reported"] += 1
                c["covered"] += pe is not None
                ok = match(f, tv, pe)
                c["correct"] += ok
                if f == "modifications":
                    c["correct_any_type"] += mods_any_type(tv, pe)
                for key, val in (("acquisition", cats["acquisition_text"] if cats["acquisition_text"] in ("DDA", "DIA", "PRM", "SRM") else cats["acquisition_api"]),
                                 ("label", cats["label_text"] if cats["label_text"] in ("TMT", "iTRAQ", "SILAC", "Dimethyl", "LFQ") else cats["label_api"]),
                                 ("instrument", cats["instrument"])) + tuple(("enrichment", e) for e in cats["enrichment"]) + \
                        tuple(("software", s) for s in cats["software"]):
                    cat[(key, val)]["n"] += 1
                    cat[(key, val)]["correct"] += ok
                if pe is not None and sd:
                    agree[f]["both"] += 1
                    agree[f]["agree"] += any(match(f, s, pe) for s in sd)
            elif status in ("not_reported", "filled"):
                c = ext[f]
                c["not_reported"] += 1
                c["false_extraction"] += pe is not None
                b = fb[f]
                b["n"] += 1
                b["source:" + str(src)] += 1
                if status == "filled":  # the reviewer's fallback value is the target of the completion
                    b["filled"] += 1
                    b["filled_correct"] += match(f, tv, eff)
                if sd and src != "sdrf":  # an SDRF-filled value agrees with the SDRF trivially
                    b["sdrf_present"] += 1
                    b["sdrf_agrees"] += any(match(f, s, eff) for s in sd)
            else:  # multiple
                c = ext[f]
                c["multiple"] += 1
                c["multiple_pred_matches_a_scope"] += any(match(f, v, pe) for v in (tv or []))

    pr = lambda a, b: f"{a}/{b} ({a / b:.0%})" if b else "—"
    print(f"== Evaluation on {n_proj} review-set projects — {tag}\n")
    print("1. EXTRACTION from protocol text")
    print(f"   {'field':20s} {'reported':>8s} {'coverage':>14s} {'accuracy':>14s} {'acc|covered':>14s} {'not rep.':>8s} {'false extr.':>14s} {'multiple':>8s} {'excluded':>8s}")
    for f in FIELDS:
        c = ext[f]
        acc_txt = pr(c["correct"], c["reported"])
        if f == "modifications" and c["reported"]:
            acc_txt += f" [{c['correct_any_type'] / c['reported']:.0%} any-type]"
        print(f"   {f:20s} {c['reported']:8d} {pr(c['covered'], c['reported']):>14s} {acc_txt:>14s} "
              f"{pr(c['correct'], c['covered']):>14s} {c['not_reported']:8d} {pr(c['false_extraction'], c['not_reported']):>14s} "
              f"{c['multiple']:8d} {c['excluded']:8d}")
    tot = collections.Counter()
    for c in ext.values():
        tot.update(c)
    print(f"   {'ALL':20s} {tot['reported']:8d} {pr(tot['covered'], tot['reported']):>14s} {pr(tot['correct'], tot['reported']):>14s} "
          f"{pr(tot['correct'], tot['covered']):>14s} {tot['not_reported']:8d} {pr(tot['false_extraction'], tot['not_reported']):>14s}")
    print("\n2. COMPLETION for fields NOT reported in the protocol (fallback; SDRF agreement is not accuracy)")
    print(f"   {'field':20s} {'n':>5s} {'from API':>9s} {'from SDRF':>9s} {'default':>8s} "
          f"{'SDRF agreement of API/default values':>38s} {'matches reviewer fill':>22s}")
    for f in FIELDS:
        b = fb[f]
        if not b["n"]:
            continue
        print(f"   {f:20s} {b['n']:5d} {b['source:api']:9d} {b['source:sdrf']:9d} {b['source:default']:8d} "
              f"{pr(b['sdrf_agrees'], b['sdrf_present']):>38s} {pr(b['filled_correct'], b['filled']):>22s}")
    print("\n3. SDRF AGREEMENT of extracted values (both present; agreement, not accuracy)")
    for f in FIELDS:
        if agree[f]["both"]:
            print(f"   {f:20s} {pr(agree[f]['agree'], agree[f]['both'])}")
    print("\n4. EXTRACTION ACCURACY by experimental category (fields reported in the text, pooled)")
    for key in ("acquisition", "label", "enrichment", "software", "instrument"):
        rows = sorted(((v, c) for (k, v), c in cat.items() if k == key), key=lambda t: -t[1]["n"])
        print(f"   {key}: " + "; ".join(f"{v} {pr(c['correct'], c['n'])}" for v, c in rows if c["n"]))
    if any(trust.values()):
        print("\n5. REVIEWER ADJUDICATION where SDRF / API and the protocol disagree (which source was right)")
        print(f"   {'field':20s} {'protocol text':>14s} {'SDRF':>6s} {'API':>5s} {'neither':>8s}")
        for f in FIELDS:
            t = trust[f]
            if sum(t.values()):
                print(f"   {f:20s} {t['text']:14d} {t['sdrf']:6d} {t['api']:5d} {t['neither']:8d}")
    if args.provisional:
        print("\n   NOTE: candidate labels are provisional; these numbers only show the report format and the agreement "
              "between the extractor and the rule-based proposals.")
    if args.json:
        Path(args.json).write_text(json.dumps({"labels": tag, "projects": n_proj, "extraction": ext, "completion": fb,
                                               "sdrf_agreement": agree, "trust": trust,
                                               "by_category": {f"{k}={v}": c for (k, v), c in cat.items()}},
                                              indent=1, default=dict), encoding="utf-8")


if __name__ == "__main__":
    main()
