"""qvalue-correction: each correction against its definition written out, and pi0 on p-values whose pi0 is known."""

import importlib.util
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "qvalue-correction/scripts/qvalue_correction.py"


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(tmp_path, *more):
    return subprocess.run([sys.executable, str(SCRIPT), "--input", str(tmp_path / "r.csv"), "--output", str(tmp_path / "q.csv"), *more],
                          capture_output=True, text=True)


def bh(p):
    """Benjamini-Hochberg from its definition: the smallest p_(j) * m / j over j at or after the rank."""
    m, order = len(p), np.argsort(p)
    stepped = [min(p[order[j]] * m / (j + 1) for j in range(i, m)) for i in range(m)]
    out = np.empty(m)
    out[order] = np.minimum(stepped, 1)
    return out


def test_every_correction_follows_its_definition(tmp_path):
    # 20 tests, 6 of them with p >= 0.5: pi0 at lambda 0.5 is 6 / (20 * 0.5) = 0.6
    p = np.array([0.0001, 0.0004, 0.001, 0.002, 0.004, 0.008, 0.01, 0.02, 0.03, 0.04, 0.06, 0.1, 0.2, 0.3,
                  0.5, 0.6, 0.7, 0.8, 0.9, 0.99])
    shuffled = np.random.default_rng(0).permutation(p)
    frame = pd.DataFrame({"Protein": [f"P{i}" for i in range(20)] + ["P20"], "log2FC": 1.0, "pvalue": list(shuffled) + [np.nan]})
    frame.to_csv(tmp_path / "r.csv", index=False)
    done = run(tmp_path, "--methods", "storey,bh", "by", "bonferroni", "holm", "--pi0_method", "fixed", "--pi0_lambda", "0.5")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "pi0 = 0.6000" in done.stdout
    got = pd.read_csv(tmp_path / "q.csv")
    assert list(got.columns) == ["Protein", "log2FC", "pvalue", "q_value", "padj_bh", "padj_by", "padj_bonferroni", "padj_holm", "significant"]
    assert got.iloc[20][["q_value", "padj_bh", "padj_holm"]].isna().all() and not got["significant"][20]     # the row without a p-value stays
    got = got.iloc[:20]
    expected = bh(shuffled)
    assert np.allclose(got["padj_bh"], expected)
    assert np.allclose(got["q_value"], 0.6 * expected)
    assert np.allclose(got["padj_by"], np.minimum(expected * sum(1 / k for k in range(1, 21)), 1))
    assert np.allclose(got["padj_bonferroni"], np.minimum(shuffled * 20, 1))
    holm = np.maximum.accumulate(np.minimum(p * (20 - np.arange(20)), 1))                 # p is sorted
    assert np.allclose(got["padj_holm"].sort_values(), holm)
    assert list(got["significant"]) == list(0.6 * expected <= 0.05)
    assert np.isclose(got["q_value"][shuffled == 0.02].iloc[0], 0.6 * 0.02 * 20 / 8)       # the 8th smallest of 20


def test_pi0_is_found_where_it_is_known(tmp_path):
    correction = load()
    x = np.arange(0.05, 0.951, 0.05)
    assert np.isclose(correction.smooth_at_end(x, 0.9 - 0.2 * x), 0.9 - 0.2 * 0.95)       # a straight line is its own smooth
    rng = np.random.default_rng(1)
    p = np.concatenate([rng.uniform(0, 1, 8000), rng.beta(0.2, 20, 2000)])               # 80% true nulls
    assert abs(correction.estimate_pi0(p, "smoother", 0.5) - 0.8) < 0.04
    assert abs(correction.estimate_pi0(p, "bootstrap", 0.5) - 0.8) < 0.04
    assert abs(correction.estimate_pi0(p, "fixed", 0.5) - 0.8) < 0.04
    assert correction.estimate_pi0(rng.uniform(0, 1, 5000) ** 0.5, "fixed", 0.5) == 1.0   # never above 1

    frame = pd.DataFrame({"Gene": [f"G{i}" for i in range(4000)], "contrast": ["a-b", "c-b"] * 2000, "p_value": p[:4000]})
    frame.to_csv(tmp_path / "r.csv", index=False)
    done = run(tmp_path, "--group_column", "contrast", "--methods", "bh")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(tmp_path / "q.csv")
    first = got[got["contrast"] == "a-b"]
    order = np.argsort(first["p_value"].to_numpy())
    smallest = first.iloc[order[0]]
    assert np.isclose(smallest["padj_bh"], min(first["p_value"].to_numpy()[order] * 2000 / np.arange(1, 2001)))   # m is the group's 2000

    done = run(tmp_path)
    assert done.returncode == 0 and "Storey: pi0 = " in done.stdout and "by smoother" in done.stdout
    both = pd.read_csv(tmp_path / "q.csv")
    assert (both["q_value"] <= 1).all() and (both["q_value"] >= both["p_value"] * 0.5).all()


def test_a_missing_p_value_column_is_named_and_the_skill_is_wired(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2"], "score": [0.2, 0.4]}).to_csv(tmp_path / "r.csv", index=False)
    done = run(tmp_path)
    assert done.returncode != 0 and "no p-value column" in done.stderr and "Protein, score" in done.stderr
    done = run(tmp_path, "--p_column", "score", "--methods", "fdr")
    assert done.returncode != 0 and "unknown method(s) fdr" in done.stderr
    found = skills.load(SKILLS)
    assert found["qvalue-correction"].runnable
    script = execute.script_for(SKILLS / "qvalue-correction")
    assert all(script.flag(p.name) for p in found["qvalue-correction"].parameters)
