"""permutation-fdr-test: the t-test against scipy, the q-values against a count done the long way."""

import itertools
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "permutation-fdr-test/scripts/permutation_fdr_test.py")
G1, G2 = ["a1", "a2", "a3"], ["b1", "b2", "b3"]


def table(tmp_path, rows=40, changed=6, seed=3):
    rng = np.random.default_rng(seed)
    x = rng.normal(20, 0.4, (rows, 6))
    x[:changed, 3:] += 3
    x[10, 0] = np.nan
    frame = pd.DataFrame(x, columns=G1 + G2)
    frame.insert(0, "Protein", [f"P{i}" for i in range(rows)])
    frame.to_csv(tmp_path / "m.csv", index=False)
    return frame


def run(tmp_path, *more):
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "m.csv"), "--output_dir", str(tmp_path / "out"), *more],
                          capture_output=True, text=True)
    return done


def test_t_test_matches_scipy_and_q_values_match_a_count_over_every_relabelling(tmp_path):
    frame = table(tmp_path)
    done = run(tmp_path, "--group1_samples", *G1, "--group2_samples", "b1,b2,b3", "--s0", "0.1")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "18 (all) permutations" in done.stdout          # 20 ways to split 6 into 3 and 3, less the observed split and its mirror
    got = pd.read_csv(tmp_path / "out/permutation_fdr_results.csv").set_index("Protein").loc[frame["Protein"]]

    x = frame[G1 + G2].to_numpy()
    t, p = stats.ttest_ind(x[:, 3:], x[:, :3], axis=1, nan_policy="omit")
    assert np.allclose(got["t_statistic"], t) and np.allclose(got["pvalue"], p)
    assert np.allclose(got["log2FC"], np.nanmean(x[:, 3:], axis=1) - np.nanmean(x[:, :3], axis=1))
    assert np.allclose(got["neg_log10_p"], -np.log10(p))

    def d_of(columns):                                    # |difference| / (standard error + s0), standard error from scipy's t
        y = x[:, list(columns)]
        t = stats.ttest_ind(y[:, 3:], y[:, :3], axis=1, nan_policy="omit").statistic
        diff = np.nanmean(y[:, 3:], axis=1) - np.nanmean(y[:, :3], axis=1)
        d = np.abs(diff) / (diff / t + 0.1)
        return np.where((~np.isnan(y[:, :3])).sum(axis=1) < 2, np.nan, d)   # a group left with one value is not tested

    observed = d_of(range(6))
    assert np.allclose(got["d_statistic"].abs(), observed)
    null = [d_of(first + tuple(i for i in range(6) if i not in first)) for first in itertools.combinations(range(6), 3)
            if set(first) not in ({0, 1, 2}, {3, 4, 5})]
    null = np.concatenate(null)
    null = null[~np.isnan(null)]
    fdr = np.array([min(1, (null >= cut).sum() / 18 / (observed >= cut).sum()) for cut in observed])
    q = np.array([fdr[observed <= d].min() for d in observed])
    assert np.allclose(got["q_value"], q)
    assert list(got["significant"]) == list(q <= 0.05)
    assert got["significant"][:6].all() and got["significant"].sum() < 12    # the six shifted proteins are found
    assert set(got["direction"][:6]) == {"Up"}

    # the curve is where d equals the smallest significant d: x / (x / t + s0) = cutoff, at 4 degrees of freedom
    line = pd.read_csv(tmp_path / "out/significance_curve.csv")
    right = line[line["side"] == "right"]
    t_on_line = stats.t.isf(10 ** -right["neg_log10_p"] / 2, 4)
    cutoff = observed[q <= 0.05].min()
    assert len(right) > 50 and np.allclose(right["log2FC"] / (right["log2FC"] / t_on_line + 0.1), cutoff)
    assert np.allclose(line[line["side"] == "left"]["log2FC"].to_numpy()[::-1], -right["log2FC"].to_numpy())


def test_welch_paired_and_anova_match_scipy(tmp_path):
    frame = table(tmp_path)
    x = frame[G1 + G2].to_numpy()
    full = ~np.isnan(x).any(axis=1)

    assert run(tmp_path, "--group1_samples", "a1 a2 a3", "--group2_samples", *G2, "--test", "welch").returncode == 0
    got = pd.read_csv(tmp_path / "out/permutation_fdr_results.csv").set_index("Protein").loc[frame["Protein"]]
    welch = stats.ttest_ind(x[:, 3:], x[:, :3], axis=1, equal_var=False, nan_policy="omit")
    assert np.allclose(got["pvalue"], welch.pvalue) and np.allclose(got["df"], welch.df)

    done = run(tmp_path, "--group1_samples", *G1, "--group2_samples", *G2, "--paired", "--s0", "0")
    assert done.returncode == 0 and "6 (all) permutations" in done.stdout     # 2^3 sign patterns, less none and all
    got = pd.read_csv(tmp_path / "out/permutation_fdr_results.csv").set_index("Protein").loc[frame["Protein"]]
    paired = stats.ttest_rel(x[full][:, 3:], x[full][:, :3], axis=1)
    assert np.allclose(got["t_statistic"][full], paired.statistic) and np.allclose(got["pvalue"][full], paired.pvalue)

    groups = {"x": ["a1", "a2"], "y": ["a3", "b1"], "z": ["b2", "b3"]}
    done = run(tmp_path, "--group_dict", json.dumps(groups), "--s0", "0", "--n_permutations", "40", "--seed", "1")
    assert done.returncode == 0, done.stderr
    got = pd.read_csv(tmp_path / "out/permutation_fdr_results.csv").set_index("Protein").loc[frame["Protein"]]
    anova = stats.f_oneway(x[full][:, :2], x[full][:, 2:4], x[full][:, 4:], axis=1)
    assert np.allclose(got["F_statistic"][full], anova.statistic) and np.allclose(got["pvalue"][full], anova.pvalue)
    assert np.isnan(got["F_statistic"]["P10"])                 # one value left in group x
    # without s0 the SAM statistic ranks proteins as F does
    assert list(got["d_statistic"][full].rank()) == list(got["F_statistic"][full].rank())
    again = run(tmp_path, "--group_dict", json.dumps(groups), "--s0", "0", "--n_permutations", "40", "--seed", "1")
    assert again.returncode == 0
    assert np.allclose(pd.read_csv(tmp_path / "out/permutation_fdr_results.csv").set_index("Protein").loc[frame["Protein"]]["q_value"][full], got["q_value"][full])


def test_a_missing_sample_column_is_named_and_the_skill_is_wired(tmp_path):
    table(tmp_path)
    done = run(tmp_path, "--group1_samples", *G1, "--group2_samples", "b1", "b2", "b9")
    assert done.returncode != 0 and "no sample column(s) b9" in done.stderr
    done = run(tmp_path, "--group1_samples", *G1, "--group2_samples", "b1", "b2", "--paired")
    assert done.returncode != 0 and "--paired needs two groups of the same size" in done.stderr
    found = skills.load(SKILLS)
    assert found["permutation-fdr-test"].runnable
    script = execute.script_for(SKILLS / "permutation-fdr-test")
    assert all(script.flag(p.name) for p in found["permutation-fdr-test"].parameters)
