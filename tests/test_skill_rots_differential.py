"""rots-differential: the overlap count by hand, the statistic against scipy, and the shifted proteins found."""

import importlib.util
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "rots-differential/scripts/rots_differential.py"
G1, G2 = [f"a{i}" for i in range(1, 6)], [f"b{i}" for i in range(1, 6)]


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(tmp_path, *more):
    return subprocess.run([sys.executable, str(SCRIPT), "--input", str(tmp_path / "m.csv"), "--output_dir", str(tmp_path / "out"), *more],
                          capture_output=True, text=True)


def test_overlap_of_two_top_lists_counted_by_hand():
    rots = load()
    ones = np.ones(6)
    first = (np.array([5, 4, 3, 2, 1, 0.5]), ones)             # order of rows: 0 1 2 3 4 5
    second = (np.array([5, 1, 3, 2, -4, 0.5]), ones)           # order of rows by size: 0 4 2 3 1 5
    share = rots.overlaps(first, second, np.array([0.0, 1.0]), np.array([1.0, 0.0]), np.array([1, 2, 3, 5]))
    # top 1: row 0 in both. top 2: {0,1} and {0,4} share one. top 3: {0,1,2} and {0,4,2} share two. top 5: the same five.
    assert np.allclose(share, [[1, 0.5, 2 / 3, 1]] * 2)
    diff, se = rots.difference(np.array([[1.0, 2, 3]]), np.array([[2.0, 4, 9]]), False)
    assert np.isclose(diff[0], 3) and np.isclose(diff[0] / se[0], stats.ttest_ind([2, 4, 9], [1, 2, 3]).statistic)
    diff, se = rots.difference(np.array([[1.0, 2, 3]]), np.array([[2.0, 4, 9]]), True)
    assert np.isclose(diff[0] / se[0], stats.ttest_rel([2, 4, 9], [1, 2, 3]).statistic)


def test_shifted_proteins_are_found_and_the_statistic_is_the_one_reported(tmp_path):
    rng = np.random.default_rng(2)
    x = rng.normal(20, 0.5, (200, 10))
    x[:20, 5:] += 2.5
    x[50, 0] = np.nan
    x[51, :4] = np.nan                                         # one value left in group 1: not tested
    frame = pd.DataFrame(x, columns=G1 + G2)
    frame.insert(0, "Protein", [f"P{i}" for i in range(200)])
    frame.to_csv(tmp_path / "m.csv", index=False)
    done = run(tmp_path, "--group1_samples", *G1, "--group2_samples", ",".join(G2), "--n_bootstrap", "30")
    assert done.returncode == 0, done.stdout + done.stderr
    first_run = (tmp_path / "out/rots_results.csv").read_text(encoding="utf-8")
    got = pd.read_csv(tmp_path / "out/rots_results.csv").set_index("Protein").loc[frame["Protein"]]
    chosen = pd.read_csv(tmp_path / "out/rots_parameters.csv").iloc[0]

    t = stats.ttest_ind(x[:, 5:], x[:, :5], axis=1, nan_policy="omit").statistic
    diff = np.nanmean(x[:, 5:], axis=1) - np.nanmean(x[:, :5], axis=1)
    tested = np.arange(200) != 51
    assert np.allclose(got["log2FC"][tested], diff[tested])
    assert np.allclose(got["rots_statistic"][tested], (diff / (chosen["a1"] + chosen["a2"] * diff / t))[tested])
    assert np.isnan(got["rots_statistic"]["P51"]) and not got["significant"]["P51"]
    assert chosen["n_bootstrap"] == 30 and chosen["top_list_size"] < 50 and chosen["z_score"] > 2
    assert chosen["reproducibility"] > chosen["null_reproducibility"]

    assert got["significant"][:20].all() and got["significant"][20:].sum() <= 3
    assert set(got["direction"][:20]) == {"Up"}
    by_size = got[tested].assign(size=got["rots_statistic"].abs()).sort_values("size", ascending=False)
    assert by_size["pvalue"].is_monotonic_increasing and by_size["q_value"].is_monotonic_increasing
    assert by_size["pvalue"].between(0, 1).all() and by_size["pvalue"].iloc[-1] > 0.9

    assert run(tmp_path, "--group1_samples", *G1, "--group2_samples", *G2, "--n_bootstrap", "30").returncode == 0
    assert (tmp_path / "out/rots_results.csv").read_text(encoding="utf-8") == first_run     # the same seed, the same table
    assert run(tmp_path, "--group1_samples", *G1, "--group2_samples", *G2, "--n_bootstrap", "20", "--paired", "--seed", "4").returncode == 0
    paired = pd.read_csv(tmp_path / "out/rots_results.csv").set_index("Protein").loc[frame["Protein"]]
    assert paired["significant"][:20].sum() >= 18


def test_groups_too_small_are_refused_and_the_skill_is_wired(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2"], "a1": [1.0, 2], "b1": [2.0, 3], "b2": [2.0, 4]}).to_csv(tmp_path / "m.csv", index=False)
    done = run(tmp_path, "--group1_samples", "a1", "--group2_samples", "b1", "b2")
    assert done.returncode != 0 and "needs replicates" in done.stderr and "1 and 2 samples" in done.stderr
    done = run(tmp_path, "--group1_samples", "a1", "a7", "--group2_samples", "b1", "b2")
    assert done.returncode != 0 and "no sample column(s) a7" in done.stderr
    found = skills.load(SKILLS)
    assert found["rots-differential"].runnable
    script = execute.script_for(SKILLS / "rots-differential")
    assert all(script.flag(p.name) for p in found["rots-differential"].parameters)
