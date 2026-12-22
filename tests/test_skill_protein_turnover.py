"""protein-turnover: half-lives of curves whose rate is known, and the fit against scipy's curve_fit."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq, curve_fit

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "protein-turnover/scripts/protein_turnover.py")
TIMES = [0, 1, 2, 4, 8, 16, 32]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_half_life_model_choice_area_and_difference_between_conditions(tmp_path):
    t = np.array(TIMES, dtype=float)
    noise = np.array([0.0, 0.01, -0.012, 0.008, -0.006, 0.004, -0.002])
    two = lambda x: 0.6 * np.exp(-1.0 * x) + 0.4 * np.exp(-0.02 * x)
    young = {"P1": np.exp(-0.2 * t), "P2": two(t), "P3": np.exp(-0.05 * t) + noise, "P4": np.exp(-0.4 * t)}
    aged = {"P1": np.exp(-0.1 * t), "P2": two(t), "P3": np.exp(-0.05 * t) + noise, "P4": np.exp(-0.1 * t)}
    table = pd.DataFrame({"Protein": list(young)})
    for n, time in enumerate(TIMES):
        table[f"y{time}"] = [100 * young[p][n] for p in young]
        table[f"a{time}"] = [100 * aged[p][n] for p in young]
    table.loc[3, ["y8", "y16", "y32", "y4", "y2"]] = np.nan              # P4 young: two time points left, not fitted
    table.to_csv(tmp_path / "remaining.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "remaining.csv", "--output_dir", out,
               "--time_dict", json.dumps({str(x): [f"y{x}", f"a{x}"] for x in TIMES}),
               "--group_dict", json.dumps({"young": [f"y{x}" for x in TIMES], "aged": [f"a{x}" for x in TIMES]}), "--plot_proteins", "P1,P2")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(out / "turnover_results.csv").set_index(["Protein", "condition"])
    assert np.isclose(got.loc[("P1", "young"), "half_life"], np.log(2) / 0.2, rtol=1e-4) and got.loc[("P1", "young"), "model"] == "one_level"
    # the curve with a fast and a slow pool is not one exponential: the two-level model wins, and its half-life is where the curve crosses 50%
    assert got.loc[("P2", "young"), "model"] == "two_level (two_pool)"
    assert got.loc[("P2", "young"), "aic_two_level"] < got.loc[("P2", "young"), "aic_one_level"]
    assert np.isclose(got.loc[("P2", "young"), "half_life"], brentq(lambda x: two(x) - 0.5, 0, 50), rtol=1e-3)
    # noisy single exponential: the same rate and interval as scipy's curve_fit
    (k,), cov = curve_fit(lambda x, k: np.exp(-k * x), t, young["P3"], p0=[0.05])
    row = got.loc[("P3", "young")]
    assert np.isclose(row["half_life_one_level"], np.log(2) / k, rtol=1e-4)
    tq = stats.t.ppf(0.975, len(t) - 1)
    assert row["model"] == "one_level" and np.allclose([row["half_life_ci_low"], row["half_life_ci_high"]], [np.log(2) / (k + tq * cov[0, 0] ** 0.5), np.log(2) / (k - tq * cov[0, 0] ** 0.5)], rtol=1e-3)
    assert np.isclose(got.loc[("P1", "young"), "auc"], np.trapezoid(young["P1"], t))
    assert pd.isna(got.loc[("P4", "young"), "half_life"]) and got.loc[("P4", "young"), "n_timepoints"] == 2
    compare = pd.read_csv(out / "turnover_comparison.csv").set_index("Protein")
    assert np.isclose(compare.loc["P1", "log2FC"], 1, atol=1e-3)           # the half-life doubles from 3.47 to 6.93
    assert np.isclose(compare.loc["P1", "delta_auc"], np.trapezoid(aged["P1"], t) - np.trapezoid(young["P1"], t))
    assert (out / "turnover_curves.png").stat().st_size > 5000 and set(pd.read_csv(out / "turnover_curves.csv")["id"]) == {"P1", "P2"}


def test_labelled_fraction_bootstrap_is_repeatable_and_a_missing_sample_is_named(tmp_path):
    t = np.array([0, 1, 2, 4, 8], dtype=float)
    rng = np.random.default_rng(3)
    labelled = 1 - np.exp(-0.3 * t) + rng.normal(0, 0.01, 5)
    pd.DataFrame([["P1", *labelled]], columns=["Protein", *[f"t{int(x)}" for x in t]]).to_csv(tmp_path / "pulse.tsv", sep="\t", index=False)
    times = json.dumps({str(int(x)): [f"t{int(x)}"] for x in t})
    runs = []
    for folder in ("a", "b"):
        done = run("--input", tmp_path / "pulse.tsv", "--output_dir", tmp_path / folder, "--time_dict", times, "--value_type", "fraction_labelled",
                   "--model", "one_level", "--bootstrap", 50, "--seed", 7)
        assert done.returncode == 0, done.stdout + done.stderr
        runs.append(pd.read_csv(tmp_path / folder / "turnover_results.csv").iloc[0])
    assert abs(runs[0]["half_life"] - np.log(2) / 0.3) < 0.15
    assert runs[0]["half_life_ci_low"] < runs[0]["half_life"] < runs[0]["half_life_ci_high"]
    assert runs[0]["half_life_ci_low"] == runs[1]["half_life_ci_low"] and runs[0]["half_life_ci_high"] == runs[1]["half_life_ci_high"]

    done = run("--input", tmp_path / "pulse.tsv", "--output_dir", tmp_path / "c", "--time_dict", times.replace("t8", "t9"))
    assert done.returncode != 0 and "sample column 't9' of --time_dict is not in the table" in done.stderr


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["protein-turnover"].runnable
    script = execute.script_for(SKILLS / "protein-turnover")
    assert all(script.flag(p.name) for p in found["protein-turnover"].parameters)
