"""impute-missing-values: each method against a hand-worked case or the distribution it should give."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "impute-missing-values/scripts/impute_missing_values.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def imputed(tmp_path, table, *args):
    table.to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", *args)
    assert done.returncode == 0, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv")


def test_perseus_draws_sit_1_8_sd_down_with_0_3_sd_width(tmp_path):
    rng = np.random.default_rng(0)
    values = rng.normal([25, 22], [2, 1], (4000, 2))
    gaps = rng.random(values.shape) < 0.3
    table = pd.DataFrame(np.where(gaps, np.nan, values), columns=["s1", "s2"]).assign(Protein=[f"P{i}" for i in range(4000)])
    out = imputed(tmp_path, table, "--method", "normal", "--repeats", "3", "--write_mask")
    for j, sample in enumerate(["s1", "s2"]):
        seen = values[~gaps[:, j], j]
        drawn = out.loc[gaps[:, j], sample]
        assert np.allclose(out.loc[~gaps[:, j], sample], seen)                 # measured values are not touched
        assert abs(drawn.mean() - (seen.mean() - 1.8 * seen.std(ddof=1))) < 0.08 * seen.std(ddof=1)
        assert abs(drawn.std() / (0.3 * seen.std(ddof=1)) - 1) < 0.1
    mask = pd.read_csv(tmp_path / "out_mask.csv")
    assert (mask[["s1", "s2"]].to_numpy() == gaps).all()
    second, third = pd.read_csv(tmp_path / "out_rep2.csv"), pd.read_csv(tmp_path / "out_rep3.csv")
    assert not np.allclose(second["s1"], out["s1"]) and not np.allclose(second["s1"], third["s1"])
    again = imputed(tmp_path, table, "--method", "normal")                       # the same seed gives the same numbers
    assert np.allclose(again[["s1", "s2"]], out[["s1", "s2"]])
    whole = imputed(tmp_path, table, "--method", "normal", "--scope", "matrix")
    pooled = np.where(gaps, np.nan, values)
    assert abs(whole[["s1", "s2"]].to_numpy()[gaps].mean() - (np.nanmean(pooled) - 1.8 * np.nanstd(pooled, ddof=1))) < 0.1


def test_simple_fills_and_groups_by_hand(tmp_path):
    nan = np.nan
    table = pd.DataFrame({"Protein": ["P1", "P2", "P3"], "Gene": ["a", "b", "c"],
                          "c1": [4.0, nan, 10.0], "c2": [6.0, nan, 12.0], "c3": [nan, 9.0, 14.0],
                          "t1": [8.0, nan, 0.0], "t2": [nan, 7.0, 20.0], "t3": [3.0, 5.0, 30.0]})
    groups = json.dumps({"c": ["c1", "c2", "c3"], "t": ["t1", "t2", "t3"]})
    out = imputed(tmp_path, table, "--method", "min", "--fraction", "0.5")       # half of each sample's minimum
    assert out.loc[1, "c1"] == 2 and out.loc[1, "c2"] == 3 and out.loc[0, "c3"] == 4.5 and out.loc[0, "t2"] == 3.5
    out = imputed(tmp_path, table, "--method", "min", "--scope", "protein")
    assert out.loc[0, "c3"] == 3 and out.loc[1, "c1"] == 5
    out = imputed(tmp_path, table, "--method", "fixed", "--value", "0", "--zeros_as_missing")
    assert out[["c1", "c2", "c3", "t1", "t2", "t3"]].isna().sum().sum() == 0 and out.loc[1, "c1"] == 0
    out = imputed(tmp_path, table, "--method", "mean", "--scope", "group", "--group_dict", groups)
    assert out.loc[0, "c3"] == 5 and out.loc[0, "t2"] == 5.5 and out.loc[1, "t1"] == 6 and out.loc[1, "c1"] == 9
    # P2 has one value in group c and two in group t: with a floor of two only its gap in t is filled
    out = imputed(tmp_path, table, "--method", "median", "--group_dict", groups, "--min_valid_in_group", "2")
    assert np.isnan(out.loc[1, "c1"]) and np.isnan(out.loc[1, "c2"]) and out.loc[1, "t1"] == 7
    assert out.loc[0, "c3"] == 5 and out.loc[0, "t2"] == 5              # the median of P1: 3, 4, 6, 8


def test_knn_takes_the_nearest_protein(tmp_path):
    nan = np.nan
    table = pd.DataFrame({"Protein": ["A", "B", "C", "D"], "s1": [1.0, 1.1, 10.0, 11.0], "s2": [2.0, 2.1, 20.0, 21.0], "s3": [3.0, nan, 30.0, nan]})
    out = imputed(tmp_path, table, "--method", "knn", "--k", "1")
    assert out.loc[1, "s3"] == 3 and out.loc[3, "s3"] == 30
    out = imputed(tmp_path, table, "--method", "knn", "--k", "2")                 # the two proteins that have a value there
    assert out.loc[1, "s3"] == 16.5


def test_qrilc_rebuilds_the_censored_normal(tmp_path):
    rng = np.random.default_rng(2)
    values = rng.normal(20, 2, (5000, 2))
    cut = np.quantile(values, 0.3, axis=0)
    table = pd.DataFrame(np.where(values < cut, np.nan, values), columns=["s1", "s2"]).assign(Protein=[f"P{i}" for i in range(5000)])
    out = imputed(tmp_path, table, "--method", "qrilc")[["s1", "s2"]].to_numpy()
    assert not np.isnan(out).any()
    assert (out[values < cut].reshape(-1, 2).max(axis=0) < cut + 0.2).all()       # every draw lies below the censoring point
    assert np.allclose(out.mean(axis=0), 20, atol=0.15) and np.allclose(out.std(axis=0), 2, atol=0.15)


def test_ppca_recovers_low_rank_data_far_better_than_the_mean(tmp_path):
    rng = np.random.default_rng(3)
    truth = 20 + rng.normal(0, 1, (300, 2)) @ rng.normal(0, 1.5, (2, 6)) + rng.normal(0, 0.2, (300, 6))
    gaps = rng.random(truth.shape) < 0.1
    gaps[gaps.sum(axis=1) > 3] = False
    samples = [f"s{i}" for i in range(6)]
    table = pd.DataFrame(np.where(gaps, np.nan, truth), columns=samples).assign(Protein=[f"P{i}" for i in range(300)])
    out = imputed(tmp_path, table, "--method", "ppca", "--n_components", "2")[samples].to_numpy()
    by_mean = imputed(tmp_path, table, "--method", "mean", "--scope", "sample")[samples].to_numpy()
    error = np.sqrt(np.mean((out[gaps] - truth[gaps]) ** 2))
    assert error < 0.5 and error < 0.3 * np.sqrt(np.mean((by_mean[gaps] - truth[gaps]) ** 2))


def test_errors_and_the_skill_is_runnable(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2"], "s1": [1.0, np.nan], "s2": [2.0, 4.0]}).to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--method", "mean", "--scope", "group")
    assert done.returncode != 0 and "need --group_dict" in done.stderr
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--method", "normal", "--scope", "protein")
    assert done.returncode != 0 and "takes --scope sample or matrix" in done.stderr
    found = skills.load(SKILLS)
    assert found["impute-missing-values"].runnable
    script = execute.script_for(SKILLS / "impute-missing-values")
    assert all(script.flag(p.name) for p in found["impute-missing-values"].parameters)
