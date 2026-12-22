"""zscore-scaling: against scipy and cases worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "zscore-scaling/scripts/zscore_scaling.py")
SAMPLES = ["s1", "s2", "s3", "s4"]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def scaled(tmp_path, values, *args):
    table = pd.DataFrame(values, columns=SAMPLES[:np.shape(values)[1]])
    table.insert(0, "Protein", [f"P{i}" for i in range(len(table))])
    table.to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", *args)
    assert done.returncode == 0, done.stdout + done.stderr
    out = pd.read_csv(tmp_path / "out.csv")
    assert list(out.columns) == list(table.columns)
    return out[table.columns[1:]].to_numpy(), done.stdout


def test_zscore_matches_scipy_by_row_and_by_column(tmp_path):
    rng = np.random.default_rng(0)
    values = rng.normal(20, 3, (6, 4))
    values[2, 1] = np.nan
    out, _ = scaled(tmp_path, values)
    assert np.allclose(out, stats.zscore(values, axis=1, ddof=1, nan_policy="omit"), equal_nan=True)
    out, _ = scaled(tmp_path, values, "--axis", "column")
    assert np.allclose(out, stats.zscore(values, axis=0, ddof=1, nan_policy="omit"), equal_nan=True)
    out, _ = scaled(tmp_path, values, "--method", "pareto")
    mean, sd = np.nanmean(values, axis=1, keepdims=True), np.nanstd(values, axis=1, ddof=1, keepdims=True)
    assert np.allclose(out, (values - mean) / np.sqrt(sd), equal_nan=True)
    out, _ = scaled(tmp_path, values, "--method", "median-center")
    assert np.allclose(np.nanmedian(out, axis=1), 0)


def test_other_scalings_by_hand(tmp_path):
    values = [[2.0, 4.0, 8.0], [5.0, 5.0, 5.0], [1.0, np.nan, 3.0]]
    out, _ = scaled(tmp_path, values, "--method", "max")
    assert np.allclose(out, [[0.25, 0.5, 1], [1, 1, 1], [1 / 3, np.nan, 1]], equal_nan=True)
    out, said = scaled(tmp_path, values, "--method", "min-max")
    assert np.allclose(out, [[0, 1 / 3, 1], [0, 0, 0], [0, np.nan, 1]], equal_nan=True)
    assert "1 rows have no spread" in said
    out, said = scaled(tmp_path, values, "--method", "zscore")          # a protein that never changes has z = 0
    assert np.allclose(out[1], 0) and np.allclose(out[0], (np.array([2, 4, 8]) - 14 / 3) / np.std([2, 4, 8], ddof=1))
    out, _ = scaled(tmp_path, values, "--method", "mean-center")
    assert np.allclose(out, [[-8 / 3, -2 / 3, 10 / 3], [0, 0, 0], [-1, np.nan, 1]], equal_nan=True)
    out, _ = scaled(tmp_path, values, "--method", "sum", "--axis", "column")   # share of the sample total
    assert np.allclose(out[:, 0], [2 / 8, 5 / 8, 1 / 8]) and np.allclose(np.nansum(out, axis=0), 1)


def test_errors_and_the_skill_is_runnable(tmp_path):
    pd.DataFrame({"Protein": ["P1"], "Gene": ["g"], "s1": [1.0]}).to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv")
    assert done.returncode != 0 and "two or more numeric sample columns; found 1" in done.stderr
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--sample_columns", "s1,nope")
    assert done.returncode != 0 and "no column(s) nope" in done.stderr
    found = skills.load(SKILLS)
    assert found["zscore-scaling"].runnable
    script = execute.script_for(SKILLS / "zscore-scaling")
    assert all(script.flag(p.name) for p in found["zscore-scaling"].parameters)
