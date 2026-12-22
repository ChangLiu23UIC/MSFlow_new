"""normalize-matrix: each method against a case worked by hand, scipy, or the model it fits."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "normalize-matrix/scripts/normalize_matrix.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def normalised(tmp_path, table, *args):
    table.to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", *args)
    assert done.returncode == 0, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv")


def test_scaling_methods_on_a_case_worked_by_hand(tmp_path):
    table = pd.DataFrame({"Protein": ["P1", "P2", "P3"], "Gene": ["a", "b", "c"], "s1": [1.0, 2.0, 3.0], "s2": [2.0, 4.0, 6.0]})
    # medians 2 and 4, their average 3: factors 1.5 and 0.75
    out = normalised(tmp_path, table, "--method", "median")
    assert list(out.columns) == ["Protein", "Gene", "s1", "s2"]
    assert np.allclose(out[["s1", "s2"]], [[1.5, 1.5], [3, 3], [4.5, 4.5]])
    # totals 6 and 12; as a fraction of the sample total both become 1/6, 2/6, 3/6
    out = normalised(tmp_path, table, "--method", "sum", "--target", "unit")
    assert np.allclose(out[["s1", "s2"]], [[1 / 6] * 2, [2 / 6] * 2, [3 / 6] * 2])
    out = normalised(tmp_path, table, "--method", "sum-lowest")       # the larger sample comes down to the smaller
    assert np.allclose(out[["s1", "s2"]], [[1, 1], [2, 2], [3, 3]])
    out = normalised(tmp_path, table, "--method", "median-of-ratios")  # size factors 1/sqrt(2) and sqrt(2)
    assert np.allclose(out["s1"], out["s2"]) and np.allclose(out["s1"], np.array([1, 2, 3]) * np.sqrt(2))
    out = normalised(tmp_path, table, "--method", "reference", "--reference_samples", "s1")
    assert np.allclose(out[["s1", "s2"]], [[1, 2]] * 3)
    # the same factors whether the log is taken before or after
    logged = table.assign(s1=np.log2(table.s1), s2=np.log2(table.s2))
    out = normalised(tmp_path, logged, "--method", "median", "--log_space")
    assert np.allclose(out[["s1", "s2"]], np.log2([[1.5, 1.5], [3, 3], [4.5, 4.5]]))
    boxes = pd.read_csv(tmp_path / "out_boxplot_stats.csv")
    assert (tmp_path / "out_boxplot.png").stat().st_size > 1000
    assert list(boxes["stage"]) == ["before", "before", "after", "after"]
    assert np.allclose(boxes["median"], [1, 2, np.log2(3), np.log2(3)])


def test_quantile_and_zscore(tmp_path):
    table = pd.DataFrame({"Protein": ["P1", "P2", "P3"], "s1": [1.0, 2.0, 3.0], "s2": [6.0, 2.0, 4.0]})
    out = normalised(tmp_path, table, "--method", "quantile")          # sorted means: 1.5, 3, 4.5
    assert np.allclose(out[["s1", "s2"]], [[1.5, 4.5], [3, 1.5], [4.5, 3]])
    rng = np.random.default_rng(0)
    values = rng.normal(20, 2, (50, 3))
    values[3, 1] = np.nan
    table = pd.DataFrame(values, columns=["a", "b", "c"]).assign(Protein=[f"P{i}" for i in range(50)])
    out = normalised(tmp_path, table, "--method", "zscore", "--log_space")
    assert np.allclose(out[["a", "b", "c"]], stats.zscore(values, axis=0, ddof=1, nan_policy="omit"), equal_nan=True)
    out = normalised(tmp_path, table, "--method", "quantile", "--log_space")
    assert np.isnan(out.loc[3, "b"]) and out["b"].notna().sum() == 49
    assert np.allclose(np.sort(out["a"]), np.sort(out["c"]))            # complete samples end with one distribution
    assert abs(out["b"].median() - out["a"].median()) < 0.1


def test_vsn_recovers_the_calibration_and_gives_one_variance(tmp_path):
    # Data made by the model vsn fits: arsinh(a_j + b_j*y) = level of the protein + noise of sd 0.2.
    rng = np.random.default_rng(1)
    level = rng.uniform(0, 8, 1500)
    scale, offset = np.array([1, 2, 4, 0.5]), np.array([0, 50, -20, 10.0])
    y = 100 * np.sinh(level[:, None] + rng.normal(0, 0.2, (1500, 4))) * scale + offset
    y[rng.random(y.shape) < 0.03] = np.nan
    table = pd.DataFrame(y, columns=["s1", "s2", "s3", "s4"]).assign(Protein=[f"P{i}" for i in range(1500)])
    out = normalised(tmp_path, table, "--method", "vsn")[["s1", "s2", "s3", "s4"]].to_numpy()
    assert np.ptp(np.nanmedian(out, axis=0)) < 0.15                      # the raw medians are up to 8-fold apart
    spread = np.nanvar(out, axis=1, ddof=1)
    low = np.nanmean(out, axis=1) < np.nanmedian(np.nanmean(out, axis=1))
    expected = (0.2 / np.log(2)) ** 2                                   # the result is in log2 units
    assert abs(np.nanmean(spread[low]) / expected - 1) < 0.2 and abs(np.nanmean(spread[~low]) / expected - 1) < 0.2
    assert np.isnan(out).sum() == np.isnan(y).sum()


def test_errors_and_the_skill_is_runnable(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2"], "s1": [1.0, 2.0], "s2": [2.0, 4.0]}).to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--method", "reference")
    assert done.returncode != 0 and "needs --reference_samples" in done.stderr
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--sample_columns", "s1,s9")
    assert done.returncode != 0 and "no sample column(s) s9" in done.stderr
    found = skills.load(SKILLS)
    assert found["normalize-matrix"].runnable
    script = execute.script_for(SKILLS / "normalize-matrix")
    assert all(script.flag(p.name) for p in found["normalize-matrix"].parameters)
