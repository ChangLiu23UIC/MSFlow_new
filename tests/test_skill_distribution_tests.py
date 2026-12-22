"""distribution-tests: each test gives scipy's numbers or a case worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "distribution-tests/scripts/distribution_tests.py")
SAMPLES = [f"s{i}" for i in range(1, 9)]


@pytest.fixture
def matrix(tmp_path):
    rng = np.random.default_rng(11)
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(40)]})
    for n, c in enumerate(SAMPLES):
        table[c] = rng.normal(20, 1 if n < 4 else 2.5, 40)
    table["s8"] = rng.exponential(2, 40)          # one sample that is clearly not normal
    table.loc[5, "s2"] = np.nan
    table.to_csv(tmp_path / "m.csv", index=False)
    return table


def run(tmp_path, name, *options, ok=True):
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / name), "--output", str(tmp_path / "out.csv"), *options],
                          capture_output=True, text=True)
    assert (done.returncode == 0) == ok, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv") if ok else done.stderr


def test_normality_per_sample_and_per_protein(matrix, tmp_path):
    got = run(tmp_path, "m.csv", "--test", "shapiro").set_index("set")
    assert list(got.index) == SAMPLES
    for c in ("s1", "s2", "s8"):
        want = stats.shapiro(matrix[c].dropna())
        assert np.isclose(got.loc[c, "statistic"], want.statistic) and np.isclose(got.loc[c, "p_value"], want.pvalue)
    assert got.loc["s2", "n"] == 39 and not got.loc["s8", "normal"] and got.loc["s1", "normal"]

    got = run(tmp_path, "m.csv", "--test", "dagostino", "--per", "protein", "--columns", "s1 s2 s3 s4 s5 s6 s7 s8")
    assert list(got.columns[:5]) == ["Protein", "test", "n", "statistic", "p_value"] and "adj_p_value" in got.columns
    assert np.isclose(got.loc[0, "p_value"], stats.normaltest(matrix.loc[0, SAMPLES].to_numpy(float)).pvalue)
    assert got.loc[5, "n"] == 7 and np.isnan(got.loc[5, "p_value"])        # D'Agostino needs 8 values


def test_ks_and_f_test_between_columns_groups_and_labelled_rows(matrix, tmp_path):
    got = run(tmp_path, "m.csv", "--test", "ks", "--columns", "s1,s8")
    want = stats.ks_2samp(matrix["s1"], matrix["s8"])
    assert np.isclose(got.loc[0, "statistic"], want.statistic) and np.isclose(got.loc[0, "p_value"], want.pvalue)
    assert got.loc[0, "set"] == "s1 vs s8" and got.loc[0, "significant"]

    got = run(tmp_path, "m.csv", "--test", "f_test", "--per", "protein", "--group1_samples", "s1", "s2", "s3", "s4",
              "--group2_samples", "s5 s6 s7")
    a, b = matrix.loc[0, SAMPLES[:4]].to_numpy(float), matrix.loc[0, SAMPLES[4:7]].to_numpy(float)
    f = np.var(a, ddof=1) / np.var(b, ddof=1)
    assert np.isclose(got.loc[0, "statistic"], f)
    assert np.isclose(got.loc[0, "p_value"], 2 * min(stats.f.cdf(f, 3, 2), stats.f.sf(f, 3, 2)))
    assert got.loc[5, "n1"] == 3 and len(got) == 40

    long = pd.DataFrame({"log2FC": list(matrix["s1"]) + list(matrix["s5"]), "kind": ["bait"] * 40 + ["rest"] * 40})
    long.to_csv(tmp_path / "long.tsv", sep="\t", index=False)
    got = run(tmp_path, "long.tsv", "--test", "f_test", "--value_column", "log2FC", "--label_column", "kind", "--alternative", "less")
    f = matrix["s1"].var() / matrix["s5"].var()
    assert np.isclose(got.loc[0, "statistic"], f) and np.isclose(got.loc[0, "p_value"], stats.f.cdf(f, 39, 39))
    assert "compares two sets of values" in run(tmp_path, "m.csv", "--test", "ks", "--columns", "s1", ok=False)


def test_chi_squared_on_a_table_and_on_counted_rows(tmp_path):
    # 2x2 table by hand: expected counts are all 25, chi2 = 4 * (5^2 / 25) = 4, p = P(chi2_1 > 4)
    (tmp_path / "counts.csv").write_text("class,up,down\nkinase,30,20\nother,20,30\n", encoding="utf-8")
    got = run(tmp_path, "counts.csv", "--test", "chi_squared", "--id_columns", "class")
    assert np.isclose(got.loc[0, "statistic"], 4.0) and got.loc[0, "dof"] == 1 and got.loc[0, "min_expected"] == 25
    assert np.isclose(got.loc[0, "p_value"], stats.chi2.sf(4, 1)) and round(got.loc[0, "p_value"], 4) == 0.0455
    got = run(tmp_path, "counts.csv", "--test", "chi_squared", "--yates")      # (|5| - 0.5)^2 / 25 * 4 = 3.24
    assert np.isclose(got.loc[0, "statistic"], 3.24)

    rows = [("kinase", "up")] * 30 + [("kinase", "down")] * 20 + [("other", "up")] * 20 + [("other", "down")] * 30
    pd.DataFrame(rows, columns=["class", "change"]).to_csv(tmp_path / "rows.csv", index=False)
    got = run(tmp_path, "rows.csv", "--test", "chi_squared", "--row_column", "class", "--label_column", "change")
    assert np.isclose(got.loc[0, "statistic"], 4.0) and got.loc[0, "n"] == 100


def test_grubbs_outlier_worked_by_hand(tmp_path):
    # A classic example: 199.31 199.53 200.19 200.82 201.92 201.95 202.18 245.57.
    # G = (245.57 - mean) / SD = 2.4688; the 5% critical value for n = 8 is 2.127, so it is an outlier.
    x = [199.31, 199.53, 200.19, 200.82, 201.92, 201.95, 202.18, 245.57]
    pd.DataFrame({"Protein": [f"P{i}" for i in range(8)], "s1": x, "s2": [1.0, 1.1, 0.9, 1.05, 0.95, 1.0, 1.02, 0.98]}).to_csv(tmp_path / "g.csv", index=False)
    got = run(tmp_path, "g.csv", "--test", "grubbs", "--iterative").set_index("set")
    g = (245.57 - np.mean(x)) / np.std(x, ddof=1)
    assert np.isclose(got.loc["s1", "statistic"], g) and round(g, 3) == 2.469
    t = np.sqrt(8 * 6 * g * g / (49 - 8 * g * g))
    assert np.isclose(got.loc["s1", "p_value"], 16 * stats.t.sf(t, 6)) and got.loc["s1", "p_value"] < 0.001
    assert got.loc["s1", "is_outlier"] and got.loc["s1", "extreme_label"] == "P7" and got.loc["s1", "extreme_value"] == 245.57
    assert got.loc["s1", "outliers"] == "P7" and got.loc["s1", "n_outliers"] == 1
    assert not got.loc["s2", "is_outlier"] and got.loc["s2", "n_outliers"] == 0
    # the critical value form of the same test: G > (n-1)/sqrt(n) * sqrt(t^2 / (n - 2 + t^2)) with t at alpha/(2n)
    crit_t = stats.t.isf(0.05 / 16, 6)
    assert round(7 / np.sqrt(8) * np.sqrt(crit_t ** 2 / (6 + crit_t ** 2)), 3) == 2.127


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["distribution-tests"].runnable
    script = execute.script_for(SKILLS / "distribution-tests")
    assert all(script.flag(p.name) for p in found["distribution-tests"].parameters)
