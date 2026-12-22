"""spectral-count-test: normalisation, the negative-binomial likelihood-ratio test, pooled-count tests, T-fold."""

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "spectral-count-test/scripts/spectral_count_test.py")
G1, G2 = ["c1", "c2", "c3", "c4"], ["t1", "t2", "t3", "t4"]
TRUE_DISPERSION = 0.2


@pytest.fixture
def counts(tmp_path):
    rng = np.random.default_rng(2)
    n = 300
    mean = np.repeat(rng.lognormal(3, 0.8, n)[:, None], 8, axis=1)
    mean[:20, 4:] *= 5                               # the first 20 proteins are 5 times higher in the second group
    y = rng.negative_binomial(1 / TRUE_DISPERSION, 1 / (1 + TRUE_DISPERSION * mean))
    y[25] = 0                                        # never seen
    y[26, :4] = 0                                    # seen in one group only
    table = pd.DataFrame(y, columns=G1 + G2)
    table.insert(0, "Protein", [f"P{i}" for i in range(n)])
    table["Length"] = rng.integers(100, 1000, n)
    table.to_csv(tmp_path / "counts.csv", index=False)
    return table


def run(tmp_path, *options, name="counts.csv", ok=True):
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / name), "--output", str(tmp_path / "out.csv"), *options],
                          capture_output=True, text=True)
    assert (done.returncode == 0) == ok, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv") if ok else done.stderr


def nb_loglik(y, mean, dispersion):
    return stats.nbinom.logpmf(y, 1 / dispersion, 1 / (1 + dispersion * mean)).sum() if mean > 0 else 0.0


def test_negative_binomial_likelihood_ratio_test(counts, tmp_path):
    got = run(tmp_path, "--group1_samples", *G1, "--group2_samples", ",".join(G2), "--normalization", "none")
    dispersion = got.loc[0, "dispersion"]
    assert got["dispersion"].nunique() == 1 and 0.15 < dispersion < 0.26        # the data were drawn with 0.2
    # Without an offset the fitted means are the group means (full model) and the overall mean (null model),
    # so the likelihood ratio can be written down directly.
    for row in (0, 26, 40, 123):
        y = counts.loc[row, G1 + G2].to_numpy(float)
        full = nb_loglik(y[:4], y[:4].mean(), dispersion) + nb_loglik(y[4:], y[4:].mean(), dispersion)
        lr = 2 * (full - nb_loglik(y, y.mean(), dispersion))
        assert np.isclose(got.loc[row, "statistic"], lr, rtol=1e-4, atol=1e-6)
        assert np.isclose(got.loc[row, "p_value"], stats.chi2.sf(lr, 1), rtol=1e-4)
    assert np.isnan(got.loc[25, "p_value"]) and not got.loc[25, "significant"]
    y = counts.loc[26, G1 + G2].to_numpy(float)
    assert np.isclose(got.loc[26, "log2FC"], np.log2((y[4:].mean() + 0.5) / 0.5))    # finite, through the pseudocount
    ok = got["p_value"].notna()
    assert ok.sum() == 299 and np.allclose(got.loc[ok, "adj_p_value"], multipletests(got.loc[ok, "p_value"], method="fdr_bh")[1])
    assert got.loc[:19, "significant"].sum() >= 15 and got.loc[27:, "significant"].sum() <= 5
    assert set(got.loc[:19, "direction"]) <= {"Up", "NS"}
    # under no change the p-values are not piled up near zero
    assert (got.loc[27:, "p_value"] < 0.05).mean() < 0.12


def test_normalisation_and_the_tests_on_pooled_counts(tmp_path):
    table = pd.DataFrame({"Protein": ["P1", "P2", "P3"], "a": [10, 30, 60], "b": [20, 20, 160], "Length": [100, 300, 200]})
    table.to_csv(tmp_path / "small.csv", index=False)
    common = ["--group1_samples", "a", "--group2_samples", "b"]
    got = run(tmp_path, *common, "--method", "fisher", "--output_normalized", str(tmp_path / "norm.csv"), name="small.csv")
    # totals 100 and 200: P1 is 10 of 100 against 20 of 200, the same share
    assert np.isclose(got.loc[0, "p_value"], stats.fisher_exact([[10, 90], [20, 180]]).pvalue) and got.loc[0, "p_value"] == 1.0
    assert np.isclose(got.loc[1, "p_value"], stats.fisher_exact([[30, 70], [20, 180]]).pvalue)
    norm = pd.read_csv(tmp_path / "norm.csv")                   # scaled to the mean total, 150
    assert np.allclose(norm["a"], [15, 45, 90]) and np.allclose(norm["b"], [15, 15, 120])
    assert np.allclose(got["mean_group1"], [15, 45, 90]) and list(got["count_group2"]) == [20, 20, 160]
    assert np.isclose(got.loc[1, "log2FC"], np.log2((20.5 / 201.5) / (30.5 / 101.5)))

    got = run(tmp_path, *common, "--method", "g_test", name="small.csv")
    observed = np.array([[30, 70], [20, 180]])
    expected = np.outer(observed.sum(axis=1), observed.sum(axis=0)) / 300
    g = 2 * (observed * np.log(observed / expected)).sum()
    assert np.isclose(got.loc[1, "statistic"], g) and np.isclose(got.loc[1, "p_value"], stats.chi2.sf(g, 1))

    # NSAF by hand. Sample a: 10/100, 30/300, 60/200 = 0.1, 0.1, 0.3, sum 0.5. Sample b: 0.2, 0.0667, 0.8, sum 1.0667.
    got = run(tmp_path, *common, "--method", "fold_change", "--normalization", "nsaf", "--length_col", "Length", "--pseudocount", "0",
              "--fc_threshold", "0.8", name="small.csv")
    assert np.allclose(got["mean_group1"], [0.2, 0.2, 0.6]) and np.allclose(got["mean_group2"], [0.1875, 0.0625, 0.75])
    assert "p_value" not in got.columns and list(got["significant"]) == [False, True, False] and got.loc[1, "direction"] == "Down"
    assert "NSAF needs each protein's length" in run(tmp_path, *common, "--normalization", "nsaf", "--method", "fisher", name="small.csv", ok=False)


def test_tfold_is_a_t_test_on_normalised_counts_with_a_fold_floor(counts, tmp_path):
    got = run(tmp_path, "--group1_samples", *G1, "--group2_samples", *G2, "--method", "tfold", "--equal_var",
              "--padj_threshold", "0.2", "--fc_threshold", "1.5")
    y = counts[G1 + G2].to_numpy(float)
    normalised = y / y.sum(axis=0) * y.sum(axis=0).mean()
    want = stats.ttest_ind(normalised[:, 4:], normalised[:, :4], axis=1)
    rows = [r for r in range(300) if r != 25]
    assert np.allclose(got.loc[rows, "p_value"], want.pvalue[rows]) and np.allclose(got.loc[rows, "statistic"], want.statistic[rows])
    assert list(got["significant"]) == list((got["adj_p_value"] < 0.2) & (got["log2FC"].abs() >= 1.5))
    assert got["significant"].sum() > 0
    assert "needs at least 2 samples in each group" in run(tmp_path, "--group1_samples", "c1", "--group2_samples", "t1", "--method", "tfold", ok=False)


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["spectral-count-test"].runnable
    script = execute.script_for(SKILLS / "spectral-count-test")
    assert all(script.flag(p.name) for p in found["spectral-count-test"].parameters)
