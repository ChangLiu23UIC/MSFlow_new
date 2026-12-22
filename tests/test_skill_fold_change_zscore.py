"""fold-change-zscore: z of each fold change against all of them, by mean/SD and by median/MAD."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "fold-change-zscore/scripts/fold_change_zscore.py")


def run(tmp_path, name, *options, ok=True):
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / name), "--output", str(tmp_path / "out.csv"), *options],
                          capture_output=True, text=True)
    assert (done.returncode == 0) == ok, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv") if ok else done.stderr


def test_z_by_mean_and_sd_with_a_second_p_value_cutoff(tmp_path):
    # Worked by hand: -2, -1, 0, 1, 2 has mean 0 and sample SD sqrt(10/4) = 1.5811, so z = x / 1.5811.
    table = pd.DataFrame({"Protein": list("ABCDEF"), "log2FC": [-2.0, -1, 0, 1, 2, np.nan], "p_value": [0.2, 0.5, 0.9, 0.5, 0.01, 0.01]})
    table.to_csv(tmp_path / "fc.csv", index=False)
    got = run(tmp_path, "fc.csv", "--z_threshold", "1.2")
    z = np.array([-2, -1, 0, 1, 2]) / np.sqrt(2.5)
    assert np.allclose(got.loc[:4, "z_score"], z) and round(got.loc[4, "z_score"], 4) == 1.2649
    assert np.allclose(got.loc[:4, "p_value"], 2 * stats.norm.sf(np.abs(z)))
    assert np.allclose(got.loc[:4, "adj_p_value"], multipletests(2 * stats.norm.sf(np.abs(z)), method="fdr_bh")[1])
    assert np.allclose(got.loc[:4, "padj"], got.loc[:4, "adj_p_value"])
    assert list(got["p_value_input"]) == list(table["p_value"])          # the table's own p-values are kept
    assert np.isnan(got.loc[5, "z_score"]) and list(got["significant"]) == [True, False, False, False, True, False]
    assert list(got["direction"]) == ["Down", "NS", "NS", "NS", "Up", "NS"]

    got = run(tmp_path, "fc.csv", "--z_threshold", "1.2", "--pvalue_col", "p_value", "--pvalue_threshold", "0.05")
    assert list(got["significant"]) == [False, False, False, False, True, False]
    assert "--logfc_col 'ratio' is not in the table" in run(tmp_path, "fc.csv", "--logfc_col", "ratio", ok=False)


def test_robust_z_from_ratios_and_from_two_groups(tmp_path):
    rng = np.random.default_rng(5)
    fc = np.concatenate([rng.normal(0.1, 0.3, 200), [4.0, 5.0, -6.0]])     # three strong changes among 200 quiet ones
    pd.DataFrame({"Gene": [f"G{i}" for i in range(203)], "ratio": 2 ** fc}).to_csv(tmp_path / "ratios.tsv", sep="\t", index=False)
    got = run(tmp_path, "ratios.tsv", "--logfc_col", "ratio", "--ratio_is_linear", "--method", "median_mad", "--z_threshold", "3")
    centre, scale = np.median(fc), 1.4826 * np.median(np.abs(fc - np.median(fc)))
    assert np.allclose(got["z_score"], (fc - centre) / scale, rtol=1e-4)
    assert np.allclose(got["log2FC_from_ratio"], fc)
    assert got.loc[200:, "significant"].all() and list(got.loc[200:, "direction"]) == ["Up", "Up", "Down"]
    plain = run(tmp_path, "ratios.tsv", "--logfc_col", "ratio", "--ratio_is_linear")
    assert np.allclose(plain["z_score"], (fc - fc.mean()) / fc.std(ddof=1))
    assert abs(plain.loc[200, "z_score"]) < abs(got.loc[200, "z_score"])    # the outliers widen the SD, not the MAD

    matrix = pd.DataFrame({"Protein": list("abcd"), "c1": [10.0, 11, 12, 13], "c2": [10.0, 11, 12, 13], "t1": [10.0, 12, 12, 16], "t2": [10.0, 12, 14, 16]})
    matrix.to_csv(tmp_path / "m.csv", index=False)
    got = run(tmp_path, "m.csv", "--group1_samples", "c1", "c2", "--group2_samples", "t1 t2")
    assert list(got["log2FC"]) == [0.0, 1.0, 1.0, 3.0]
    assert np.allclose(got["z_score"], (np.array([0, 1, 1, 3]) - 1.25) / np.std([0, 1, 1, 3], ddof=1))


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["fold-change-zscore"].runnable
    script = execute.script_for(SKILLS / "fold-change-zscore")
    assert all(script.flag(p.name) for p in found["fold-change-zscore"].parameters)
