"""statistical-testing: each named test gives scipy's numbers, and "auto" still does what it did."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "statistical-testing/scripts/statistical_testing.py")
A, B, C = [f"A{i}" for i in range(1, 6)], [f"B{i}" for i in range(1, 6)], [f"C{i}" for i in range(1, 6)]


@pytest.fixture
def matrix(tmp_path):
    rng = np.random.default_rng(7)
    n = 12
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(n)], "Gene": [f"G{i}" for i in range(n)]})
    for shift, columns in ((0, A), (1.5, B), (3, C)):
        for c in columns:
            table[c] = rng.normal(20, 1, n) + shift * (np.arange(n) < 6)
    table.loc[2, "A1"] = np.nan                       # one value missing
    table.loc[3, ["B1", "B2", "B3", "B4"]] = np.nan   # too few left to test
    table.to_csv(tmp_path / "log2.csv", index=False)
    return table


def run(tmp_path, groups, *options, ok=True):
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "log2.csv"), "--output_dir", str(tmp_path / "out"),
                           "--group_dict", json.dumps(groups), *options], capture_output=True, text=True)
    assert (done.returncode == 0) == ok, done.stdout + done.stderr
    if not ok:
        return done.stderr
    return pd.read_csv(tmp_path / "out" / "log2_statistical_test_results.csv")


def values(table, row, columns):
    x = table.loc[row, columns].to_numpy(float)
    return x[np.isfinite(x)]


def test_student_and_one_sided_welch_match_scipy(matrix, tmp_path):
    got = run(tmp_path, {"A": A, "B": B}, "--test", "student", "--correction_method", "bonferroni", "--fc_threshold", "1")
    assert got.loc[3, "test_used"] == "Not enough data" and np.isnan(got.loc[3, "p_value"])
    rows = [r for r in range(len(matrix)) if r != 3]
    want = [stats.ttest_ind(values(matrix, r, B), values(matrix, r, A)) for r in rows]
    assert np.allclose(got.loc[rows, "p_value"], [w.pvalue for w in want])
    assert np.allclose(got.loc[rows, "statistic"], [w.statistic for w in want])
    assert np.allclose(got.loc[rows, "log2FC"], [values(matrix, r, B).mean() - values(matrix, r, A).mean() for r in rows])
    adjusted = multipletests([w.pvalue for w in want], method="bonferroni")[1]
    for name in ("p_adjusted", "adj_p_value", "padj"):       # the old name, the common name, the name the volcano plot reads
        assert np.allclose(got.loc[rows, name], adjusted)
    assert list(got.loc[rows, "significant"]) == list((adjusted < 0.05) & (np.abs(got.loc[rows, "log2FC"]) >= 1))
    assert (got.loc[rows, "direction"] == np.where(got.loc[rows, "log2FC"] > 0, "Up", "Down")).all()

    # B is the control now, so the fold change is A - B and "greater" asks whether A is higher
    got = run(tmp_path, {"A": A, "B": B}, "--test", "welch", "--alternative", "greater", "--control_group", "B", "--correction_method", "none")
    want = [stats.ttest_ind(values(matrix, r, A), values(matrix, r, B), equal_var=False, alternative="greater").pvalue for r in rows]
    assert np.allclose(got.loc[rows, "p_value"], want) and np.allclose(got.loc[rows, "padj"], want)
    assert (got.loc[rows[:5], "log2FC"] < 0).all() and set(got.loc[rows, "test_used"]) == {"Welch t-test"}


def test_paired_and_rank_tests_match_scipy(matrix, tmp_path):
    groups = {"A": A, "B": B}
    got = run(tmp_path, groups, "--test", "student", "--paired")     # --paired turns the t-test into the paired one
    both = matrix.loc[2, ["A2", "A3", "A4", "A5"]].to_numpy(float), matrix.loc[2, ["B2", "B3", "B4", "B5"]].to_numpy(float)
    assert got.loc[2, "test_used"] == "Paired t-test"
    assert np.isclose(got.loc[2, "p_value"], stats.ttest_rel(both[1], both[0]).pvalue)   # the pair with the missing value is left out
    assert np.isclose(got.loc[0, "p_value"], stats.ttest_rel(matrix.loc[0, B].to_numpy(float), matrix.loc[0, A].to_numpy(float)).pvalue)

    got = run(tmp_path, groups, "--test", "mann_whitney", "--alternative", "less")
    assert np.isclose(got.loc[2, "p_value"], stats.mannwhitneyu(values(matrix, 2, B), values(matrix, 2, A), alternative="less").pvalue)
    got = run(tmp_path, groups, "--test", "wilcoxon_signed_rank")
    assert np.isclose(got.loc[0, "p_value"], stats.wilcoxon(matrix.loc[0, B].to_numpy(float), matrix.loc[0, A].to_numpy(float)).pvalue)
    assert np.isclose(got.loc[2, "p_value"], stats.wilcoxon(both[1], both[0]).pvalue)


def test_anova_with_tukey_and_dunnett(matrix, tmp_path):
    groups = {"A": A, "B": B, "C": C}
    got = run(tmp_path, groups, "--test", "anova", "--posthoc", "tukey")
    assert "log2FC" not in got.columns
    for r in (0, 2, 8):
        g = [values(matrix, r, c) for c in (A, B, C)]
        assert np.isclose(got.loc[r, "p_value"], stats.f_oneway(*g).pvalue)
        tukey = stats.tukey_hsd(*g).pvalue
        assert np.allclose(got.loc[r, ["posthoc_p_B_vs_A", "posthoc_p_C_vs_A", "posthoc_p_C_vs_B"]].to_numpy(float), [tukey[0, 1], tukey[0, 2], tukey[1, 2]])
        assert np.isclose(got.loc[r, "diff_C_vs_B"], g[2].mean() - g[1].mean())
    assert np.isnan(got.loc[3, "posthoc_p_B_vs_A"])

    got = run(tmp_path, groups, "--test", "anova", "--posthoc", "dunnett", "--control_group", "B")
    assert [c for c in got.columns if c.startswith("posthoc_p_")] == ["posthoc_p_A_vs_B", "posthoc_p_C_vs_B"]
    g = [values(matrix, 0, c) for c in (A, B, C)]
    want = stats.dunnett(g[0], g[2], control=g[1], random_state=0).pvalue
    assert np.allclose(got.loc[0, ["posthoc_p_A_vs_B", "posthoc_p_C_vs_B"]].to_numpy(float), want, rtol=1e-6)
    long = pd.read_csv(tmp_path / "out" / "log2_statistical_test_posthoc.csv")
    assert len(long) == 2 * len(matrix) and set(long["versus"]) == {"B"}
    first = long[(long["Protein"] == "P0") & (long["group"] == "C")].iloc[0]
    assert np.isclose(first["posthoc_p_value"], want[1], rtol=1e-6) and np.isclose(first["mean_difference"], g[2].mean() - g[1].mean())


def test_kruskal_wallis_with_dunn_worked_by_hand(tmp_path):
    # Ranks 1-3, 4-6, 7-9: mean ranks 2, 5, 8. SE of a difference = sqrt(9*10/12 * (1/3 + 1/3)) = sqrt(5).
    # z(B-A) = 3/sqrt(5), z(C-A) = 6/sqrt(5); p two-sided, times 3 comparisons (Bonferroni).
    pd.DataFrame([["P1", 1.0, 2, 3, 4, 5, 6, 7, 8, 9]], columns=["Protein", *"abcdefghi"]).to_csv(tmp_path / "log2.csv", index=False)
    groups = {"A": list("abc"), "B": list("def"), "C": list("ghi")}
    got = run(tmp_path, groups, "--test", "kruskal", "--posthoc", "dunn")
    assert np.isclose(got.loc[0, "p_value"], stats.kruskal([1, 2, 3], [4, 5, 6], [7, 8, 9]).pvalue)
    p_near, p_far = 2 * stats.norm.sf(3 / np.sqrt(5)), 2 * stats.norm.sf(6 / np.sqrt(5))
    assert np.allclose(got.loc[0, ["posthoc_p_B_vs_A", "posthoc_p_C_vs_A", "posthoc_p_C_vs_B"]].to_numpy(float), [3 * p_near, 3 * p_far, 3 * p_near])
    assert round(3 * p_far, 4) == 0.0219
    got = run(tmp_path, groups, "--test", "kruskal", "--posthoc", "dunn", "--posthoc_correction", "none", "--control_group", "A")
    assert np.allclose(got.loc[0, ["posthoc_p_B_vs_A", "posthoc_p_C_vs_A"]].to_numpy(float), [p_near, p_far])


def test_repeated_measures_anova_matches_statsmodels(matrix, tmp_path):
    from statsmodels.stats.anova import AnovaRM
    got = run(tmp_path, {"A": A, "B": B, "C": C}, "--test", "anova", "--paired", "--correction_method", "holm")
    assert got.loc[0, "test_used"] == "Repeated-measures ANOVA"
    long = pd.DataFrame([{"subject": s, "condition": name, "value": matrix.loc[0, columns[s]]}
                         for name, columns in (("A", A), ("B", B), ("C", C)) for s in range(5)])
    want = AnovaRM(long, "value", "subject", within=["condition"]).fit().anova_table
    assert np.isclose(got.loc[0, "statistic"], want["F Value"].iloc[0]) and np.isclose(got.loc[0, "p_value"], want["Pr > F"].iloc[0])
    ok = got["p_value"].notna()
    assert np.allclose(got.loc[ok, "adj_p_value"], multipletests(got.loc[ok, "p_value"], method="holm")[1])
    # with two conditions it is the paired t-test: F = t squared, same p
    two = run(tmp_path, {"A": A, "B": B}, "--test", "rm_anova")
    paired = stats.ttest_rel(matrix.loc[0, B].to_numpy(float), matrix.loc[0, A].to_numpy(float))
    assert np.isclose(two.loc[0, "statistic"], paired.statistic ** 2) and np.isclose(two.loc[0, "p_value"], paired.pvalue)


def test_auto_is_the_default_and_picks_the_test_per_protein(matrix, tmp_path):
    got = run(tmp_path, {"A": A, "B": B, "C": C}, "--calculate_group_stats")
    assert list(got.columns[:6]) == ["Protein", "Gene", "statistic", "p_value", "test_used", "p_adjusted"]
    assert set(got["test_used"]) <= {"One-way ANOVA", "Kruskal-Wallis", "Not enough data"}
    for r in (0, 5, 9):      # whichever test was picked, its p-value is scipy's
        g = [values(matrix, r, c) for c in (A, B, C)]
        test = stats.f_oneway if got.loc[r, "test_used"] == "One-way ANOVA" else stats.kruskal
        assert np.isclose(got.loc[r, "p_value"], test(*g).pvalue)
    ok = got["p_value"].notna()
    assert np.allclose(got.loc[ok, "p_adjusted"], multipletests(got.loc[ok, "p_value"], method="fdr_bh")[1])
    summary = json.loads((tmp_path / "out" / "log2_statistical_test_metadata.json").read_text(encoding="utf-8"))
    assert summary["total_proteins"] == 12 and summary["proteins_with_valid_test"] == 11
    group_stats = pd.read_csv(tmp_path / "out" / "log2_statistical_test_statistics.txt")
    assert np.isclose(group_stats.loc[2, "A_mean"], values(matrix, 2, A).mean()) and group_stats.loc[2, "A_n"] == 4


def test_errors_name_what_is_wrong(matrix, tmp_path):
    assert "sample columns not in the table: B9" in run(tmp_path, {"A": A, "B": ["B1", "B9"]}, ok=False)
    assert "compares two groups" in run(tmp_path, {"A": A, "B": B, "C": C}, "--test", "welch", ok=False)
    assert "needs --control_group" in run(tmp_path, {"A": A, "B": B, "C": C}, "--test", "anova", "--posthoc", "dunnett", ok=False)


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["statistical-testing"].runnable
    script = execute.script_for(SKILLS / "statistical-testing")
    assert all(script.flag(p.name) for p in found["statistical-testing"].parameters)
    assert {"--paired", "--calculate_group_stats"} <= script.switches and "--id_columns" in script.lists
