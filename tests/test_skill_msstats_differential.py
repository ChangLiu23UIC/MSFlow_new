"""msstats-differential: the numbers agree with scipy on designs where the answer is known."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "msstats-differential/scripts/msstats_differential.py")
RUNS = ["c1", "c2", "c3", "t1", "t2", "t3"]
GROUPS = json.dumps({"control": RUNS[:3], "treated": RUNS[3:]})


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_wide_table_gives_the_two_sample_t_test_on_median_polished_runs(tmp_path):
    # P1: three peptides that are exactly peptide effect + run effect, so median polish returns
    # run effect + median peptide effect, and the fold change is the difference of mean run effects.
    run_effect = np.array([0.0, 0.3, -0.2, 2.1, 1.8, 2.4])
    peptide_effect = np.array([20.0, 22.0, 25.0])
    rows = [["P1", f"pep{i}", *2 ** (peptide_effect[i] + run_effect)] for i in range(3)]
    single = np.array([21.0, 21.4, 20.7, 22.0, 22.9, 22.3])
    rows.append(["P2", "pepA", *2 ** single])
    rows.append(["P3", "pepB", 0, 0, 0, 5000, 6000, 7000])            # nothing in control
    pd.DataFrame(rows, columns=["Protein", "Peptide", *RUNS]).to_csv(tmp_path / "pep.csv", index=False)

    done = run("--input", tmp_path / "pep.csv", "--output_dir", tmp_path / "out", "--group_dict", GROUPS, "--normalization", "none")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(tmp_path / "out/msstats_results.csv").set_index("Protein")
    assert list(got["contrast"]) == ["treated_vs_control"] * 3
    want = stats.ttest_ind(run_effect[3:], run_effect[:3])
    assert np.isclose(got.loc["P1", "log2FC"], run_effect[3:].mean() - run_effect[:3].mean())
    assert np.isclose(got.loc["P1", "p_value"], want.pvalue) and got.loc["P1", "df"] == 4
    want = stats.ttest_ind(single[3:], single[:3])
    assert np.isclose(got.loc["P2", "t"], want.statistic) and np.isclose(got.loc["P2", "p_value"], want.pvalue)
    assert np.isnan(got.loc["P3", "p_value"]) and "no value in condition control" in got.loc["P3", "issue"]
    adjusted = stats.false_discovery_control([got.loc["P1", "p_value"], got.loc["P2", "p_value"]])
    assert np.allclose(got.loc[["P1", "P2"], "adj_p_value"], adjusted)
    summary = pd.read_csv(tmp_path / "out/protein_run_summary.csv").set_index("Protein")
    assert np.allclose(summary.loc["P1", RUNS], 22.0 + run_effect)

    # Equalising medians moves every run to the same median: with one loud run, P2 changes by that shift.
    table = pd.read_csv(tmp_path / "pep.csv")
    table["t3"] *= 4
    table.to_csv(tmp_path / "loud.csv", index=False)
    done = run("--input", tmp_path / "loud.csv", "--output_dir", tmp_path / "eq", "--group_dict", GROUPS)
    assert done.returncode == 0, done.stdout + done.stderr
    logs = np.log2(table[RUNS].where(table[RUNS] > 0))
    shifted = logs + (logs.median().median() - logs.median())
    eq = pd.read_csv(tmp_path / "eq/msstats_results.csv").set_index("Protein")
    p2 = shifted.iloc[3]
    assert np.isclose(eq.loc["P2", "log2FC"], p2[RUNS[3:]].mean() - p2[RUNS[:3]].mean())


def test_long_table_with_repeated_subjects_gives_the_paired_t_test(tmp_path):
    rng = np.random.default_rng(1)
    subject_effect = rng.normal(0, 2.0, 5)                 # large, so the subject variance is well above zero
    rows = []
    for protein, shift in (("P1", 1.0), ("P2", 0.0)):
        for s in range(5):
            for condition, add in (("before", 0.0), ("after", shift)):
                value = 20 + subject_effect[s] + add + rng.normal(0, 0.2)
                rows.append([protein, "PEPTIDEK", 2, condition, f"S{s}", f"{condition}_{s}", 2 ** value])
    long = pd.DataFrame(rows, columns=["ProteinName", "PeptideSequence", "PrecursorCharge", "Condition", "BioReplicate", "Run", "Intensity"])
    long.to_csv(tmp_path / "long.tsv", sep="\t", index=False)

    done = run("--input", tmp_path / "long.tsv", "--output_dir", tmp_path / "out", "--normalization", "none",
               "--contrasts", "after_vs_before", "--fc_threshold", 0.5)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "(1|subject)" in done.stdout
    got = pd.read_csv(tmp_path / "out/msstats_results.csv").set_index("Protein")
    for protein in ("P1", "P2"):
        part = long[long["ProteinName"] == protein].assign(y=lambda d: np.log2(d["Intensity"]))
        after = part[part["Condition"] == "after"].sort_values("BioReplicate")["y"].to_numpy()
        before = part[part["Condition"] == "before"].sort_values("BioReplicate")["y"].to_numpy()
        want = stats.ttest_rel(after, before)
        assert np.isclose(got.loc[protein, "log2FC"], (after - before).mean())
        assert got.loc[protein, "df"] == 4
        assert np.isclose(got.loc[protein, "t"], want.statistic, rtol=0.02)
        assert np.isclose(got.loc[protein, "p_value"], want.pvalue, rtol=0.05)
    assert bool(got.loc["P1", "significant"]) and not bool(got.loc["P2", "significant"])


def test_features_in_the_model_agree_with_summarising_when_nothing_is_missing(tmp_path):
    rng = np.random.default_rng(2)
    run_effect = np.array([0.0, 0.3, -0.2, 1.1, 0.8, 1.4])
    rows = [["P1", f"pep{i}", *2 ** (20 + i + run_effect + rng.normal(0, 0.05, 6))] for i in range(4)]
    pd.DataFrame(rows, columns=["Protein", "Peptide", *RUNS]).to_csv(tmp_path / "pep.csv", index=False)
    done = run("--input", tmp_path / "pep.csv", "--output_dir", tmp_path / "out", "--group_dict", GROUPS,
               "--normalization", "none", "--summarization", "none")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(tmp_path / "out/msstats_results.csv").iloc[0]
    logs = np.log2(pd.read_csv(tmp_path / "pep.csv")[RUNS]).mean()          # balanced: the run means carry the comparison
    want = stats.ttest_ind(logs[RUNS[3:]], logs[RUNS[:3]])
    assert np.isclose(got["log2FC"], logs[RUNS[3:]].mean() - logs[RUNS[:3]].mean())
    assert got["df"] == 4 and np.isclose(got["t"], want.statistic, rtol=0.03)
    assert not (tmp_path / "out/protein_run_summary.csv").exists()


def test_errors_name_what_is_wrong_and_the_skill_is_runnable(tmp_path):
    pd.DataFrame([["P1", "pep", 1, 2]], columns=["Protein", "Peptide", "c1", "t1"]).to_csv(tmp_path / "pep.csv", index=False)
    done = run("--input", tmp_path / "pep.csv", "--output_dir", tmp_path / "out", "--format", "wide",
               "--group_dict", json.dumps({"control": ["c1"], "treated": ["t1", "t9"]}))
    assert done.returncode != 0 and "runs that are not columns: t9" in done.stderr
    done = run("--input", tmp_path / "pep.csv", "--output_dir", tmp_path / "out",
               "--group_dict", json.dumps({"control": ["c1"], "treated": ["t1"]}), "--contrasts", "treated-control")
    assert done.returncode != 0 and "is not A_vs_B" in done.stderr
    found = skills.load(SKILLS)
    assert found["msstats-differential"].runnable
    script = execute.script_for(SKILLS / "msstats-differential")
    assert all(script.flag(p.name) for p in found["msstats-differential"].parameters)
    assert "--contrasts" in script.lists and "--already_log2" in script.switches
