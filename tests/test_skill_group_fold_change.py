"""group-fold-change: group means, CV and ratios, checked against numpy on the same numbers."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "group-fold-change/scripts/group_fold_change.py")
TABLE = ("Protein,Gene,c1,c2,c3,t1,t2,t3\n"
         "P1,G1,10,20,30,40,80,120\n"
         "P2,G2,0,0,0,8,8,8\n"
         "P3,G3,4,,8,3,3,\n")
GROUPS = '{"ctrl": ["c1","c2","c3"], "drug": ["t1","t2","t3"]}'


def run(tmp_path, *options, table=TABLE):
    (tmp_path / "m.csv").write_text(table, encoding="utf-8")
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "m.csv"), "--output", str(tmp_path / "out.csv"),
                           "--group_dict", GROUPS, *options], capture_output=True, text=True)
    return done, (pd.read_csv(tmp_path / "out.csv").set_index("Protein") if done.returncode == 0 else None)


def test_means_cv_and_the_ratio_of_means(tmp_path):
    done, out = run(tmp_path, "--comparisons", "drug vs ctrl")
    assert done.returncode == 0, done.stderr
    p1 = out.loc["P1"]
    assert (p1["ctrl_mean"], p1["drug_mean"], p1["ctrl_n"]) == (20, 80, 3)
    assert np.isclose(p1["ctrl_sd"], np.std([10, 20, 30], ddof=1)) and np.isclose(p1["ctrl_cv_pct"], 50)
    assert p1["fold_change"] == 4 and p1["log2FC"] == 2
    assert np.isnan(out.loc["P2", "log2FC"])                         # the control mean is 0
    assert out.loc["P3", "ctrl_n"] == 2 and out.loc["P3", "fold_change"] == 0.5

    done, out = run(tmp_path, "--comparisons", "drug vs ctrl", "--zero_reference", "lowest_mean")
    assert out.loc["P2", "fold_change"] == 8 / 6                     # 6 is the lowest control mean that is not 0
    assert "replaced by its lowest observed mean, 6" in done.stdout

    done, out = run(tmp_path, "--reference_group", "ctrl", "--center", "median", "--average_in", "log", "--relative_to", "ctrl")
    assert np.isclose(out.loc["P1", "log2FC"], np.log2(80) - np.log2(20))
    assert np.isclose(out.loc["P1", "drug_pct_of_ctrl"], 400)

    done, out = run(tmp_path, "--comparisons", "drug vs placebo")
    assert done.returncode != 0 and "cannot read the comparison 'drug vs placebo'" in done.stderr


def test_paired_ratios_log_input_and_the_averaged_matrix(tmp_path):
    done, out = run(tmp_path, "--comparisons", "drug/ctrl", "--paired", "--average_in", "log")
    assert done.returncode == 0, done.stderr
    assert np.isclose(out.loc["P1", "log2FC"], np.mean(np.log2([40 / 10, 80 / 20, 120 / 30])))
    assert out.loc["P3", "n_pairs"] == 1 and np.isclose(out.loc["P3", "log2FC"], np.log2(3 / 4))

    log = "Protein,c1,c2,c3,t1,t2,t3\nP1,1,2,3,4,4,7\n"
    done, out = run(tmp_path, "--comparisons", "drug vs ctrl", "ctrl vs drug", "--input_scale", "log2", table=log)
    assert out.loc["P1", "log2FC_drug_vs_ctrl"] == 3 and out.loc["P1", "fold_change_ctrl_vs_drug"] == 0.125
    done, out = run(tmp_path, "--comparisons", "drug vs ctrl", "--input_scale", "log2", "--average_in", "raw", table=log)
    assert np.isclose(out.loc["P1", "log2FC"], np.log2(np.mean([16, 16, 128]) / np.mean([2, 4, 8])))

    done, out = run(tmp_path, "--collapse_only")
    assert list(out.columns) == ["Gene", "ctrl", "drug"] and out.loc["P1", "drug"] == 80


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["group-fold-change"].runnable
    script = execute.script_for(SKILLS / "group-fold-change")
    assert all(script.flag(p.name) for p in found["group-fold-change"].parameters)
