"""fold-change-filter: up / down calls from cutoffs, on cases small enough to work by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "fold-change-filter/scripts/fold_change_filter.py")


def run(tmp_path, table, *options):
    (tmp_path / "in.csv").write_text(table, encoding="utf-8")
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "in.csv"), "--output_dir", str(tmp_path / "out"),
                           *options], capture_output=True, text=True)
    calls = pd.read_csv(tmp_path / "out/fold_change_calls.csv").set_index("Protein") if done.returncode == 0 else None
    return done, calls


def test_a_results_table_with_and_without_its_p_column(tmp_path):
    table = "Protein,log2FC,pval\nA,1.0,0.01\nB,0.9,0.001\nC,-2.0,0.2\nD,-1.0,0.05\nE,,0.01\n"
    done, calls = run(tmp_path, table)
    assert done.returncode == 0, done.stderr
    assert calls["regulation"].tolist() == ["up", "unchanged", "down", "down", "not_quantified"]   # 2-fold is log2 of 1, inclusive
    summary = pd.read_csv(tmp_path / "out/fold_change_summary.csv").set_index("regulation")["count"]
    assert summary.to_dict() == {"up": 1, "down": 2, "unchanged": 1, "not_quantified": 1, "total": 5}

    done, calls = run(tmp_path, table, "--p_column", "pval", "--fc_threshold", "1.5")
    assert calls["regulation"].tolist() == ["up", "up", "unchanged", "down", "not_quantified"]
    assert calls["significant"].tolist() == [True, True, False, True, False]
    assert np.isclose(calls.loc["A", "rank_score"], 2.0) and calls.loc["A", "p_value"] == 0.01

    done, calls = run(tmp_path, table, "--top_n", "1")
    assert calls["regulation"].tolist() == ["unchanged", "unchanged", "down", "unchanged", "not_quantified"]

    done, calls = run(tmp_path, table, "--fc_column", "ratio")
    assert done.returncode != 0 and "no column 'ratio'" in done.stderr


def test_bait_over_the_highest_control_with_a_minimum_count(tmp_path):
    table = ("Protein,bait1,bait2,beads1,beads2,igg1,igg2\n"
             "A,10,14,2,2,6,6\n"       # 12 over the higher control (IgG, 6) = 2
             "B,10,14,2,2,8,8\n"       # 12 / 8 = 1.5
             "C,9,2,1,1,,\n"           # 5.5-fold, but only one bait replicate reaches 3 counts
             "D,5,5,,,,\n")            # in no control at all
    done, calls = run(tmp_path, table, "--group2_samples", "bait1", "bait2", "--group1_samples", "beads1 beads2",
                      "--more_controls", '{"IgG": ["igg1", "igg2"]}', "--missing_as_zero", "--min_value", "3", "--direction", "up")
    assert done.returncode == 0, done.stderr
    assert calls["regulation"].tolist() == ["up", "unchanged", "unchanged", "up"]
    assert calls.loc["A", "control_used"] == "IgG" and calls.loc["A", "fold_change"] == 2 and calls.loc["C", "control_used"] == "group1"
    assert np.isinf(calls.loc["D", "fold_change"])
    done, calls = run(tmp_path, table, "--group2_samples", "bait1,bait2", "--group1_samples", "beads1,beads2", "--missing_as_zero",
                      "--pseudocount", "1")
    assert calls.loc["D", "fold_change"] == 6 and np.isclose(calls.loc["A", "fold_change"], 13 / 3)


def test_every_replicate_pair_and_the_label_swap(tmp_path):
    table = "Protein,c1,c2,t1,t2\nA,10,10,30,30\nB,10,10,15,60\nC,40,40,10,10\n"
    done, calls = run(tmp_path, table, "--group1_samples", "c1", "c2", "--group2_samples", "t1", "t2", "--rule", "every_pair")
    assert done.returncode == 0, done.stderr
    assert calls["regulation"].tolist() == ["up", "unchanged", "down"]      # B: mean 3.75-fold, but the first pair is 1.5
    assert np.isclose(calls.loc["B", "log2FC_pair1"], np.log2(1.5))

    swap = "Protein,fwd,rev\nA,3,0.25\nB,3,2\nC,0.2,4\n"
    done, calls = run(tmp_path, swap, "--fc_column", "fwd", "--reverse_fc_column", "rev", "--fc_scale", "ratio")
    assert calls["regulation"].tolist() == ["up", "unchanged", "down"]      # B goes up both ways: a labelling artefact
    assert np.isclose(calls.loc["A", "log2FC"], (np.log2(3) - np.log2(0.25)) / 2)


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["fold-change-filter"].runnable
    script = execute.script_for(SKILLS / "fold-change-filter")
    assert all(script.flag(p.name) for p in found["fold-change-filter"].parameters)
