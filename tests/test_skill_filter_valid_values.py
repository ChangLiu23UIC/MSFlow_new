"""filter-valid-values: every rule on one small table whose answers can be counted by eye."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "filter-valid-values/scripts/filter_valid_values.py")
GROUPS = json.dumps({"c": ["c1", "c2", "c3"], "t": ["t1", "t2", "t3"]})


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def kept(tmp_path, *args):
    n = np.nan
    pd.DataFrame({"Protein": ["P1", "P2", "P3", "P4", "P5", "P6"],
                  "c1": [1, 1, 1, 1, 1, n], "c2": [1, 1, n, 1, 1, n], "c3": [1, n, n, 1, 1, n],
                  "t1": [1, n, 1, 1, 0, n], "t2": [1, n, n, 1, 0, n], "t3": [1, n, n, n, 0, n]}).to_csv(tmp_path / "in.tsv", sep="\t", index=False)
    done = run("--input", tmp_path / "in.tsv", "--output", tmp_path / "out.csv", *args)
    assert done.returncode == 0, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv"), pd.read_csv(tmp_path / "out_filter_summary.csv"), done.stdout


def test_group_rules(tmp_path):
    out, summary, _ = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "2", "--mode", "any_group")
    assert list(out["Protein"]) == ["P1", "P2", "P4", "P5"]
    assert list(summary["rows_removed"]) == [0, 2] and list(summary["rows_left"]) == [6, 4]
    out, _, said = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "2", "--mode", "every_group")
    assert list(out["Protein"]) == ["P1", "P4", "P5"]            # the zeros of P5 are values unless said otherwise
    assert "group c: needs 2 of 3; 4 of 6 rows reach it" in said
    out, _, _ = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "2", "--mode", "every_group", "--zeros_as_missing")
    assert list(out["Protein"]) == ["P1", "P4"]
    out, _, _ = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "all", "--mode", "any_group", "--zeros_as_missing")
    assert list(out["Protein"]) == ["P1", "P4", "P5"] and out.loc[2, ["t1", "t2", "t3"]].isna().all()
    out, _, _ = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "60%", "--mode", "min_groups", "--min_groups", "2")
    assert list(out["Protein"]) == ["P1", "P4", "P5"]            # 60% of 3 is 2 values
    # found in all control replicates and never in t
    out, summary, _ = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "all", "--mode", "every_group",
                           "--absent_in_groups", "t", "--zeros_as_missing")
    assert list(out["Protein"]) == ["P5"]
    assert list(summary["rows_removed"]) == [0, 3, 2]            # P1, P3, P4 are seen in t; then P2 and P6 lack values in c


def test_overall_rule_and_dropping_samples(tmp_path):
    out, _, _ = kept(tmp_path, "--mode", "overall", "--min_valid", "0.5")      # 3 of 6 samples
    assert list(out["Protein"]) == ["P1", "P4", "P5"]
    out, _, _ = kept(tmp_path, "--mode", "overall", "--min_valid", "2")
    assert list(out["Protein"]) == ["P1", "P2", "P3", "P4", "P5"]
    # t3 has two values and goes; P4 then has every value of what is left
    out, summary, said = kept(tmp_path, "--group_dict", GROUPS, "--min_valid", "all", "--mode", "every_group", "--min_valid_per_sample", "3")
    assert "sample t3 dropped: 2 valid values" in said
    assert "t3" not in out.columns and list(out["Protein"]) == ["P1", "P4", "P5"]
    assert list(summary["samples_left"]) == [6, 5, 5]


def test_errors_and_the_skill_is_runnable(tmp_path):
    pd.DataFrame({"Protein": ["P1"], "s1": [1.0], "s2": [2.0]}).to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv")
    assert done.returncode != 0 and "needs --group_dict" in done.stderr
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--mode", "overall", "--min_valid", "3")
    assert done.returncode != 0 and "more values than the 2 samples" in done.stderr
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", "--group_dict", '{"a": ["s1", "s7"]}')
    assert done.returncode != 0 and "no sample column(s) s7" in done.stderr
    found = skills.load(SKILLS)
    assert found["filter-valid-values"].runnable
    script = execute.script_for(SKILLS / "filter-valid-values")
    assert all(script.flag(p.name) for p in found["filter-valid-values"].parameters)
