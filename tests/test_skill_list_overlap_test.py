"""list-overlap-test: hypergeometric p, representation factor and Jaccard index of list overlaps."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "list-overlap-test/scripts/list_overlap_test.py")


def run(tmp_path, *options, ok=True):
    done = subprocess.run([sys.executable, SCRIPT, "--output", str(tmp_path / "out.csv"), *options], capture_output=True, text=True)
    assert (done.returncode == 0) == ok, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv") if ok else done.stderr


def test_two_files_with_a_background_size(tmp_path):
    # A = P1..P20, B = P11..P40: 10 shared, 40 in either. Out of 200: expected 20 * 30 / 200 = 3, factor 10 / 3.
    pd.DataFrame({"Protein": [f"P{i}" for i in range(1, 21)], "score": 1}).to_csv(tmp_path / "hits_a.csv", index=False)
    pd.DataFrame({"Protein": [f"P{i}" for i in range(11, 41)] + ["P40", " P39 "]}).to_csv(tmp_path / "hits_b.tsv", sep="\t", index=False)
    got = run(tmp_path, "--inputs", str(tmp_path / "hits_a.csv"), str(tmp_path / "hits_b.tsv"), "--background_size", "200", "--list_shared")
    row = got.iloc[0]
    assert (row["list_a"], row["list_b"], row["size_a"], row["size_b"], row["overlap"], row["union"]) == ("hits_a", "hits_b", 20, 30, 10, 40)
    assert np.isclose(row["jaccard"], 0.25) and np.isclose(row["expected_overlap"], 3.0) and np.isclose(row["representation_factor"], 10 / 3)
    assert np.isclose(row["p_value"], stats.hypergeom.sf(9, 200, 20, 30))
    assert np.isclose(row["p_value"], stats.fisher_exact([[10, 10], [20, 160]], alternative="greater").pvalue)   # the same test
    assert row["shared"].split(";") == sorted(f"P{i}" for i in range(11, 21))

    got = run(tmp_path, "--inputs", f"{tmp_path / 'hits_a.csv'},{tmp_path / 'hits_b.tsv'}", "--background_size", "200", "--alternative", "two-sided")
    assert np.isclose(got.loc[0, "p_value"], stats.fisher_exact([[10, 10], [20, 160]]).pvalue)
    assert "smaller than the 40 different identifiers" in run(
        tmp_path, "--inputs", str(tmp_path / "hits_a.csv"), str(tmp_path / "hits_b.tsv"), "--background_size", "30", ok=False)


def test_columns_of_one_table_pairwise_with_a_background_list(tmp_path):
    lists = pd.DataFrame({"up_24h": ["a;b", "c", "d", "zz"], "up_48h": ["C", "d", "e", None], "up_72h": ["x", "y", None, None]})
    lists.to_csv(tmp_path / "lists.csv", index=False)
    pd.DataFrame({"id": list("abcdefghijklmnopqrstuvwxy")}).to_csv(tmp_path / "all.csv", index=False)      # 25, and no "zz"
    got = run(tmp_path, "--inputs", str(tmp_path / "lists.csv"), "--input_background", str(tmp_path / "all.csv"),
              "--separator", ";", "--ignore_case", "--correction_method", "bonferroni")
    assert [tuple(r) for r in got[["list_a", "list_b"]].to_numpy()] == [("up_24h", "up_48h"), ("up_24h", "up_72h"), ("up_48h", "up_72h")]
    first = got.iloc[0]         # {a,b,c,d} and {c,d,e}: 2 shared of 25
    assert (first["size_a"], first["size_b"], first["overlap"], first["background"]) == (4, 3, 2, 25)
    assert np.isclose(first["p_value"], stats.hypergeom.sf(1, 25, 4, 3)) and np.isclose(first["jaccard"], 2 / 5)
    assert np.isclose(first["adj_p_value"], min(1, 3 * first["p_value"]))
    assert got.loc[1, "overlap"] == 0 and got.loc[1, "p_value"] == 1.0 and got.loc[1, "representation_factor"] == 0

    got = run(tmp_path, "--inputs", str(tmp_path / "lists.csv"), "--columns", "up_24h up_48h")     # no background: no test
    assert len(got) == 1 and got.loc[0, "overlap"] == 1 and np.isnan(got.loc[0, "p_value"]) and np.isnan(got.loc[0, "representation_factor"])


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["list-overlap-test"].runnable
    script = execute.script_for(SKILLS / "list-overlap-test")
    assert all(script.flag(p.name) for p in found["list-overlap-test"].parameters)
    assert "--inputs" in script.lists
