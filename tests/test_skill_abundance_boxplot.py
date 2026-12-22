"""abundance-boxplot: the numbers beside the plot are the group's own mean, SD, SEM and quartiles."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "abundance-boxplot/scripts/abundance_boxplot.py")
GROUPS = json.dumps({"ctrl": ["c1", "c2", "c3", "c4"], "trt": ["t1", "t2", "t3", "t4"]})


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    path = tmp_path / "matrix.csv"
    path.write_text("Protein,Gene,c1,c2,c3,c4,t1,t2,t3,t4\n"
                    "P1,ALB,2,4,4,6,10,12,,14\n"
                    "P2,TTR,5,5,6,8,1,2,3,4\n", encoding="utf-8")
    results = tmp_path / "deg_results.csv"
    results.write_text("Protein,log2FC,pvalue,padj\nP1,8,0.004,0.008\nP2,-3.5,0.03,0.2\n", encoding="utf-8")
    return path, results


def test_summary_per_group_and_marks_from_a_results_table(tmp_path):
    path, results = table(tmp_path)
    for kind in ("box", "violin", "dot"):
        done = run("--input", path, "--output_dir", tmp_path / kind, "--group_dict", GROUPS, "--proteins", "alb,P2", "--kind", kind,
                   "--show_points", "--input_results", results, "--error", "sem")
        assert done.returncode == 0, done.stdout + done.stderr
        assert (tmp_path / kind / "abundance_boxplot.png").stat().st_size > 5000
    summary = pd.read_csv(tmp_path / "box/abundance_boxplot_summary.csv").set_index(["protein", "group"])
    ctrl = summary.loc[("alb", "ctrl")]                     # 2, 4, 4, 6: mean 4, SD sqrt(8/3), quartiles 3.5, 4, 4.5
    assert (ctrl["n"], ctrl["mean"], ctrl["median"], ctrl["q1"], ctrl["q3"]) == (4, 4, 4, 3.5, 4.5)
    assert np.isclose(ctrl["sd"], np.sqrt(8 / 3)) and np.isclose(ctrl["sem"], np.sqrt(8 / 3) / 2)
    trt = summary.loc[("alb", "trt")]                       # the missing value is left out: 10, 12, 14
    assert (trt["n"], trt["mean"], trt["sd"]) == (3, 12, 2)
    values = pd.read_csv(tmp_path / "box/abundance_boxplot_values.csv")
    assert len(values) == 16 and values["value"].isna().sum() == 1
    marks = pd.read_csv(tmp_path / "box/abundance_boxplot_marks.csv")
    assert list(marks["mark"]) == ["**", "ns"] and list(marks["p"]) == [0.008, 0.2]       # padj is preferred to pvalue


def test_sample_view_and_what_goes_wrong(tmp_path):
    path, _ = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "qc", "--view", "sample", "--log2", "--group_dict", GROUPS)
    assert done.returncode == 0, done.stdout + done.stderr
    summary = pd.read_csv(tmp_path / "qc/abundance_boxplot_summary.csv").set_index("sample")
    assert summary.loc["c1", "median"] == np.log2([2, 5]).mean() and summary.loc["t3", "n"] == 1
    done = run("--input", path, "--output_dir", tmp_path / "x", "--group_dict", GROUPS, "--proteins", "P1", "NOPE")
    assert done.returncode != 0 and "not found in Protein, Gene: NOPE" in done.stderr
    found = skills.load(SKILLS)
    assert found["abundance-boxplot"].runnable
    script = execute.script_for(SKILLS / "abundance-boxplot")
    assert all(script.flag(p.name) for p in found["abundance-boxplot"].parameters)
