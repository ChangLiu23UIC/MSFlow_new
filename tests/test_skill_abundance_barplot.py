"""abundance-barplot: bars are group means with SD or SEM, the percent form adds up to 100, and
fold-change bars are the table's own values."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "abundance-barplot/scripts/abundance_barplot.py")
GROUPS = json.dumps({"ctrl": ["c1", "c2", "c3", "c4"], "trt": ["t1", "t2", "t3", "t4"]})


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    path = tmp_path / "matrix.csv"
    path.write_text("Protein,Gene,c1,c2,c3,c4,t1,t2,t3,t4\n"
                    "P1,ALB,2,4,4,6,10,12,,14\n"
                    "P2,TTR,5,5,6,8,1,2,3,4\n", encoding="utf-8")
    return path


def test_means_with_error_bars_and_the_percent_stack(tmp_path):
    path = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "bar", "--group_dict", GROUPS, "--proteins", "ALB", "TTR", "--error", "sem", "--show_points")
    assert done.returncode == 0, done.stdout + done.stderr
    bars = pd.read_csv(tmp_path / "bar/abundance_barplot_values.csv").set_index(["protein", "group"])
    assert tuple(bars.loc[("ALB", "ctrl"), ["n", "mean"]]) == (4, 4)                     # 2, 4, 4, 6
    assert np.isclose(bars.loc[("ALB", "ctrl"), "sd"], np.sqrt(8 / 3)) and np.isclose(bars.loc[("ALB", "ctrl"), "sem"], np.sqrt(8 / 3) / 2)
    assert tuple(bars.loc[("ALB", "trt"), ["n", "mean", "sd"]]) == (3, 12, 2)            # the missing value is left out
    assert (tmp_path / "bar/abundance_barplot.png").stat().st_size > 5000

    done = run("--input", path, "--output_dir", tmp_path / "pct", "--group_dict", GROUPS, "--proteins", "P1,P2", "--layout", "percent")
    assert done.returncode == 0, done.stdout + done.stderr
    bars = pd.read_csv(tmp_path / "pct/abundance_barplot_values.csv").set_index(["protein", "group"])
    assert bars.loc[("P1", "ctrl"), "percent"] == 40 and bars.loc[("P2", "ctrl"), "percent"] == 60      # means 4 and 6
    assert np.isclose(bars.loc[("P1", "trt"), "percent"], 100 * 12 / 14.5)

    done = run("--input", path, "--output_dir", tmp_path / "each", "--proteins", "TTR")                  # no groups: a bar per sample
    assert done.returncode == 0, done.stdout + done.stderr
    assert list(pd.read_csv(tmp_path / "each/abundance_barplot_values.csv")["mean"]) == [5, 5, 6, 8, 1, 2, 3, 4]


def test_fold_change_bars_and_what_goes_wrong(tmp_path):
    results = tmp_path / "results.csv"
    results.write_text("Gene,log2FC_A,log2FC_B,padj\nALB,2.0,-1.0,0.01\nTTR,-3.0,0.5,0.2\nAPOA1,0.2,0.1,0.9\n", encoding="utf-8")
    done = run("--input", results, "--output_dir", tmp_path / "fc", "--value", "fold_change", "--fc_columns", "log2FC_A,log2FC_B", "--top_n", 2, "--sort")
    assert done.returncode == 0, done.stdout + done.stderr
    bars = pd.read_csv(tmp_path / "fc/abundance_barplot_values.csv")
    assert list(bars.columns) == ["protein", "comparison", "value"]
    assert bars.values.tolist() == [["TTR", "log2FC_A", -3.0], ["TTR", "log2FC_B", 0.5], ["ALB", "log2FC_A", 2.0], ["ALB", "log2FC_B", -1.0]]

    done = run("--input", results, "--output_dir", tmp_path / "x", "--value", "fold_change")
    assert done.returncode != 0 and "no fold-change column found" in done.stderr
    done = run("--input", table(tmp_path), "--output_dir", tmp_path / "x", "--group_dict", GROUPS, "--proteins", "NOPE")
    assert done.returncode != 0 and "not found in Protein, Gene: NOPE" in done.stderr
    found = skills.load(SKILLS)
    assert found["abundance-barplot"].runnable
    script = execute.script_for(SKILLS / "abundance-barplot")
    assert all(script.flag(p.name) for p in found["abundance-barplot"].parameters)
