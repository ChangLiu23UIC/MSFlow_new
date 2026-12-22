"""distribution-plot: the plotted numbers are numpy's and scipy's on the same values."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "distribution-plot/scripts/distribution_plot.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def matrix(tmp_path):
    rng = np.random.default_rng(3)
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(60)], "Gene": [f"G{i}" for i in range(60)]})
    for n, name in enumerate(["c1", "c2", "t1", "t2"]):
        table[name] = 2 ** rng.normal(20 + n, 2, size=60)
    table.loc[0, "c1"] = 0.0
    table.loc[1, "c1"] = np.nan
    table.to_csv(tmp_path / "m.csv", index=False)
    return table


def test_histogram_density_and_summary_match_numpy_and_scipy(tmp_path):
    table = matrix(tmp_path)
    out = tmp_path / "out"
    groups = json.dumps({"control": ["c1", "c2"], "treated": ["t1", "t2"]})
    done = run("--input", tmp_path / "m.csv", "--transform", "log2", "--bins", "10", "--group_dict", groups, "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    logs = np.log2(table[["c1", "c2", "t1", "t2"]].where(lambda t: t > 0))
    bins = pd.read_csv(out / "distribution_data.csv")
    edges = np.linspace(np.nanmin(logs.to_numpy()), np.nanmax(logs.to_numpy()), 11)
    assert np.allclose(bins["bin_left"], edges[:-1])
    assert list(bins["t1"]) == list(np.histogram(logs["t1"], bins=edges)[0])
    assert bins["c1"].sum() == 58                                   # the zero and the missing value are not counted
    summary = pd.read_csv(out / "distribution_summary.csv").set_index("series")
    assert summary.loc["c1", "n_values"] == 58 and summary.loc["t2", "group"] == "treated"
    assert np.isclose(summary.loc["c2", "median"], logs["c2"].median()) and np.isclose(summary.loc["c2", "sd"], logs["c2"].std())

    done = run("--input", tmp_path / "m.csv", "--kind", "density", "--transform", "log2", "--group_dict", groups, "--pool_groups", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    curve = pd.read_csv(out / "distribution_data.csv")
    pooled = logs[["t1", "t2"]].to_numpy().ravel()
    assert list(curve.columns) == ["x", "control", "treated"]
    assert np.allclose(curve["treated"], stats.gaussian_kde(pooled)(curve["x"]))
    assert pd.read_csv(out / "distribution_summary.csv").set_index("series").loc["control", "n_values"] == 118

    done = run("--input", tmp_path / "m.csv", "--kind", "cumulative", "--columns", "c2,t1", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    ecdf = pd.read_csv(out / "distribution_data.csv")
    assert ecdf["c2"].iloc[-1] == 1.0 and np.isclose(ecdf["c2"].iloc[100], (table["c2"] <= ecdf["x"].iloc[100]).mean())
    assert (out / "distribution_plot.png").stat().st_size > 5000


def test_rank_plot_orders_proteins_and_marks_the_chosen_ones(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2", "P3", "P4"], "Gene": ["ALB", "TP53", "EGFR", "MYC"], "abundance": [1000.0, 10, 100000, 0],
                  "condition": ["a", "a", "b", "b"]}).to_csv(tmp_path / "r.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "r.tsv", "--kind", "rank", "--columns", "abundance", "--transform", "log10",
               "--label_ids", "TP53", "NOPE", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "not found: NOPE" in done.stdout
    ranked = pd.read_csv(out / "distribution_data.csv")
    assert list(ranked["Gene"]) == ["EGFR", "ALB", "TP53"] and list(ranked["rank"]) == [1, 2, 3]
    assert list(ranked["value"]) == [5.0, 3.0, 1.0] and list(ranked["labelled"]) == [False, False, True]
    done = run("--input", tmp_path / "r.tsv", "--kind", "box", "--columns", "abundance", "--split_by", "condition", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert list(pd.read_csv(out / "distribution_data.csv")["median"]) == [505.0, 50000.0]


def test_distribution_names_the_missing_column_and_fits_the_executor(tmp_path):
    (tmp_path / "m.csv").write_text("Protein,s1,s2\nP1,1,2\nP2,2,2\nP3,4,2\n", encoding="utf-8")
    done = run("--input", tmp_path / "m.csv", "--kind", "ridgeline", "--output_dir", tmp_path / "out")
    assert done.returncode == 0 and "No density for s2" in done.stdout, done.stdout + done.stderr
    done = run("--input", tmp_path / "m.csv", "--columns", "s7", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no column 's7'" in done.stderr and "Protein, s1, s2" in done.stderr
    found = skills.load(SKILLS)
    assert found["distribution-plot"].runnable
    script = execute.script_for(SKILLS / "distribution-plot")
    assert all(script.flag(p.name) for p in found["distribution-plot"].parameters)
    assert {"--columns", "--label_ids"} <= script.lists
