"""scatter-plot: the correlation and the quadrant counts are those of the points given."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "scatter-plot/scripts/scatter_plot.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_scatter_of_two_tables_gives_scipys_correlation_and_hand_counted_quadrants(tmp_path):
    rng = np.random.default_rng(1)
    a = rng.normal(size=40)
    b = 0.7 * a + rng.normal(scale=0.5, size=40)
    ids = [f"P{i}" for i in range(40)]
    pd.DataFrame({"Protein": ids, "log2FC": a, "kind": ["human", "yeast"] * 20}).to_csv(tmp_path / "a.csv", index=False)
    # the second table has two proteins the first lacks, and lacks its last two
    pd.DataFrame({"Protein": ids[:38] + ["X1", "X2"], "log2FC": list(b[:38]) + [1.0, 2.0]}).to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "a.csv", "--input_second", tmp_path / "b.tsv", "--x", "log2FC", "--y", "log2FC",
               "--line", "both", "--quadrants", "--color_by", "kind", "--label_ids", "P3,NOPE", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "NOPE" in done.stdout
    points = pd.read_csv(out / "scatter_points.csv")
    assert len(points) == 38 and list(points["Protein"][:2]) == ["P0", "P1"]
    assert points["labelled"].sum() == 1
    summary = pd.read_csv(out / "scatter_summary.csv").set_index("statistic")["value"]
    fit = stats.linregress(a[:38], b[:38])
    assert summary["n_points"] == 38
    assert np.isclose(summary["pearson_r"], fit.rvalue) and np.isclose(summary["slope"], fit.slope)
    assert np.isclose(summary["spearman_rho"], stats.spearmanr(a[:38], b[:38])[0])
    quadrants = pd.read_csv(out / "quadrant_counts.csv").set_index("quadrant")["count"]
    assert quadrants["x_above, y_above"] == int(((a[:38] > 0) & (b[:38] > 0)).sum())
    assert quadrants.sum() == 38
    assert (out / "scatter_plot.png").stat().st_size > 5000


def test_log_axes_ma_plot_density_and_matrix(tmp_path):
    table = pd.DataFrame({"Protein": ["P1", "P2", "P3", "P4", "P5"], "s1": [4.0, 8, 16, 0, 64], "s2": [8.0, 8, 4, 2, 64],
                          "s3": [1.0, 2, 3, 4, 5]})
    table.to_csv(tmp_path / "m.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "m.csv", "--x", "s1", "--y", "s2", "--x_transform", "log2", "--y_transform", "log2",
               "--ma", "--density", "--size_by", "s3", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    points = pd.read_csv(out / "scatter_points.csv")
    assert list(points["Protein"]) == ["P1", "P2", "P3", "P5"]          # P4 is zero in s1: no log
    assert list(points["x"]) == [2.5, 3.0, 3.0, 6.0] and list(points["y"]) == [1.0, 0.0, -2.0, 0.0]
    done = run("--input", tmp_path / "m.csv", "--columns", "s1,s2,s3", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    pairs = pd.read_csv(out / "scatter_summary.csv")
    assert len(pairs) == 3
    assert np.isclose(pairs["pearson_r"][0], stats.pearsonr(table["s1"], table["s2"])[0])


def test_scatter_names_the_missing_column_and_fits_the_executor(tmp_path):
    (tmp_path / "m.csv").write_text("Protein,s1,s2\nP1,1,2\nP2,2,3\n", encoding="utf-8")
    done = run("--input", tmp_path / "m.csv", "--x", "s1", "--y", "s9", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no column 's9'" in done.stderr and "s1, s2" in done.stderr
    found = skills.load(SKILLS)
    assert found["scatter-plot"].runnable
    script = execute.script_for(SKILLS / "scatter-plot")
    assert all(script.flag(p.name) for p in found["scatter-plot"].parameters)
    assert {"--columns", "--x_thresholds", "--y_thresholds", "--label_ids"} <= script.lists
