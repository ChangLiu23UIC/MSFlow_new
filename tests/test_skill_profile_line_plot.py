"""profile-line-plot: points are group means, and each scaling is the arithmetic it says."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "profile-line-plot/scripts/profile_line_plot.py")
GROUPS = json.dumps({"0h": ["a1", "a2"], "2h": ["b1", "b2"], "8h": ["c1", "c2"]})


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    path = tmp_path / "matrix.csv"
    path.write_text("Protein,Gene,a1,a2,b1,b2,c1,c2\n"
                    "P1,MYC,1,3,4,8,10,\n"
                    "P2,JUN,0,0,2,2,4,4\n", encoding="utf-8")
    return path


def test_group_means_errors_and_scalings(tmp_path):
    path = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "raw", "--group_dict", GROUPS, "--proteins", "MYC", "--error", "sem",
               "--x_values", "0,2,8", "--show_points")
    assert done.returncode == 0, done.stdout + done.stderr
    rows = pd.read_csv(tmp_path / "raw/profile_line_plot_values.csv")
    assert list(rows["x"]) == [0, 2, 8] and list(rows["n"]) == [2, 2, 1]
    assert list(rows["mean"]) == [2, 6, 10]                                  # (1, 3), (4, 8), (10, missing)
    assert np.allclose(rows["sd"][:2], [np.sqrt(2), np.sqrt(8)]) and np.isnan(rows["sd"][2])
    assert np.allclose(rows["plotted_error"][:2], [1, 2])                    # SEM = SD / sqrt(2)
    assert (tmp_path / "raw/profile_line_plot.png").stat().st_size > 5000

    expected = {"first_ratio": [1, 3, 5], "first_difference": [0, 4, 8], "max": [0.2, 0.6, 1.0], "zscore": [-1, 0, 1]}
    for scale, numbers in expected.items():
        done = run("--input", path, "--output_dir", tmp_path / scale, "--group_dict", GROUPS, "--proteins", "P1", "--scale", scale)
        assert done.returncode == 0, done.stdout + done.stderr
        rows = pd.read_csv(tmp_path / scale / "profile_line_plot_values.csv")
        assert np.allclose(rows["plotted"], numbers), scale
    assert np.isclose(rows["plotted_error"][0], np.sqrt(2) / 4)              # the z-score divides the SD by 4 too

    done = run("--input", path, "--output_dir", tmp_path / "all", "--small_multiples", "--sample_order", "a1,b1,c1")
    assert done.returncode == 0, done.stdout + done.stderr
    rows = pd.read_csv(tmp_path / "all/profile_line_plot_values.csv")
    assert list(rows["protein"]) == ["P1"] * 3 + ["P2"] * 3 and list(rows["mean"]) == [1, 4, 10, 0, 2, 4]


def test_what_goes_wrong_and_the_workflow_can_run_it(tmp_path):
    path = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "x", "--group_dict", GROUPS, "--proteins", "JUN", "--scale", "first_ratio")
    assert done.returncode != 0 and "cannot scale JUN" in done.stderr       # its first point is zero
    done = run("--input", path, "--output_dir", tmp_path / "x", "--group_dict", GROUPS, "--x_values", "0,2")
    assert done.returncode != 0 and "2 numbers for 3 conditions" in done.stderr
    found = skills.load(SKILLS)
    assert found["profile-line-plot"].runnable
    script = execute.script_for(SKILLS / "profile-line-plot")
    assert all(script.flag(p.name) for p in found["profile-line-plot"].parameters)
