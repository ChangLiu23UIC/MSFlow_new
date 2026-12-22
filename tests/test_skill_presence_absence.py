"""presence-absence: which proteins are in one group only, on a table worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "presence-absence/scripts/presence_absence.py")
TABLE = ("Protein,Gene,c1,c2,c3,b1,b2,b3\n"
         "A,GA,,,,8,16,\n"           # bait only: 2 of 3, none in control
         "B,GB,4,,,8,8,8\n"          # in the bait, but one control replicate has it
         "C,GC,2,2,2,0,0,0\n"        # control only (a 0 is not detected)
         "D,GD,5,5,5,5,5,5\n"        # everywhere
         "E,GE,,,,1,,\n")            # one bait replicate: present nowhere
GROUPS = '{"control": ["c1","c2","c3"], "bait": ["b1","b2","b3"]}'


def run(tmp_path, *options):
    (tmp_path / "m.csv").write_text(TABLE, encoding="utf-8")
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "m.csv"), "--output_dir", str(tmp_path / "out"),
                           "--group_dict", GROUPS, *options], capture_output=True, text=True)
    return done, (pd.read_csv(tmp_path / "out/presence_membership.csv", keep_default_na=False).set_index("Protein") if done.returncode == 0 else None)


def test_two_of_three_in_one_group_and_none_in_the_other(tmp_path):
    done, out = run(tmp_path, "--pseudo_fc")
    assert done.returncode == 0, done.stderr
    assert out["exclusive_to"].tolist() == ["bait", "", "control", "", ""]
    assert out["pattern"].tolist() == ["bait", "bait", "control", "control + bait", "none"]
    assert out.loc["B", "control_call"] == "unclear" and out.loc["A", "bait_n_valid"] == 2
    # The lowest value in the table is 1, so A is log2(12 / 1) towards the bait and C log2(2 / 1) towards the control.
    assert np.isclose(float(out.loc["A", "pseudo_log2FC_control_vs_bait"]), -np.log2(12))
    assert float(out.loc["C", "pseudo_log2FC_control_vs_bait"]) == 1 and out.loc["D", "pseudo_log2FC_control_vs_bait"] == ""
    assert pd.read_csv(tmp_path / "out/only_in_bait.csv").to_dict("records") == [{"Protein": "A", "Gene": "GA", "bait_n_valid": 2, "bait_mean": 12.0}]
    summary = pd.read_csv(tmp_path / "out/presence_summary.csv").set_index("pattern")
    assert summary.loc["bait", ["count", "exclusive"]].tolist() == [2, 1]

    done, out = run(tmp_path, "--max_absent", "1", "--min_present_fraction", "1")
    assert out["exclusive_to"].tolist() == ["", "bait", "control", "", ""]     # A is no longer in every bait replicate

    done, out = run(tmp_path, "--min_value", "3")
    assert out.loc["C", "pattern"] == "none" and out.loc["B", "control_n_valid"] == 1

    done, out = run(tmp_path, "--max_absent", "2")
    assert done.returncode != 0 and "present and absent at once" in done.stderr


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["presence-absence"].runnable
    script = execute.script_for(SKILLS / "presence-absence")
    assert all(script.flag(p.name) for p in found["presence-absence"].parameters)
