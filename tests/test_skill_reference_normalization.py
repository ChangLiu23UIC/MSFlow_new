"""reference-normalization: division by a reference row, a factor file or a control sample, worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "reference-normalization/scripts/reference_normalization.py")
TABLE = ("Protein,Gene,s1,s2,s3\n"
         "P0,GFP,100,200,400\n"
         "P1,GAPDH,10,40,40\n"
         "P2,PREY,50,50,\n")


def run(tmp_path, *options, table=TABLE):
    (tmp_path / "m.csv").write_text(table, encoding="utf-8")
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "m.csv"), "--output", str(tmp_path / "out.csv"),
                           *options], capture_output=True, text=True)
    return done, (pd.read_csv(tmp_path / "out.csv").set_index("Gene") if done.returncode == 0 else None)


def test_division_by_the_bait_and_by_two_housekeeping_rows(tmp_path):
    done, out = run(tmp_path, "--reference", "gfp")                       # found without regard to case
    assert done.returncode == 0, done.stderr
    assert out.loc["PREY", ["s1", "s2"]].tolist() == [0.5, 0.25] and np.isnan(out.loc["PREY", "s3"])
    assert out.loc["GFP", ["s1", "s2", "s3"]].tolist() == [1, 1, 1]
    factors = pd.read_csv(tmp_path / "out_factors.csv").set_index("sample")
    assert factors["factor"].tolist() == [100, 200, 400]

    done, out = run(tmp_path, "--reference", "GFP,GAPDH", "--reference_column", "Gene", "--reference_combine", "geometric_mean",
                    "--keep_scale", "--drop_reference")
    # Geometric means of the two rows: sqrt(1000), sqrt(8000), sqrt(16000); their mean is the scale that is kept.
    level = np.sqrt([1000, 8000, 16000])
    assert list(out.index) == ["PREY"] and np.allclose(out.loc["PREY", ["s1", "s2"]].astype(float), 50 / level[:2] * level.mean())

    done, out = run(tmp_path, "--reference", "TUBB")
    assert done.returncode != 0 and "reference 'TUBB' is not in column(s) Protein, Gene" in done.stderr


def test_log2_data_a_factor_file_background_and_control_samples(tmp_path):
    log = "Protein,Gene,s1,s2\nP0,GFP,10,12\nP2,PREY,8,8\n"
    done, out = run(tmp_path, "--reference", "GFP", "--input_scale", "log2", table=log)
    assert out.loc["PREY", ["s1", "s2"]].tolist() == [-2, -4]

    (tmp_path / "amounts.tsv").write_text("sample\tnote\tug\ns1\ta\t2\ns2\tb\t4\ns3\tc\t8\n", encoding="utf-8")
    done, out = run(tmp_path, "--input_factors", str(tmp_path / "amounts.tsv"))
    assert done.returncode == 0, done.stderr
    assert out.loc["GFP", ["s1", "s2", "s3"]].tolist() == [50, 50, 50] and out.loc["GAPDH", "s1"] == 5

    # s1 is the empty-bead control: its signal is taken off, then the bait normalises what is left.
    done, out = run(tmp_path, "--background_samples", "s1", "--reference", "GFP")
    assert list(out.columns) == ["Protein", "s2", "s3"]
    assert out.loc["GAPDH", ["s2", "s3"]].tolist() == [30 / 100, 30 / 300] and out.loc["PREY", "s2"] == 0

    done, out = run(tmp_path, "--control_map", '{"s1": ["s2", "s3"]}')
    assert list(out.columns) == ["Protein", "s2", "s3"] and out.loc["GAPDH", ["s2", "s3"]].tolist() == [4, 4]


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["reference-normalization"].runnable
    script = execute.script_for(SKILLS / "reference-normalization")
    assert all(script.flag(p.name) for p in found["reference-normalization"].parameters)
