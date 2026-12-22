"""absolute-quantification: AQUA amounts by hand, the calibration line against numpy."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "absolute-quantification/scripts/absolute_quantification.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_light_over_heavy_times_spike_per_mg_and_subunit_stoichiometry(tmp_path):
    (tmp_path / "areas.csv").write_text(
        "Protein,Peptide,Sample,Light Area,Heavy Area\n"
        "RecJ3,AAK,s1,200,100\nRecJ3,CCK,s1,300,100\nRecJ3,AAK,s2,400,200\nRecJ3,CCK,s2,220,100\n"
        "RecJ4,DDK,s1,250,100\nRecJ4,DDK,s2,210,100\n"
        "RNaseJ,EEK,s1,125,100\nRNaseJ,EEK,s2,105,100\n", encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "areas.csv", "--output_dir", out, "--spike_amount", 50, "--sample_amount", '{"s1": 0.05, "s2": 0.1}',
               "--stoichiometry_reference", "RNaseJ")
    assert done.returncode == 0, done.stdout + done.stderr
    amounts = pd.read_csv(out / "absolute_amounts.csv")
    assert amounts["amount"].tolist()[:2] == [2000, 3000] and amounts["unit"][0] == "fmol/mg"     # 200/100 x 50 fmol / 0.05 mg
    proteins = pd.read_csv(out / "protein_amounts.csv").set_index("Protein")
    assert proteins.loc["RecJ3"].tolist() == [2500, 1050] and proteins.loc["RNaseJ"].tolist() == [1250, 525]
    ratio = pd.read_csv(out / "stoichiometry.csv").set_index("Protein")
    assert ratio["mean"].tolist() == [2, 2, 1] and ratio["nearest_integer"].tolist() == [2, 2, 1]

    done = run("--input", tmp_path / "areas.csv", "--output_dir", out)
    assert done.returncode != 0 and "give the spiked amount of the heavy standard" in done.stderr
    done = run("--input", tmp_path / "areas.csv", "--output_dir", out, "--spike_amount", 50, "--heavy_column", "Heavy")
    assert done.returncode != 0 and "no column 'Heavy'" in done.stderr


def test_calibration_curve_back_calculation_and_lloq(tmp_path):
    x = np.array([1, 2, 5, 10, 20, 50], dtype=float)
    y = 2 * x + 0.5 + np.array([0.05, -0.08, 0.1, -0.12, 0.2, -0.15])
    pd.DataFrame({"Concentration": x, "Response": y}).to_csv(tmp_path / "cal.csv", index=False)
    (tmp_path / "wide.tsv").write_text("Peptide\tL a\tH a\tL b\tH b\nAAK\t30.5\t1\t2.6\t2\n", encoding="utf-8")
    out = tmp_path / "out"
    common = ["--input", tmp_path / "wide.tsv", "--input_calibration", tmp_path / "cal.csv", "--output_dir", out,
              "--light_samples", "L a,L b", "--heavy_samples", "H a", "H b"]
    done = run(*common, "--weighting", "1/x")
    assert done.returncode == 0, done.stdout + done.stderr
    curve = pd.read_csv(out / "calibration_curve.csv").iloc[0]
    slope, intercept = np.polyfit(x, y, 1, w=np.sqrt(1 / x))          # polyfit weights multiply the residuals
    assert np.allclose([curve["slope"], curve["intercept"]], [slope, intercept])
    sd = np.sqrt(((y - intercept - slope * x) ** 2).sum() / 4)
    assert np.allclose([curve["LOD"], curve["LLOQ"]], [3.3 * sd / slope, 10 * sd / slope])
    amounts = pd.read_csv(out / "absolute_amounts.csv").set_index("Sample")
    assert np.allclose(amounts["amount"], [(30.5 - intercept) / slope, (1.3 - intercept) / slope])
    assert amounts["below_lloq"].tolist() == [False, True]             # 0.4 is under the LLOQ of about 0.8
    points = pd.read_csv(out / "calibration_points.csv")
    assert np.allclose(points["accuracy_percent"], 100 * (y - intercept) / slope / x) and (out / "calibration_curve.png").stat().st_size > 5000

    # every level is within 20% of nominal, so the lowest standard is the LLOQ; values under it are left empty
    done = run(*common, "--lloq_method", "lowest_standard", "--below_lloq", "blank")
    assert done.returncode == 0, done.stdout + done.stderr
    assert pd.read_csv(out / "calibration_curve.csv")["LLOQ"][0] == 1
    assert pd.read_csv(out / "absolute_amounts.csv")["amount"].isna().tolist() == [False, True]


def test_ibaq_share_of_protein_mass(tmp_path):
    (tmp_path / "ibaq.csv").write_text("Protein,Mol. weight [kDa],iBAQ s1,iBAQ s2\nA,100,10,20\nB,50,30,20\n", encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "ibaq.csv", "--output_dir", out, "--mode", "ibaq", "--sample_columns", "iBAQ s1,iBAQ s2",
               "--stoichiometry_reference", "A")
    assert done.returncode == 0, done.stdout + done.stderr
    assert pd.read_csv(out / "mass_share.csv").set_index("Protein")["iBAQ s1"].tolist() == [40, 60]    # 1000 and 1500 of 2500
    assert pd.read_csv(out / "molar_share.csv").set_index("Protein")["iBAQ s1"].tolist() == [25, 75]
    assert pd.read_csv(out / "stoichiometry.csv").set_index("Protein").loc["B", ["iBAQ s1", "iBAQ s2"]].tolist() == [3, 1]


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["absolute-quantification"].runnable
    script = execute.script_for(SKILLS / "absolute-quantification")
    assert all(script.flag(p.name) for p in found["absolute-quantification"].parameters)
