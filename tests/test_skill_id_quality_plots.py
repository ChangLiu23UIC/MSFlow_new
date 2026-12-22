"""id-quality-plots: panels worked by hand on a handful of peptides, and the skipped ones say why."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "id-quality-plots/scripts/id_quality_plots.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def net_charge(sequence, ph):
    """Henderson-Hasselbalch charge with the Bjellqvist pK values, written out apart from the script."""
    plus = {"K": 10.0, "R": 12.0, "H": 5.98}
    minus = {"D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0}
    charge = 1 / (1 + 10 ** (ph - 7.5)) - 1 / (1 + 10 ** (3.55 - ph))
    charge += sum(sequence.count(a) / (1 + 10 ** (ph - pk)) for a, pk in plus.items())
    return charge - sum(sequence.count(a) / (1 + 10 ** (pk - ph)) for a, pk in minus.items())


def test_panels_from_a_psm_table_and_a_protein_table(tmp_path):
    psm = pd.DataFrame({
        "Spectrum File": ["f1", "f1", "f1", "f1", "f2", "f2", "f2"],
        "Peptide": ["AAK", "n[42]AAK", "AKAAR", "GGGG", "AKPGR", "AKAAR", "DEDEK"],
        "Charge": [2, 2, 2, 3, 2, 3, 2],
        "Mass error [ppm]": [-1.0, 0.0, 1.0, 2.0, 3.0, 0.5, 0.5],
        "Protein": ["P1", "P1", "P1", "P3", "P2", "P1", "P2"]})
    psm.to_csv(tmp_path / "psm.tsv", sep="\t", index=False)
    pd.DataFrame({"Protein": ["P1", "P2", "P3"], "Coverage": [12.0, 48.0, 51.0], "c1": [10.0, 9, 0], "c2": [20.0, 10, 5], "c3": [None, 11, 5]}
                 ).to_csv(tmp_path / "protein.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "psm.tsv", "--input_protein", tmp_path / "protein.tsv", "--output_dir", out,
               "--group_dict", json.dumps({"control": ["c1", "c2", "c3"]}))
    assert done.returncode == 0, done.stdout + done.stderr
    report = pd.read_csv(out / "panels_report.csv").set_index("panel")
    assert report.loc["molecular_weight", "status"] == "skipped" and "--mw_column" in report.loc["molecular_weight", "detail"]
    assert list(report.index[report["status"] == "drawn"]) == ["peptide_length", "missed_cleavages", "mass_error", "charge",
                                                               "peptides_per_protein", "coverage", "cv", "gravy", "pi"]
    assert all((out / f"{p}.png").stat().st_size > 3000 for p in report.index[report["status"] == "drawn"])

    props = pd.read_csv(out / "peptide_properties.csv").set_index("sequence")
    assert list(props.index) == ["AAK", "AKAAR", "GGGG", "AKPGR", "DEDEK"]          # the acetylated AAK is the same peptide
    assert dict(props["missed_cleavages"]) == {"AAK": 0, "AKAAR": 1, "GGGG": 0, "AKPGR": 0, "DEDEK": 0}   # K before P is not a site
    assert np.isclose(props.loc["AAK", "gravy"], (1.8 + 1.8 - 3.9) / 3) and np.isclose(props.loc["GGGG", "gravy"], -0.4)
    assert np.isclose(props.loc["GGGG", "pi"], (7.5 + 3.55) / 2)                    # only the two ends carry charge
    assert all(abs(net_charge(s, props.loc[s, "pi"])) < 1e-6 for s in props.index)
    assert props.loc["DEDEK", "pi"] < 4.5 < 9 < props.loc["AKAAR", "pi"]

    lengths = pd.read_csv(out / "peptide_length.csv")
    assert list(lengths["length"]) == [3, 4, 5] and list(lengths["n_peptides"]) == [1, 1, 3]
    missed = pd.read_csv(out / "missed_cleavages.csv")
    f1 = missed[missed["sample"] == "f1"].set_index("missed_cleavages")
    assert f1.loc["0", "n_peptides"] == 2 and f1.loc["1", "n_peptides"] == 1 and np.isclose(f1.loc["0", "percent"], 66.67)
    assert list(pd.read_csv(out / "charge.csv")["n_rows"]) == [5, 2]
    per_protein = pd.read_csv(out / "peptides_per_protein.csv")
    assert list(per_protein["n_proteins"][:3]) == [1, 2, 0]                         # P3 has one peptide; P1 and P2 two each
    assert list(per_protein["cumulative_percent"][:2]) == [33.33, 100.0]
    coverage = pd.read_csv(out / "coverage.csv").set_index("bin_left")["count"]
    assert coverage[10.0] == 1 and coverage[45.0] == 1 and coverage[50.0] == 1 and coverage.sum() == 3
    cv = pd.read_csv(out / "cv.csv").set_index("Protein")["CV_control"]
    assert np.isclose(cv["P1"], 100 * np.std([10, 20], ddof=1) / 15) and np.isclose(cv["P2"], 10.0)
    assert np.isclose(cv["P3"], 0.0)                                                # the zero is a missing value: 5 and 5 remain

    done = run("--input", tmp_path / "psm.tsv", "--panels", "missed_cleavages", "--cleavage_rule", "trypsin_p", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert pd.read_csv(out / "peptide_properties.csv").set_index("sequence").loc["AKPGR", "missed_cleavages"] == 1


def test_quality_plots_say_when_nothing_can_be_drawn_and_fit_the_executor(tmp_path):
    (tmp_path / "t.csv").write_text("Accession,Score\nP1,10\n", encoding="utf-8")
    done = run("--input", tmp_path / "t.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no panel could be drawn" in done.stderr and "Accession, Score" in done.stderr
    assert "skipped  coverage: no coverage column" in done.stdout
    found = skills.load(SKILLS)
    assert found["id-quality-plots"].runnable
    script = execute.script_for(SKILLS / "id-quality-plots")
    assert all(script.flag(p.name) for p in found["id-quality-plots"].parameters)
    assert "--panels" in script.lists
