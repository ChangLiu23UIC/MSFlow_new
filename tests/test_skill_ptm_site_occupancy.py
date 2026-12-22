"""ptm-site-occupancy: occupancy by hand, protein-corrected change against scipy."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "ptm-site-occupancy/scripts/ptm_site_occupancy.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_occupancy_is_modified_over_modified_plus_unmodified(tmp_path):
    (tmp_path / "pep.csv").write_text(
        "Peptide,Site,Modification,s1,s2\n"
        "AAS(ph)PK,P1_S3,Phospho,30,10\n"
        "KAAS(ph)PK,P1_S3,Phospho,10,\n"
        "AASPK,P1_S3,,60,90\n"
        "GGT(ph)K,P2_T3,Phospho,5,5\n"            # no unmodified counterpart
        "LLY(ph)R,P3_Y3,Phospho,0,20\n"
        "LLYR,P3_Y3,Unmodified,0,20\n", encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "pep.csv", "--output_dir", out, "--modified_column", "Modification", "--sample_columns", "s1 s2")
    assert done.returncode == 0, done.stdout + done.stderr
    occ = pd.read_csv(out / "occupancy.csv").set_index("Site")
    assert occ.loc["P1_S3"].tolist() == [0.4, 0.1]                    # 40/(40+60), 10/(10+90)
    assert occ.loc["P2_T3"].isna().all()                              # not 100%: nothing to compare with
    assert np.isnan(occ.loc["P3_Y3", "s1"]) and occ.loc["P3_Y3", "s2"] == 0.5
    summary = pd.read_csv(out / "occupancy_summary.csv").set_index("Site")
    assert summary.loc["P1_S3", "mean_occupancy_percent"] == 25 and summary.loc["P1_S3", "modified_percent_of_unmodified"] == 100 * 50 / 150
    assert (out / "occupancy.png").stat().st_size > 5000

    done = run("--input", tmp_path / "pep.csv", "--output_dir", out, "--mode", "relative_to_reference", "--modified_column", "Modification",
               "--sample_columns", "s1,s2", "--reference_sample", "s2")
    assert done.returncode == 0, done.stdout + done.stderr
    rel = pd.read_csv(out / "relative_to_reference.csv").set_index("Site")
    assert rel.loc["P1_S3"].tolist() == [4, 1] and rel.loc["ALL"].tolist() == [45 / 35, 1]

    done = run("--input", tmp_path / "pep.csv", "--output_dir", out, "--modified_column", "Modification", "--modified_label", "Acetyl",
               "--sample_columns", "s1 s2")
    assert done.returncode != 0 and "marks 0 of 6 rows as modified" in done.stderr


def test_olsen_occupancy_from_three_ratios(tmp_path):
    # state 1: 1 modified + 6 unmodified; state 2: 4 modified + 3 unmodified. Ratios x = 4, y = 0.5, z = 1.
    (tmp_path / "r.csv").write_text("Site,x,y,z\nA,4,0.5,1\nB,2,3,1\n", encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "r.csv", "--output_dir", out, "--mode", "olsen", "--modified_ratio_column", "x",
               "--unmodified_ratio_column", "y", "--protein_ratio_column", "z")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(out / "occupancy_from_ratios.csv").set_index("Site")
    assert np.allclose(got.loc["A", ["occupancy_state1", "occupancy_state2"]].astype(float), [1 / 7, 4 / 7])
    assert not got.loc["B", "solvable"] and np.isnan(got.loc["B", "occupancy_state1"])   # protein ratio outside both peptide ratios


def test_site_change_is_corrected_for_the_protein_and_tested(tmp_path):
    rng = np.random.default_rng(1)
    site = pd.DataFrame(2 ** rng.normal(20, 1, (5, 6)), columns=["c1", "c2", "c3", "t1", "t2", "t3"])
    site.insert(0, "Site", [f"S{n}" for n in range(5)])
    site.insert(0, "Protein", ["P1", "P1", "P2", "P3", "P9"])        # P9 is not in the protein table
    protein = pd.DataFrame(2 ** rng.normal(22, 1, (3, 6)), columns=["c1", "c2", "c3", "t1", "t2", "t3"])
    protein.insert(0, "Protein", ["P1", "P2", "P3"])
    site.to_csv(tmp_path / "site.csv", index=False)
    protein.to_csv(tmp_path / "protein.tsv", index=False, sep="\t")
    out = tmp_path / "out"
    common = ["--input", tmp_path / "site.csv", "--input_protein", tmp_path / "protein.tsv", "--output_dir", out, "--mode", "protein_corrected",
              "--group1_samples", "c1 c2 c3", "--group2_samples", "t1", "t2", "t3"]
    done = run(*common, "--test", "welch")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(out / "site_vs_protein.csv")
    s = np.log2(site.iloc[:, 2:].values)
    p = np.log2(protein.set_index("Protein").reindex(site["Protein"]).values)
    assert np.allclose(got["site_log2FC"], s[:, 3:].mean(1) - s[:, :3].mean(1))
    assert np.allclose(got["log2FC"][:4], (s[:, 3:].mean(1) - s[:, :3].mean(1) - p[:, 3:].mean(1) + p[:, :3].mean(1))[:4])
    assert np.allclose(got["p_value"][:4], stats.ttest_ind((s - p)[:4, 3:], (s - p)[:4, :3], axis=1, equal_var=False).pvalue)
    assert got.iloc[4][["log2FC", "p_value", "adj_p_value"]].isna().all() and list(got.columns[:2]) == ["Protein", "Site"]

    done = run(*common, "--test", "paired")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(out / "site_vs_protein.csv")
    assert np.allclose(got["p_value"][:4], stats.ttest_rel(s[:4, 3:] - s[:4, :3], p[:4, 3:] - p[:4, :3], axis=1).pvalue)

    done = run(*common[:-6], "--group1_samples", "c1 c2 c3", "--group2_samples", "t1 t2 nope")
    assert done.returncode != 0 and "the site table has no column 't1 t2 nope'" in done.stderr


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["ptm-site-occupancy"].runnable
    script = execute.script_for(SKILLS / "ptm-site-occupancy")
    assert all(script.flag(p.name) for p in found["ptm-site-occupancy"].parameters)
