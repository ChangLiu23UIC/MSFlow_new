"""ptm-site-summary: counts worked by hand on a six-peptide table."""

import subprocess
import sys

import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "ptm-site-summary/scripts/ptm_site_summary.py")

PEPTIDES = """Modified sequence,Protein,Start,Localization prob,s1,s2
_AAS(ph)PK_,P1,10,0.99,100,0
AAS(ph)PT(ph)K,P1,10,0.6,50,50
GGY(ph)K,P2,5,0.3,0,30
M(ox)GGK,P2,20,,25,10
LLLK,P3,1,,25,10
AAK(ac)S(Phospho (STY))R,P3,7,0.8,0,100
"""


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_peptide_table_counts_sites_residues_enrichment_and_co_modification(tmp_path):
    (tmp_path / "pep.csv").write_text(PEPTIDES, encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "pep.csv", "--output_dir", out, "--table_type", "peptide", "--modification", "ph",
               "--modification2", "ac", "--sample_columns", "s1,s2")
    assert done.returncode == 0, done.stdout + done.stderr
    counts = pd.read_csv(out / "site_counts.csv").set_index("sample")
    # s1 sees the first two peptides (S12 and T14 of P1); s2 sees all but the first; overall S12, T14, Y7, S10
    assert counts.loc["s1"].to_dict() == {"n_sites": 2, "n_proteins": 1, "n_modified_peptides": 2}
    assert counts.loc["s2"].to_dict() == {"n_sites": 4, "n_proteins": 3, "n_modified_peptides": 3}
    assert counts.loc["overall"].to_dict() == {"n_sites": 4, "n_proteins": 3, "n_modified_peptides": 4}
    residues = pd.read_csv(out / "residue_distribution.csv").set_index("residue")
    assert residues["n_sites"].to_dict() == {"S": 2, "T": 1, "Y": 1} and residues.loc["S", "percent"] == 50
    assert pd.read_csv(out / "sites_per_protein.csv").set_index("protein")["n_sites"].to_dict() == {"P1": 2, "P2": 1, "P3": 1}
    assert pd.read_csv(out / "multiplicity.csv").set_index("multiplicity")["n"].to_dict() == {1: 3, 2: 1}
    # S12 takes its best probability 0.99 (I), S10 0.8 (I), T14 0.6 (II), Y7 0.3 (III)
    assert pd.read_csv(out / "localization_classes.csv").set_index("class")["n_sites"].to_dict() == {"I": 2, "II": 1, "III": 1}
    eff = pd.read_csv(out / "enrichment_efficiency.csv").set_index("sample")
    assert eff.loc["s1", ["percent_by_count", "percent_by_intensity"]].tolist() == [50, 75]     # 2 of 4 peptides, 150 of 200
    assert eff.loc["s2", ["percent_by_count", "percent_by_intensity"]].tolist() == [60, 90]     # 3 of 5 peptides, 180 of 200
    co = pd.read_csv(out / "co_modification.csv").iloc[0]
    assert (co["both"], co["only_modification"], co["only_modification2"], co["neither"]) == (1, 3, 0, 2)
    assert (out / "ptm_site_summary.png").stat().st_size > 5000

    done = run("--input", tmp_path / "pep.csv", "--output_dir", out, "--table_type", "peptide", "--modification", "ph", "--class1_only")
    assert done.returncode == 0, done.stdout + done.stderr
    assert pd.read_csv(out / "site_counts.csv")["n_sites"].tolist() == [2]


def test_site_table_reads_the_residue_from_the_site_label_and_names_a_missing_column(tmp_path):
    (tmp_path / "sites.tsv").write_text("Protein\tSite\tLocalization prob\tA\tB\nP1\tS15\t0.75\t5\t0\nP1\tK20\t0.9\t5\t3\nP2\tP2_K7\t1\t0\t3\n",
                                        encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.tsv", "--output_dir", out, "--sample_columns", "A", "B", "--plot_type", "bar")
    assert done.returncode == 0, done.stdout + done.stderr
    assert pd.read_csv(out / "residue_distribution.csv").set_index("residue")["n_sites"].to_dict() == {"K": 2, "S": 1}
    assert pd.read_csv(out / "site_counts.csv")["n_sites"].tolist() == [2, 2, 3]
    # a probability of exactly 0.75 is not above 0.75: class II
    assert pd.read_csv(out / "localization_classes.csv").set_index("class")["n_sites"].to_dict() == {"I": 2, "II": 1, "III": 0}
    done = run("--input", tmp_path / "sites.tsv", "--output_dir", out, "--sample_columns", "A", "C")
    assert done.returncode != 0 and "no column 'C'" in done.stderr


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["ptm-site-summary"].runnable
    script = execute.script_for(SKILLS / "ptm-site-summary")
    assert all(script.flag(p.name) for p in found["ptm-site-summary"].parameters)
