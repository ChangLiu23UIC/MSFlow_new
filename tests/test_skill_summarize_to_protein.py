"""summarize-to-protein: peptide rows to one row per protein, checked on cases worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "summarize-to-protein/scripts/summarize_to_protein.py")

PEPTIDES = ("Protein,Gene,Peptide,Charge,s1,s2\n"
            "P1,G1,AAAAAAK,2,10,100\n"
            "P1,G1,AAAAAAK,3,10,0\n"        # second charge state of the same peptide
            "P1,G1,GGGGGGR,2,30,300\n"
            "P1,G1,LLLLLLLLK,2,40,\n"
            "P1,G1,CCM(ox)K,2,50,500\n"
            "P2,G2,VVVVVVK,2,7,9\n"
            "P1;P2,G1,SHAREDK,2,1000,1000\n")


def run(tmp_path, *options, table=PEPTIDES):
    (tmp_path / "pep.csv").write_text(table, encoding="utf-8")
    done = subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "pep.csv"), "--output", str(tmp_path / "out.csv"),
                           *options], capture_output=True, text=True)
    return done, (pd.read_csv(tmp_path / "out.csv").set_index("Protein") if done.returncode == 0 else None)


def test_sum_top3_median_and_the_peptide_filters(tmp_path):
    done, out = run(tmp_path)
    assert done.returncode == 0, done.stderr
    assert list(out.columns) == ["Gene", "n_peptides", "s1", "s2"]          # Charge is not taken for a sample
    assert out.loc["P1", ["n_peptides", "s1", "s2"]].tolist() == [4, 140, 900]

    done, out = run(tmp_path, "--method", "topn", "--unique_only")
    # P1 in s1: peptides 20 (two charge states), 30, 40, 50 -> the top three average 40. s2: 100, 300, 500 -> 300.
    assert out.loc["P1", ["s1", "s2"]].tolist() == [40, 300]
    assert out.loc["P2", "s1"] == 7 and "P1;P2" not in out.index

    done, out = run(tmp_path, "--method", "median", "--unique_only", "--unmodified_only", "--min_peptides", "2")
    assert out.loc["P1", ["n_peptides", "s1", "s2"]].tolist() == [3, 30, 200] and "P2" not in out.index

    done, out = run(tmp_path, "--combine", '{"FAMILY": ["P1", "P2"]}', "--unique_only")
    assert out.loc["FAMILY", ["n_peptides", "s1", "s2"]].tolist() == [5, 147, 909]

    done, out = run(tmp_path, "--by", "Accession")
    assert done.returncode != 0 and "Accession" in done.stderr and "Its columns: Protein" in done.stderr


def test_ibaq_counts_the_theoretical_peptides_of_the_fasta(tmp_path):
    # MK | AAAAAAK | PGGGGGR | CCK | LLLLLLLLK : three peptides of 6 to 30 residues when K-P is cut,
    # two (AAAAAAKPGGGGGR and LLLLLLLLK) when it is not.
    (tmp_path / "db.fasta").write_text(">sp|P1|ONE_HUMAN some protein\nMKAAAAAAKPGG\nGGGRCCKLLLLLLLLK\n", encoding="utf-8")
    table = "Protein,Peptide,s1,s2\nsp|P1|ONE_HUMAN,AAAAAAK,100,10\nsp|P1|ONE_HUMAN,LLLLLLLLK,500,20\n"
    done, out = run(tmp_path, "--method", "ibaq", "--input_fasta", str(tmp_path / "db.fasta"), table=table)
    assert done.returncode == 0, done.stderr
    assert out.iloc[0][["n_theoretical_peptides", "s1", "s2"]].tolist() == [3, 200, 10]
    done, out = run(tmp_path, "--method", "ibaq", "--input_fasta", str(tmp_path / "db.fasta"), "--enzyme", "trypsin", table=table)
    assert out.iloc[0][["n_theoretical_peptides", "s1", "s2"]].tolist() == [2, 300, 15]
    done, out = run(tmp_path, "--method", "ibaq", table=table)
    assert done.returncode != 0 and "--input_fasta or --theoretical_peptides_column" in done.stderr


def test_median_polish_of_an_additive_block_and_a_long_table(tmp_path):
    # log2 value = peptide effect (1, 2, 4) + sample effect (10, 11, 13): polish gives median(1, 2, 4) + sample effect.
    rows = [f"P1,pep{i},{2.0 ** (a + 10)},{2.0 ** (a + 11)},{2.0 ** (a + 13)}" for i, a in enumerate((1, 2, 4))]
    done, out = run(tmp_path, "--method", "median_polish", "--log2_output", table="Protein,Peptide,a,b,c\n" + "\n".join(rows) + "\n")
    assert done.returncode == 0, done.stderr
    assert np.allclose(out.loc["P1", ["a", "b", "c"]].astype(float), [12, 13, 15])

    long = "Protein,Peptide,Run,Area\nP1,X,r1,5\nP1,X,r1,6\nP1,Y,r1,1\nP1,X,r2,2\n"
    done, out = run(tmp_path, "--sample_column", "Run", "--value_column", "Area", table=long)
    assert done.returncode == 0, done.stderr
    assert out.loc["P1", ["n_peptides", "r1", "r2"]].tolist() == [2, 12, 2]


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["summarize-to-protein"].runnable
    script = execute.script_for(SKILLS / "summarize-to-protein")
    assert all(script.flag(p.name) for p in found["summarize-to-protein"].parameters)
