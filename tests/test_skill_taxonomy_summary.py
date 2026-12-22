"""taxonomy-summary: lowest common ancestors and biomass shares worked by hand on five peptides."""

import subprocess
import sys

import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "taxonomy-summary/scripts/taxonomy_summary.py")

PEPTIDES = """Peptide,Taxon,Function,s1,s2
A,Bacteria;Firmicutes;Lactobacillus,F1,10,0
B,Bacteria;Firmicutes;Lactobacillus|Bacteria;Firmicutes;Clostridium,F1,20,10
C,Bacteria;Bacteroidetes;Bacteroides,F2,30,30
D,Bacteria;Firmicutes;Clostridium|Bacteria;Bacteroidetes;Bacteroides,F2,40,60
E,,F1,100,100
"""


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_lca_biomass_share_and_taxon_function_table(tmp_path):
    (tmp_path / "pep.csv").write_text(PEPTIDES, encoding="utf-8")
    out = tmp_path / "out"
    common = ["--input", tmp_path / "pep.csv", "--output_dir", out, "--ranks", "superkingdom phylum genus"]
    done = run(*common, "--plot_rank", "phylum", "--function_column", "Function")
    assert done.returncode == 0, done.stdout + done.stderr
    lca = pd.read_csv(out / "peptide_taxonomy.csv", keep_default_na=False).set_index("Peptide")
    # B's two genera agree up to the phylum; D's two lineages agree only on the superkingdom; E has no taxon
    assert lca["lca_rank"].to_dict() == {"A": "genus", "B": "phylum", "C": "genus", "D": "superkingdom", "E": ""}
    assert lca["lca_taxon"].to_dict() == {"A": "Lactobacillus", "B": "Firmicutes", "C": "Bacteroides", "D": "Bacteria", "E": ""}
    share = pd.read_csv(out / "taxon_share.csv").set_index(["rank", "taxon"])
    assert share.loc[("phylum", "Firmicutes"), ["n_peptides", "s1", "s2"]].tolist() == [2, 50, 25]        # A + B = 30 of 60; 10 of 40
    assert share.loc[("genus", "Lactobacillus"), ["s1", "s2"]].tolist() == [25, 0]                        # A = 10 of 40; B is not genus-specific
    assert share.loc[("superkingdom", "Bacteria"), ["s1", "s2"]].tolist() == [100, 100]
    intensity = pd.read_csv(out / "taxon_intensity.csv").set_index(["rank", "taxon"])
    assert intensity.loc[("phylum", "Bacteroidetes"), ["s1", "s2"]].tolist() == [30, 30]
    bar = pd.read_csv(out / "taxonomy_stacked_bar.csv").set_index("taxon")
    assert bar["s2"].to_dict() == {"Bacteroidetes": 75, "Firmicutes": 25} and (out / "taxonomy_stacked_bar.png").stat().st_size > 5000
    function = pd.read_csv(out / "taxon_function.csv").set_index(["taxon", "function"])
    assert function[["s1", "s2"]].to_dict("index") == {("Bacteroidetes", "F2"): {"s1": 30, "s2": 30}, ("Firmicutes", "F1"): {"s1": 30, "s2": 10}}

    done = run(*common, "--share_of", "all", "--top_n", 1, "--plot_rank", "genus")
    assert done.returncode == 0, done.stdout + done.stderr
    share = pd.read_csv(out / "taxon_share.csv").set_index(["rank", "taxon"])
    assert share.loc[("superkingdom", "Bacteria"), ["s1", "s2"]].tolist() == [50, 50]                     # 100 of all 200
    assert pd.read_csv(out / "taxonomy_stacked_bar.csv")["taxon"].tolist() == ["Bacteroides", "Other"]

    done = run(*common[:4], "--ranks", "superkingdom", "phylum")
    assert done.returncode != 0 and "a lineage has 3 levels but --ranks names 2" in done.stderr


def test_lineage_table_with_rank_columns_and_several_rows_per_peptide(tmp_path):
    (tmp_path / "pep.tsv").write_text("Peptide\tmouse\thuman\nAAK\t5\t1\nCCK\t3\t9\nDDK\t2\t2\n", encoding="utf-8")
    (tmp_path / "lin.csv").write_text("Peptide,species\nAAK,Mus musculus\nCCK,Homo sapiens\nDDK,Mus musculus\nDDK,Homo sapiens\n", encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "pep.tsv", "--input_lineage", tmp_path / "lin.csv", "--output_dir", out, "--rank_columns", "species")
    assert done.returncode == 0, done.stdout + done.stderr
    lca = pd.read_csv(out / "peptide_taxonomy.csv", keep_default_na=False).set_index("Peptide")
    assert lca["lca_taxon"].to_dict() == {"AAK": "Mus musculus", "CCK": "Homo sapiens", "DDK": ""} and lca.loc["DDK", "n_lineages"] == 2
    share = pd.read_csv(out / "taxon_share.csv").set_index("taxon")
    assert share.loc["Mus musculus", ["mouse", "human"]].tolist() == [62.5, 10]                           # 5 of 8; 1 of 10: the shared peptide is left out


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["taxonomy-summary"].runnable
    script = execute.script_for(SKILLS / "taxonomy-summary")
    assert all(script.flag(p.name) for p in found["taxonomy-summary"].parameters)
