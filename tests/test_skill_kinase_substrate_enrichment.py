"""The kinase-substrate-enrichment skill: KSEA z-scores checked against the formula worked out here."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "kinase-substrate-enrichment/scripts/kinase_substrate_enrichment.py")

# gene, site, log2FC
SITES = [("AAA", "S10", 2.0), ("AAA", "T20", 1.5), ("BBB", "S5", 1.0), ("CCC", "Y7", 2.5),
         ("DDD", "S1", -1.0), ("EEE", "S2", -2.0), ("FFF", "T3", -1.5), ("GGG", "S4", 0.0),
         ("HHH", "S9", 0.5), ("III", "S8", -0.5)]
LINKS = [("KinUp", "AAA", "S10"), ("KinUp", "AAA", "T20"), ("KinUp", "CCC", "Y7"), ("KinUp", "ZZZ", "S99"),
         ("KinDown", "DDD", "S1"), ("KinDown", "EEE", "S2"), ("KinDown", "FFF", "T3"),
         ("KinFew", "GGG", "S4"), ("KinFew", "HHH", "S9")]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def expected(substrate_values, all_values):
    return (np.mean(substrate_values) - np.mean(all_values)) * np.sqrt(len(substrate_values)) / np.std(all_values, ddof=1)


def test_z_scores_follow_the_ksea_formula(tmp_path):
    sites = pd.DataFrame(SITES, columns=["Gene", "Site", "log2FC"])
    sites["Gene"] = sites["Gene"].str.lower()                         # gene names are matched without regard to case
    sites.loc[1, "Site"] = "Thr20"
    sites = pd.concat([sites, pd.DataFrame({"Gene": ["bbb", "bbb"], "Site": ["S5", "S5"], "log2FC": [0.0, 2.0]})])   # S5 three times: mean 1.0
    sites["s1"] = sites["log2FC"] * 2
    sites["s2"] = -sites["log2FC"]
    sites.to_csv(tmp_path / "sites.csv", index=False)
    pd.DataFrame(LINKS, columns=["kinase", "substrate", "site"]).to_csv(tmp_path / "ks.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.csv", "--input_kinase_substrate", tmp_path / "ks.csv", "--output_dir", out,
               "--min_substrates", 3, "--sample_columns", "s1,s2")
    assert done.returncode == 0, done.stdout + done.stderr
    results = pd.read_csv(out / "ksea_results.csv").set_index("Kinase")
    everything = [v for _, _, v in SITES]
    assert list(results.index) == ["KinUp", "KinDown"]                # KinFew has two substrates, under the minimum
    z_up, z_down = expected([2.0, 1.5, 2.5], everything), expected([-1.0, -2.0, -1.5], everything)
    assert abs(results.loc["KinUp", "z_score"] - z_up) < 1e-9 and abs(results.loc["KinDown", "z_score"] - z_down) < 1e-9
    assert results.loc["KinUp", "n_substrates"] == 3 and abs(results.loc["KinUp", "mean_log2FC"] - 2.0) < 1e-12
    p = [2 * norm.sf(abs(z_up)), 2 * norm.sf(abs(z_down))]
    assert np.allclose(results["p_value"], p) and np.allclose(results["adj_p_value"], multipletests(p, method="fdr_bh")[1])
    assert results.loc["KinUp", "substrates"] == "AAA_S10;AAA_T20;CCC_Y7"
    assert list(results["direction"]) == ["Up", "Down"] and results["significant"].all()
    links = pd.read_csv(out / "ksea_kinase_substrate_links.csv")
    assert len(links) == 8 and "ZZZ" not in set(links["Gene"])
    per_sample = pd.read_csv(out / "ksea_sample_scores.csv").set_index("Kinase")
    assert abs(per_sample.loc["KinUp", "s1"] - z_up) < 1e-9           # doubling every value leaves z unchanged
    assert abs(per_sample.loc["KinUp", "s2"] + z_up) < 1e-9           # and changing the sign flips it
    for name in ("ksea_barplot.png", "ksea_barplot.csv", "ksea_sample_scores.png"):
        assert (out / name).stat().st_size > 0

    one = run("--input", tmp_path / "sites.csv", "--input_kinase_substrate", tmp_path / "ks.csv", "--output_dir", tmp_path / "one",
              "--min_substrates", 3, "--tail", "one-sided")
    assert one.returncode == 0, one.stdout + one.stderr
    assert np.allclose(pd.read_csv(tmp_path / "one/ksea_results.csv")["p_value"], [norm.sf(abs(z_up)), norm.sf(abs(z_down))])


def test_phosphositeplus_file_with_separate_residue_and_position(tmp_path):
    sites = pd.DataFrame(SITES, columns=["Gene", "Site", "log2FC"])
    sites["Amino acid"], sites["Position"] = sites["Site"].str[0], sites["Site"].str[1:].astype(float)
    sites.drop(columns="Site").to_csv(tmp_path / "sites.tsv", sep="\t", index=False)
    header = "GENE\tKINASE\tKIN_ACC_ID\tKIN_ORGANISM\tSUBSTRATE\tSUB_GENE_ID\tSUB_ACC_ID\tSUB_GENE\tSUB_ORGANISM\tSUB_MOD_RSD\n"
    rows = "".join(f"{k.upper()}\t{k} protein\tQ1\thuman\t{s} protein\t1\tP1\t{s}\thuman\t{r}\n" for k, s, r in LINKS)
    rows += "KINUP\tKinUp protein\tQ1\tmouse\tEee protein\t1\tP1\tEEE\tmouse\tS2\n"      # a mouse pair: left out for human
    (tmp_path / "Kinase_Substrate_Dataset").write_text("010125\nData from PhosphoSitePlus, see the licence\n\n" + header + rows, encoding="utf-8")
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.tsv", "--input_kinase_substrate", tmp_path / "Kinase_Substrate_Dataset", "--output_dir", out,
               "--min_substrates", 3, "--residue_column", "Amino acid", "--position_column", "Position", "--organism", "human")
    assert done.returncode == 0, done.stdout + done.stderr
    results = pd.read_csv(out / "ksea_results.csv").set_index("Kinase")
    assert abs(results.loc["KINUP", "z_score"] - expected([2.0, 1.5, 2.5], [v for _, _, v in SITES])) < 1e-9
    assert results.loc["KINUP", "n_substrates"] == 3


def test_errors_name_what_is_wrong_and_the_parameters_are_flags(tmp_path):
    pd.DataFrame(SITES, columns=["Gene", "Site", "log2FC"]).to_csv(tmp_path / "sites.csv", index=False)
    pd.DataFrame(LINKS, columns=["kinase", "substrate", "site"]).to_csv(tmp_path / "ks.csv", index=False)
    done = run("--input", tmp_path / "sites.csv", "--input_kinase_substrate", tmp_path / "ks.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no kinase has 5 or more substrate sites" in done.stderr and "the most is 3" in done.stderr
    done = run("--input", tmp_path / "sites.csv", "--input_kinase_substrate", tmp_path / "sites.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "is not a kinase-substrate table" in done.stderr
    found = skills.load(SKILLS)
    assert found["kinase-substrate-enrichment"].runnable
    script = execute.script_for(SKILLS / "kinase-substrate-enrichment")
    assert all(script.flag(p.name) for p in found["kinase-substrate-enrichment"].parameters)
