"""The gsea skill: preranked GSEA and per-sample scores against a GMT file written here (no network)."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "gsea/scripts/gsea.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def enrichment_score(scores, in_set, weight=1.0):
    """The GSEA statistic by its definition (Subramanian 2005): the largest deviation from zero of
    a running sum that steps up by |score|^weight / total at a hit and down by 1 / misses otherwise."""
    up = np.where(in_set, np.abs(scores) ** weight, 0.0)
    running = np.cumsum(up / up.sum() - (~in_set) / (~in_set).sum())
    return running[np.argmax(np.abs(running))], running


def make(tmp_path):
    rng = np.random.default_rng(1)
    genes = [f"G{i}" for i in range(120)]
    fold = np.sort(rng.normal(size=120))[::-1]
    order = rng.permutation(120)                      # the table is not sorted: the script must rank it
    table = pd.DataFrame({"Protein": [f"P{i}" for i in order], "Gene": np.array(genes)[order], "log2FC": fold[order],
                          "p_value": 10.0 ** -np.abs(fold[order])})
    table.to_csv(tmp_path / "deg.csv", index=False)
    sets = {"TOP": genes[:12], "BOTTOM": genes[-12:], "MIXED": genes[3:120:9] + ["NOT_MEASURED"], "SMALL": genes[:3]}
    (tmp_path / "sets.gmt").write_text("".join(f"{name}\tna\t" + "\t".join(members) + "\n" for name, members in sets.items()), encoding="utf-8")
    return genes, fold, sets


def test_prerank_gives_the_enrichment_score_of_the_definition(tmp_path):
    genes, fold, sets = make(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "deg.csv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", out,
               "--min_size", 5, "--permutations", 200, "--n_enrichment_plots", 2, "--create_dot_plot")
    assert done.returncode == 0, done.stdout + done.stderr
    results = pd.read_csv(out / "gsea_results.csv").set_index("Term")
    assert set(results.index) == {"TOP", "BOTTOM", "MIXED"}              # SMALL has 3 genes, under min_size
    for name in results.index:
        expected, _ = enrichment_score(fold, np.isin(genes, sets[name]))
        assert abs(results.loc[name, "ES"] - expected) < 1e-9
    assert results.loc["MIXED", "set_size"] == 14 and results.loc["MIXED", "matched_size"] == 13
    assert results.loc["TOP", "NES"] > 0 > results.loc["BOTTOM", "NES"]
    assert results.loc["TOP", "direction"] == "Up" and results.loc["TOP", "significant"]
    assert results.loc["TOP", "adj_p_value"] < 0.05 and results.loc["MIXED", "p_value"] > 0.05
    assert results.loc["TOP", "leading_edge_genes"].split(";") == genes[:12]   # all hits come before the peak
    ranked = pd.read_csv(out / "ranked_list.csv")
    assert list(ranked["gene"]) == genes
    curve = pd.read_csv(out / "enrichment_TOP.csv")
    assert np.allclose(curve["running_es"], enrichment_score(fold, np.isin(genes, sets["TOP"]))[1])
    for name in ("gsea_nes_barplot.png", "gsea_nes_barplot.csv", "gsea_dot_plot.png", "enrichment_TOP.png", "enrichment_BOTTOM.png"):
        assert (out / name).stat().st_size > 0
    again = run("--input", tmp_path / "deg.csv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", tmp_path / "again",
                "--min_size", 5, "--permutations", 200, "--n_enrichment_plots", 0)
    assert again.returncode == 0
    assert (tmp_path / "again/gsea_results.csv").read_text() == (out / "gsea_results.csv").read_text()   # same seed, same result


def test_signed_p_ranks_by_direction_times_minus_log10_p(tmp_path):
    genes, fold, _ = make(tmp_path)
    done = run("--input", tmp_path / "deg.csv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", tmp_path / "out",
               "--min_size", 5, "--permutations", 50, "--rank_by", "signed_p", "--n_enrichment_plots", 0)
    assert done.returncode == 0, done.stdout + done.stderr
    ranked = pd.read_csv(tmp_path / "out/ranked_list.csv").set_index("gene")["score"]
    assert np.allclose(ranked[genes].values, np.sign(fold) * np.abs(fold))     # p was written as 10^-|log2FC|


def test_ssgsea_and_gsva_score_each_sample(tmp_path):
    genes, fold, sets = make(tmp_path)
    rng = np.random.default_rng(2)
    matrix = pd.DataFrame(rng.normal(20, 0.2, size=(120, 4)), columns=["a1", "a2", "b1", "b2"])
    matrix.loc[:11, ["b1", "b2"]] += 4                # the TOP set is high in the b samples
    matrix.loc[108:, ["b1", "b2"]] -= 4               # and the BOTTOM set low
    matrix.insert(0, "Gene", genes)
    matrix.to_csv(tmp_path / "matrix.tsv", sep="\t", index=False)
    for method, name in (("ssgsea", "ssgsea_scores"), ("gsva", "gsva_scores")):
        out = tmp_path / method
        done = run("--input", tmp_path / "matrix.tsv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", out, "--method", method, "--min_size", 5)
        assert done.returncode == 0, done.stdout + done.stderr
        scores = pd.read_csv(out / f"{name}.csv").set_index("Term")
        assert list(scores.columns) == ["a1", "a2", "b1", "b2"] and set(scores.index) == {"TOP", "BOTTOM", "MIXED"}
        assert scores.loc["TOP", ["b1", "b2"]].min() > scores.loc["TOP", ["a1", "a2"]].max()
        assert scores.loc["BOTTOM", ["b1", "b2"]].max() < scores.loc["BOTTOM", ["a1", "a2"]].min()
        assert (out / f"{name}_heatmap.png").stat().st_size > 0 and (out / f"{name}_heatmap.csv").is_file()
    # in b1 every TOP gene outranks every other gene, so the unweighted running sum climbs to 1 and falls back
    # linearly: summed over the 120 ranks (Barbie 2009) that is 12 * 13 / 24 + 108 * 107 / 216 = 60
    out = tmp_path / "unweighted"
    done = run("--input", tmp_path / "matrix.tsv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", out, "--method", "ssgsea",
               "--min_size", 5, "--weight", 0)
    assert done.returncode == 0, done.stdout + done.stderr
    raw = pd.read_csv(out / "ssgsea_raw_scores.csv").set_index("Term")
    assert abs(raw.loc["TOP", "b1"] - 60) < 1e-6 and abs(raw.loc["BOTTOM", "b1"] + 60) < 1e-6


def test_errors_name_what_is_wrong_and_the_parameters_are_flags(tmp_path):
    make(tmp_path)
    done = run("--input", tmp_path / "deg.csv", "--input_gmt", tmp_path / "sets.gmt", "--output_dir", tmp_path / "out", "--gene_column", "Symbol")
    assert done.returncode != 0 and "no column 'Symbol'" in done.stderr and "log2FC" in done.stderr
    done = run("--input", tmp_path / "deg.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "--input_gmt" in done.stderr
    found = skills.load(SKILLS)
    assert found["gsea"].runnable
    script = execute.script_for(SKILLS / "gsea")
    assert all(script.flag(p.name) for p in found["gsea"].parameters)
