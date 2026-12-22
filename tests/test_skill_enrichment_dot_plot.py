"""enrichment-dot-plot: the plotted table holds the top terms and their -log10 p, as worked by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "enrichment-dot-plot/scripts/enrichment_dot_plot.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def results(tmp_path):
    """Columns as pathway-enrichment (gseapy / Enrichr) writes them."""
    rows = [("Ribosome", 1e-8, "12/150", "A_vs_B", "Up"), ("Spliceosome", 1e-4, "8/130", "A_vs_B", "Up"),
            ("Proteasome", 0.01, "5/45", "A_vs_B", "Up"), ("Autophagy", 0.2, "2/140", "A_vs_B", "Up"),
            ("Glycolysis", 1e-5, "9/67", "A_vs_B", "Down"), ("TCA cycle", 0.001, "6/30", "A_vs_B", "Down"),
            ("Ribosome", 1e-3, "7/150", "C_vs_B", "Up"), ("Lysosome", 1e-6, "10/128", "C_vs_B", "Up")]
    table = pd.DataFrame(rows, columns=["Term", "Adjusted P-value", "Overlap", "comparison", "direction"])
    table.insert(1, "P-value", table["Adjusted P-value"] / 10)
    table.to_csv(tmp_path / "enrichment.csv", index=False)


def test_mirror_bar_and_dot_of_one_comparison(tmp_path):
    results(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "enrichment.csv", "--kind", "mirror", "--comparison", "A_vs_B", "--top_n", "2", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    plotted = pd.read_csv(out / "enrichment_plot_data.csv")
    assert list(plotted["term"]) == ["Ribosome", "Spliceosome", "Glycolysis", "TCA cycle"]      # two up, two down; Proteasome is third
    assert np.allclose(plotted["signed_neg_log10_p"], [8, 4, -5, -3])                           # the adjusted column, not P-value
    assert list(plotted["count"]) == [12, 8, 9, 6] and np.isclose(plotted["ratio"][0], 12 / 150)
    assert (out / "enrichment_plot.png").stat().st_size > 5000

    done = run("--input", tmp_path / "enrichment.csv", "--kind", "dot", "--comparison", "A_vs_B", "--p_column", "P-value",
               "--p_cutoff", "0.03", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    plotted = pd.read_csv(out / "enrichment_plot_data.csv")
    assert set(plotted["term"]) == {"Ribosome", "Spliceosome", "Proteasome", "Glycolysis", "TCA cycle", "Autophagy"}   # raw p 0.02 passes
    assert np.allclose(plotted["neg_log10_p"], -np.log10(plotted["P-value"]))

    done = run("--input", tmp_path / "enrichment.csv", "--kind", "bar", "--output_dir", out)
    assert done.returncode != 0 and "holds 2 comparisons (A_vs_B, C_vs_B)" in done.stderr


def test_heatmap_and_dots_across_comparisons(tmp_path):
    results(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "enrichment.csv", "--kind", "heatmap", "--top_n", "1", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    cells = pd.read_csv(out / "enrichment_plot_data.csv")
    # the top term of each column: Ribosome (A up), Glycolysis (A down), Lysosome (C up); Ribosome also passes in C up
    assert sorted(zip(cells["term"], cells["comparison"], cells["direction"])) == [
        ("Glycolysis", "A_vs_B", "down"), ("Lysosome", "C_vs_B", "up"), ("Ribosome", "A_vs_B", "up"), ("Ribosome", "C_vs_B", "up")]
    done = run("--input", tmp_path / "enrichment.csv", "--kind", "dot", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    assert len(pd.read_csv(out / "enrichment_plot_data.csv")) == 7                              # every row but Autophagy (0.2)


def test_enrichment_plot_says_what_is_missing_and_fits_the_executor(tmp_path):
    (tmp_path / "e.csv").write_text("Pathway,score\nRibosome,3\n", encoding="utf-8")
    done = run("--input", tmp_path / "e.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no p column found" in done.stderr and "Pathway, score" in done.stderr
    (tmp_path / "e.csv").write_text("Pathway,FDR\nRibosome,0.3\n", encoding="utf-8")
    done = run("--input", tmp_path / "e.csv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "the smallest is 0.3" in done.stderr
    found = skills.load(SKILLS)
    assert found["enrichment-dot-plot"].runnable
    script = execute.script_for(SKILLS / "enrichment-dot-plot")
    assert all(script.flag(p.name) for p in found["enrichment-dot-plot"].parameters)
