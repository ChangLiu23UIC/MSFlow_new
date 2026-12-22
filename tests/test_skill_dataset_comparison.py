"""The dataset-comparison skill: the join, the correlations against scipy, and quadrants counted by hand."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "dataset-comparison/scripts/dataset_comparison.py")

#            G1   G2   G3    G4    G5   G6    G7    G8
PROTEIN = [2.0, 1.5, -2.0, -1.2, 0.3, 1.8, -0.2, 0.1]
MRNA = [1.6, 0.4, -1.4, 1.1, 1.3, -1.5, 0.1, -0.3]
QUADRANT = ["up_up", "only_first", "down_down", "down_up", "only_other", "up_down", "unchanged", "unchanged"]
GENES = [f"G{i}" for i in range(1, 9)]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def write(tmp_path):
    protein = pd.DataFrame({"Gene": GENES + ["G9"], "log2FC": PROTEIN + [3.0], "adj_p_value": [0.01] * 9})
    protein.loc[0, "log2FC"] = 1.0                                   # G1 is on two rows, 1.0 and 3.0: mean 2.0
    protein = pd.concat([protein, pd.DataFrame({"Gene": ["G1"], "log2FC": [3.0], "adj_p_value": [0.01]})])
    protein.to_csv(tmp_path / "protein.csv", index=False)
    mrna = pd.DataFrame({"gene_name": [g.lower() for g in GENES] + ["g10", "g11"], "log2FoldChange": MRNA + [1.0, np.nan],
                         "padj": [0.2, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01]})
    mrna.to_csv(tmp_path / "mrna.tsv", sep="\t", index=False)


def test_correlation_regression_and_quadrants(tmp_path):
    write(tmp_path)
    out = tmp_path / "out"
    common = ["--input", tmp_path / "protein.csv", "--input_other", tmp_path / "mrna.tsv", "--id_column_other", "gene_name",
              "--logfc_column_other", "log2FoldChange", "--ignore_case", "--label", "protein", "--label_other", "mRNA"]
    done = run(*common, "--output_dir", out, "--label_top", 2)
    assert done.returncode == 0, done.stdout + done.stderr
    table = pd.read_csv(out / "comparison_table.csv").set_index("Gene").loc[GENES]
    assert np.allclose(table["log2FC_protein"], PROTEIN) and np.allclose(table["log2FoldChange_mRNA"], MRNA)
    assert list(table["quadrant"]) == QUADRANT
    summary = pd.read_csv(out / "comparison_stats.csv").iloc[0]
    assert summary["n_first"] == 9 and summary["n_other"] == 9 and summary["n_shared"] == 8
    line = stats.linregress(PROTEIN, MRNA)
    assert abs(summary["pearson_r"] - stats.pearsonr(PROTEIN, MRNA).statistic) < 1e-12
    assert abs(summary["pearson_p"] - stats.pearsonr(PROTEIN, MRNA).pvalue) < 1e-12
    assert abs(summary["spearman_rho"] - stats.spearmanr(PROTEIN, MRNA).statistic) < 1e-12
    assert abs(summary["slope"] - line.slope) < 1e-12 and abs(summary["intercept"] - line.intercept) < 1e-12
    assert summary["n_changed_in_both"] == 4 and summary["n_concordant"] == 2 and summary["percent_concordant_of_changed_in_both"] == 50
    assert summary["n_same_sign"] == 4                                # G1, G2, G3, G5
    counts = pd.read_csv(out / "quadrant_counts.csv").set_index("quadrant")["n"]
    assert counts.to_dict() == {"up_up": 1, "down_down": 1, "up_down": 1, "down_up": 1, "only_first": 1, "only_other": 1, "unchanged": 2}
    assert list(pd.read_csv(out / "quadrant_up_down.csv")["Gene"]) == ["G6"] and not (out / "quadrant_unchanged.csv").exists()
    assert (out / "comparison_scatter.png").stat().st_size > 0

    # with an adjusted p cutoff G1's mRNA change (padj 0.2) no longer counts; a lower mRNA threshold brings G2 in
    done = run(*common, "--output_dir", tmp_path / "strict", "--padj_threshold", 0.05, "--fc_threshold_other", 0.4)
    assert done.returncode == 0, done.stdout + done.stderr
    strict = pd.read_csv(tmp_path / "strict/comparison_table.csv").set_index("Gene")["quadrant"]
    assert strict["G1"] == "only_first" and strict["G2"] == "up_up" and strict["G7"] == "unchanged"


def test_correlation_matrix_over_three_tables_and_log2(tmp_path):
    rng = np.random.default_rng(3)
    genes = [f"G{i}" for i in range(30)]
    base = rng.normal(size=30)
    tables = {"a": base, "b": base + rng.normal(scale=0.3, size=30), "c": -base + rng.normal(scale=0.3, size=30)}
    for name, values in tables.items():
        frame = pd.DataFrame({"Gene": genes, "log2FC": values, "abundance": 2.0 ** values})
        (frame.iloc[5:] if name == "c" else frame).to_csv(tmp_path / f"{name}.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "a.csv", "--input_other", tmp_path / "b.csv", "--input_more", f"{tmp_path / 'c.csv'}", "--output_dir", out,
               "--correlation_method", "spearman")
    assert done.returncode == 0, done.stdout + done.stderr
    matrix = pd.read_csv(out / "correlation_matrix.csv").set_index("dataset")
    assert list(matrix.columns) == ["a", "b", "c"] and matrix.loc["a", "a"] == 1
    assert abs(matrix.loc["a", "b"] - stats.spearmanr(tables["a"], tables["b"]).statistic) < 1e-12
    assert abs(matrix.loc["a", "c"] - stats.spearmanr(tables["a"][5:], tables["c"][5:]).statistic) < 1e-12
    shared = pd.read_csv(out / "correlation_matrix_n.csv").set_index("dataset")
    assert shared.loc["a", "b"] == 30 and shared.loc["a", "c"] == 25
    assert (out / "correlation_matrix.png").stat().st_size > 0

    done = run("--input", tmp_path / "a.csv", "--input_other", tmp_path / "b.csv", "--logfc_column", "abundance", "--log2", "--output_dir", tmp_path / "log")
    assert done.returncode == 0, done.stdout + done.stderr
    summary = pd.read_csv(tmp_path / "log/comparison_stats.csv").iloc[0]
    assert abs(summary["pearson_r"] - stats.pearsonr(tables["a"], tables["b"]).statistic) < 1e-9


def test_errors_name_what_is_wrong_and_the_parameters_are_flags(tmp_path):
    write(tmp_path)
    done = run("--input", tmp_path / "protein.csv", "--input_other", tmp_path / "mrna.tsv", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "mrna.tsv has no column 'Gene'" in done.stderr and "gene_name" in done.stderr
    done = run("--input", tmp_path / "protein.csv", "--input_other", tmp_path / "mrna.tsv", "--id_column_other", "gene_name",
               "--logfc_column_other", "log2FoldChange", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "only 0 identifiers are in both tables" in done.stderr and "--ignore_case" in done.stderr
    found = skills.load(SKILLS)
    assert found["dataset-comparison"].runnable
    script = execute.script_for(SKILLS / "dataset-comparison")
    assert all(script.flag(p.name) for p in found["dataset-comparison"].parameters)
