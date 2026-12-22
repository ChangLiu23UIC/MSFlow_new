"""The annotate-proteins skill: the join, the counts per category and the tests against scipy."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "annotate-proteins/scripts/annotate_proteins.py")

GENES = [f"G{i}" for i in range(1, 13)]
FOLD = [2.5, 2.0, 1.8, 1.5, 0.2, 0.1, -0.1, -0.3, 0.4, -2.2, 0.0, 0.3]
SIGNIFICANT = [True, True, True, True, False, False, False, False, False, True, False, False]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def write(tmp_path):
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(1, 13)], "Gene": GENES, "log2FC": FOLD,
                          "adj_p_value": [0.01 if s else 0.5 for s in SIGNIFICANT], "significant": SIGNIFICANT})
    table.loc[4, "Gene"] = "G5;G5B"                                     # a protein group: matches through either name
    table.to_csv(tmp_path / "deg.csv", index=False)
    # mito: G1-G4 matrix, G5B and G6 membrane, and two genes that are not in the data
    pd.DataFrame({"Symbol": ["G1", "G2", "G3", "G4", "G5B", "G6", "G98", "G99"],
                  "Compartment": ["Matrix"] * 4 + ["Membrane"] * 2 + ["Matrix", "Membrane"],
                  "Score": [9, 8, 7, 6, 5, 4, 3, 2]}).to_csv(tmp_path / "mito.csv", index=False)
    (tmp_path / "secreted.txt").write_text("g10\ng11\ng1\n", encoding="utf-8")        # a bare list, lower case


def test_annotation_counts_and_tests(tmp_path):
    write(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "deg.csv", "--input_references", tmp_path / "mito.csv", tmp_path / "secreted.txt",
               "--reference_names", "mito,secreted", "--ignore_case", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    table = pd.read_csv(out / "annotated_table.csv")
    assert list(table.columns[:5]) == ["Protein", "Gene", "log2FC", "adj_p_value", "significant"]
    assert list(table["in_mito"]) == [True] * 6 + [False] * 6
    assert list(table["Compartment"][:6]) == ["Matrix"] * 4 + ["Membrane"] * 2 and table["Compartment"][6:].isna().all()
    assert list(table["Score"][:6]) == [9, 8, 7, 6, 5, 4]
    assert list(table.loc[table["in_secreted"], "Gene"]) == ["G1", "G10", "G11"]

    counts = pd.read_csv(out / "category_counts.csv").set_index("category")
    assert set(counts.index) == {"mito", "Matrix", "Membrane", "secreted"}          # Score is a number: not a category
    matrix = counts.loc["Matrix"]
    assert matrix["n_total"] == 4 and matrix["n_regulated"] == 4 and matrix["n_up"] == 4 and matrix["n_down"] == 0
    assert matrix["percent_of_regulated"] == 80                                     # 4 of the 5 regulated
    odds, p = stats.fisher_exact([[4, 0], [1, 7]])                                  # matrix x regulated, hand count
    assert abs(matrix["p_value"] - p) < 1e-12 and np.isinf(matrix["odds_ratio"])
    assert counts.loc["mito", "n_total"] == 6 and counts.loc["secreted", "n_down"] == 1
    assert abs(counts.loc["mito", "p_value"] - stats.fisher_exact([[4, 2], [1, 5]])[1]) < 1e-12

    spread = pd.read_csv(out / "category_log2fc.csv").set_index("category")
    assert abs(spread.loc["Matrix", "median_log2FC"] - 1.9) < 1e-12 and spread.loc["Matrix", "n"] == 4
    assert abs(spread.loc["Matrix", "p_value"] - stats.mannwhitneyu(FOLD[:4], FOLD[4:]).pvalue) < 1e-12

    coverage = pd.read_csv(out / "reference_coverage.csv").set_index("reference")
    assert coverage.loc["mito", "n_reference_ids"] == 8 and coverage.loc["mito", "n_found_in_input"] == 6
    assert coverage.loc["mito", "percent_of_reference_found"] == 75 and coverage.loc["mito", "n_input_rows_matched"] == 6
    absent = pd.read_csv(out / "reference_not_found.csv")
    assert list(absent["id"]) == ["G98", "G99"]
    for name in ("category_counts.png", "category_log2fc.png"):
        assert (out / name).stat().st_size > 0


def test_thresholds_stand_in_for_a_missing_significant_column_and_a_bare_list_is_annotated(tmp_path):
    write(tmp_path)
    pd.read_csv(tmp_path / "deg.csv").drop(columns="significant").rename(columns={"adj_p_value": "padj"}).to_csv(tmp_path / "deg2.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "deg2.csv", "--input_references", str(tmp_path / "mito.csv"), "--output_dir", out,
               "--fc_threshold", 1.9, "--annotation_columns", "Compartment")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "padj <= 0.05 and |log2FC| >= 1.9" in done.stdout
    counts = pd.read_csv(out / "category_counts.csv").set_index("category")
    assert counts.loc["Matrix", "n_regulated"] == 2                                 # G1 and G2; G3, G4 fall under 1.9
    assert "Score" not in pd.read_csv(out / "annotated_table.csv").columns

    (tmp_path / "list.txt").write_text("G1\nG7\nG99\n", encoding="utf-8")
    done = run("--input", tmp_path / "list.txt", "--input_references", tmp_path / "mito.csv", "--output_dir", tmp_path / "list_out")
    assert done.returncode == 0, done.stdout + done.stderr
    listed = pd.read_csv(tmp_path / "list_out/annotated_table.csv")
    assert list(listed["id"]) == ["G1", "G7", "G99"] and list(listed["in_mito"]) == [True, False, True]
    assert list(pd.read_csv(tmp_path / "list_out/category_counts.csv").columns) == ["reference", "column", "category", "n_total", "percent_of_total"]


def test_errors_name_what_is_wrong_and_the_parameters_are_flags(tmp_path):
    write(tmp_path)
    done = run("--input", tmp_path / "deg.csv", "--input_references", tmp_path / "mito.csv", "--output_dir", tmp_path / "out", "--id_column", "Symbol")
    assert done.returncode != 0 and "no column 'Symbol'" in done.stderr and "Protein, Gene" in done.stderr
    done = run("--input", tmp_path / "deg.csv", "--input_references", tmp_path / "mito.csv", "--output_dir", tmp_path / "out",
               "--annotation_columns", "Pathway")
    assert done.returncode != 0 and "no annotation column(s) Pathway" in done.stderr
    found = skills.load(SKILLS)
    assert found["annotate-proteins"].runnable
    script = execute.script_for(SKILLS / "annotate-proteins")
    assert all(script.flag(p.name) for p in found["annotate-proteins"].parameters)
