"""category-pie-chart: the counts table holds what a person would count by hand."""

import subprocess
import sys

import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "category-pie-chart/scripts/category_pie_chart.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_counts_merge_the_small_categories_and_split_cells(tmp_path):
    places = ["nucleus"] * 5 + ["cytoplasm"] * 3 + ["membrane;nucleus", "golgi", "ER", ""]
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(12)], "Localization": places,
                          "Intensity": [10.0] * 5 + [20.0] * 3 + [5, 1, 1, 3], "MW": [5, 12, 30, 30, 60, 120, 9, 10, 50, 99, 100, 26]})
    table.to_csv(tmp_path / "p.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "p.csv", "--category", "Localization", "--separator", ";", "--top_n", "2", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    counts = pd.read_csv(out / "category_counts.csv")
    # nucleus 5 + 1 from the split cell; membrane, golgi, ER and the empty row (4 x 1) become "other"
    assert list(counts["category"]) == ["nucleus", "cytoplasm", "other"] and list(counts["count"]) == [6, 3, 4]
    assert list(counts["percent"]) == [46.15, 23.08, 30.77]
    assert (out / "category_chart.png").stat().st_size > 5000

    done = run("--input", tmp_path / "p.csv", "--category", "Localization", "--value", "Intensity", "--drop_missing",
               "--kind", "donut", "--top_n", "2", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    sums = pd.read_csv(out / "category_counts.csv").set_index("category")["sum_of_Intensity"]
    assert dict(sums) == {"cytoplasm": 60.0, "nucleus": 50.0, "other": 7.0}     # the empty row (3) is left out

    done = run("--input", tmp_path / "p.csv", "--category", "MW", "--bins", "10,50,100", "--kind", "bar", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    ranges = pd.read_csv(out / "category_counts.csv")
    assert list(ranges["category"]) == ["< 10", "10 to 50", "50 to 100", ">= 100"] and list(ranges["count"]) == [2, 5, 3, 2]


def test_one_chart_per_sample_keeps_the_same_categories(tmp_path):
    pd.DataFrame({"Sample": ["a"] * 4 + ["b"] * 3, "Kinase": ["CDK1", "CDK1", "MAPK1", "AKT1", "CDK1", "MAPK1", "MAPK1"]}
                 ).to_csv(tmp_path / "k.tsv", sep="\t", index=False)
    done = run("--input", tmp_path / "k.tsv", "--category", "Kinase", "--split_by", "Sample", "--output_dir", tmp_path / "out")
    assert done.returncode == 0, done.stdout + done.stderr
    counts = pd.read_csv(tmp_path / "out/category_counts.csv")
    assert counts.columns[0] == "Sample"
    assert [tuple(r) for r in counts[["Sample", "category", "count"]].itertuples(index=False)] == [
        ("a", "CDK1", 2), ("a", "MAPK1", 1), ("a", "AKT1", 1), ("b", "CDK1", 1), ("b", "MAPK1", 2)]


def test_pie_names_the_missing_column_and_fits_the_executor(tmp_path):
    (tmp_path / "p.csv").write_text("Protein,Class\nP1,kinase\n", encoding="utf-8")
    done = run("--input", tmp_path / "p.csv", "--category", "Family", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no column 'Family'" in done.stderr and "Protein, Class" in done.stderr
    found = skills.load(SKILLS)
    assert found["category-pie-chart"].runnable
    script = execute.script_for(SKILLS / "category-pie-chart")
    assert all(script.flag(p.name) for p in found["category-pie-chart"].parameters)
