"""upset-plot: the intersections are those of Python's own sets."""

import json
import subprocess
import sys

import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "upset-plot/scripts/upset_plot.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def test_upset_of_four_lists_counts_each_identifier_in_one_exclusive_intersection(tmp_path):
    sets = {"a": {"P1", "P2", "P3", "P4", "P5"}, "b": {"P1", "P2", "P6"}, "c": {"P1", "P3", "P6", "P7"}, "d": {"P1", "P8"}}
    (tmp_path / "a.txt").write_text("# found by tool a\n" + "\n".join(sorted(sets["a"])) + "\n\n", encoding="utf-8")
    (tmp_path / "b.txt").write_text("Protein\n" + "\n".join(sorted(sets["b"])), encoding="utf-8")
    pd.DataFrame({"Gene": ["g"] * 4, "Protein": sorted(sets["c"])}).to_csv(tmp_path / "c.csv", index=False)
    pd.DataFrame({"Protein": sorted(sets["d"]), "log2FC": [1.0, 2.0]}).to_csv(tmp_path / "d.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    done = run("--inputs", tmp_path / "a.txt", tmp_path / "b.txt", f"{tmp_path / 'c.csv'},{tmp_path / 'd.tsv'}", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    found = pd.read_csv(out / "intersections.csv").set_index("intersection")
    everything = set().union(*sets.values())
    expected = {}
    for i in everything:
        key = " & ".join(n for n in sets if i in sets[n])
        expected[key] = expected.get(key, 0) + 1
    assert dict(found["size"]) == expected and found["size"].sum() == 8
    assert found.loc["a & b & c & d", "degree"] == 4 and found.index[0] == "a"       # a alone (P4, P5) is the largest
    members = pd.read_csv(out / "membership.csv").set_index("identifier")
    assert list(members.loc["P6", ["a", "b", "c", "d"]]) == [0, 1, 1, 0] and members.loc["P6", "intersection"] == "b & c"
    assert (out / "upset_plot.png").stat().st_size > 5000
    done = run("--inputs", tmp_path / "a.txt", tmp_path / "b.txt", tmp_path / "c.csv", tmp_path / "d.tsv", "--kind", "venn", "--output_dir", out)
    assert done.returncode != 0 and "two or three sets, and there are 4" in done.stderr


def test_sets_from_a_matrix_by_valid_values_per_group_and_a_proportional_venn(tmp_path):
    pd.DataFrame({"Protein": ["P1", "P2", "P3", "P4"], "Gene": ["A", "B", "C", "D"],
                  "c1": [5.0, 5, 0, None], "c2": [5.0, None, 0, None], "t1": [5.0, 5, 5, None], "t2": [5.0, 5, None, 3]}
                 ).to_csv(tmp_path / "m.csv", index=False)
    groups = json.dumps({"control": ["c1", "c2"], "treated": ["t1", "t2"]})
    out = tmp_path / "out"
    done = run("--inputs", tmp_path / "m.csv", "--group_dict", groups, "--min_valid", "2", "--kind", "venn", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    # two valid values: control has P1 only (P2 has one, P3 has zeros); treated has P1 and P2
    assert dict(pd.read_csv(out / "intersections.csv").set_index("intersection")["size"]) == {"control & treated": 1, "treated": 1}
    assert (out / "venn_diagram.png").stat().st_size > 5000
    done = run("--inputs", tmp_path / "m.csv", "--sort_by", "degree", "--output_dir", out)
    assert done.returncode == 0, done.stdout + done.stderr
    by_sample = pd.read_csv(out / "intersections.csv")
    assert list(by_sample["intersection"]) == ["t1", "t2", "c1 & t1 & t2", "c1 & c2 & t1 & t2"]     # P3, P4, P2, P1
    assert list(by_sample["degree"]) == [1, 1, 3, 4]


def test_upset_names_the_missing_column_and_fits_the_executor(tmp_path):
    (tmp_path / "m.csv").write_text("Protein,s1,s2\nP1,1,2\n", encoding="utf-8")
    done = run("--inputs", tmp_path / "m.csv", "--columns", "s1,s9", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "no column 's9'" in done.stderr and "Protein, s1, s2" in done.stderr
    found = skills.load(SKILLS)
    assert found["upset-plot"].runnable
    script = execute.script_for(SKILLS / "upset-plot")
    assert all(script.flag(p.name) for p in found["upset-plot"].parameters)
    assert {"--inputs", "--labels", "--columns"} <= script.lists
