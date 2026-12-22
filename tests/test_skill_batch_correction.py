"""batch-correction: centring by hand, the linear model against statsmodels, ComBat by what it must do."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "batch-correction/scripts/batch_correction.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def corrected(tmp_path, values, samples, *args):
    table = pd.DataFrame(values, columns=samples)
    table.insert(0, "Protein", [f"P{i}" for i in range(len(table))])
    table.to_csv(tmp_path / "in.csv", index=False)
    done = run("--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv", *args)
    assert done.returncode == 0, done.stdout + done.stderr
    return pd.read_csv(tmp_path / "out.csv")[samples].to_numpy()


def test_centring_by_hand(tmp_path):
    batches = json.dumps({"b1": ["s1", "s2"], "b2": ["s3", "s4"]})
    values = [[1.0, 3.0, 10.0, 12.0], [5.0, 5.0, np.nan, 9.0], [2.0, 4.0, 6.0, 20.0]]
    out = corrected(tmp_path, values, ["s1", "s2", "s3", "s4"], "--method", "mean-center", "--batch_map", batches)
    # batch means 2 and 11, their mean 6.5
    assert np.allclose(out, [[5.5, 7.5, 5.5, 7.5], [7, 7, np.nan, 7], [7, 9, 1, 15]], equal_nan=True)
    out = corrected(tmp_path, values, ["s1", "s2", "s3", "s4"], "--method", "median-center", "--batch_map", batches)
    assert np.allclose(out[2], [7, 9, 1, 15])
    assert (tmp_path / "out_pca_stats.csv").exists() is False          # one complete protein short of a PCA
    assert "rows adjusted: 3" in (tmp_path / "batch_correction_log.txt").read_text(encoding="utf-8")


def test_linear_model_removal_matches_statsmodels(tmp_path):
    rng = np.random.default_rng(0)
    samples = [f"s{i}" for i in range(9)]
    batch = ["b1"] * 4 + ["b2"] * 3 + ["b3"] * 2
    group = ["c", "c", "c", "t", "c", "t", "t", "c", "t"]
    values = rng.normal(20, 1, (25, 9)) + np.array([{"b1": 0, "b2": 1.5, "b3": -1}[b] for b in batch])
    batches, groups = json.dumps(dict(zip(samples, batch))), json.dumps(dict(zip(samples, group)))
    out = corrected(tmp_path, values, samples, "--method", "limma", "--batch_map", batches, "--condition_map", groups)
    for row in (0, 7, 24):
        frame = pd.DataFrame({"y": values[row], "batch": batch, "group": group})
        fit = smf.ols("y ~ C(group) + C(batch, Sum)", frame).fit()
        names = fit.model.exog_names
        part = [i for i, name in enumerate(names) if "batch" in name]
        assert len(part) == 2
        assert np.allclose(out[row], values[row] - fit.model.exog[:, part] @ fit.params.to_numpy()[part])
    assert (tmp_path / "out_pca.png").stat().st_size > 1000
    drawn = pd.read_csv(tmp_path / "out_pca_stats.csv")
    assert len(drawn) == 18 and set(drawn["stage"]) == {"before", "after"} and set(drawn["batch"]) == {"b1", "b2", "b3"}
    # with no group to keep, the linear model is batch-mean centring
    plain = corrected(tmp_path, values, samples, "--method", "limma", "--batch_map", batches)
    assert np.allclose(plain, corrected(tmp_path, values, samples, "--method", "mean-center", "--batch_map", batches))
    # the batches and groups can come from a table instead
    pd.DataFrame({"Sample": samples, "Batch": batch, "Condition": group}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    same = corrected(tmp_path, values, samples, "--method", "limma", "--input_annotation", tmp_path / "samples.tsv", "--group_column", "Condition")
    assert np.allclose(same, out)


def test_combat_removes_batch_shift_and_scale_and_keeps_the_groups(tmp_path):
    rng = np.random.default_rng(5)
    n, samples = 300, [f"s{i}" for i in range(12)]
    batch, group = np.array(["b1"] * 6 + ["b2"] * 6), np.array((["c"] * 3 + ["t"] * 3) * 2)
    second, treated = batch == "b2", group == "t"
    level, effect = rng.normal(20, 2, n), np.where(np.arange(n) < 50, 2.0, 0.0)
    noise = rng.normal(0, 0.3, (n, 12)) * np.where(second, 2.0, 1.0)             # batch 2 is twice as noisy
    values = level[:, None] + effect[:, None] * treated + noise + rng.normal(1.0, 0.5, n)[:, None] * second
    batches, groups = json.dumps(dict(zip(samples, batch))), json.dumps(dict(zip(samples, group)))
    out = corrected(tmp_path, values, samples, "--batch_map", batches, "--condition_map", groups)

    def batch_gap(x):       # difference between the batches, groups balanced
        return x[:, second].mean(axis=1) - x[:, ~second].mean(axis=1)

    def noise_sd(x, columns):       # spread around the group means inside one batch
        parts = [x[:, columns & (group == g)] for g in ("c", "t")]
        return np.sqrt(np.mean([p.var(axis=1, ddof=1) for p in parts]))

    assert np.sqrt(np.mean(batch_gap(values) ** 2)) > 1 and np.sqrt(np.mean(batch_gap(out) ** 2)) < 0.15
    assert noise_sd(values, second) / noise_sd(values, ~second) > 1.8
    # with six samples a batch the variances are shrunk towards each other, not made equal
    assert 0.85 < noise_sd(out, second) / noise_sd(out, ~second) < 1.3
    gap = out[:, treated].mean(axis=1) - out[:, ~treated].mean(axis=1)
    assert abs(gap[:50].mean() - 2) < 0.1 and abs(gap[50:].mean()) < 0.05
    # shifting a protein up shifts its corrected values by as much, and nothing else changes
    lift = rng.normal(0, 5, n)
    assert np.allclose(corrected(tmp_path, values + lift[:, None], samples, "--batch_map", batches, "--condition_map", groups), out + lift[:, None])
    # mean-only leaves the spread of each batch as it was
    only = corrected(tmp_path, values, samples, "--batch_map", batches, "--condition_map", groups, "--mean_only")
    assert np.allclose(only[:, second].var(axis=1), values[:, second].var(axis=1)) and np.sqrt(np.mean(batch_gap(only) ** 2)) < 0.5


def test_errors_and_the_skill_is_runnable(tmp_path):
    table = pd.DataFrame(np.arange(12.0).reshape(3, 4), columns=["s1", "s2", "s3", "s4"]).assign(Protein=["P1", "P2", "P3"])
    table.to_csv(tmp_path / "in.csv", index=False)
    base = ["--input", tmp_path / "in.csv", "--output", tmp_path / "out.csv"]
    done = run(*base, "--batch_map", '{"b1": ["s1", "s2"], "b2": ["s3", "s4"]}', "--condition_map", '{"c": ["s1", "s2"], "t": ["s3", "s4"]}')
    assert done.returncode != 0 and "batch and group are confounded" in done.stderr
    done = run(*base, "--batch_map", '{"b1": ["s1", "s2", "s3"], "b2": ["s4"]}')
    assert done.returncode != 0 and "batch b2 has one sample" in done.stderr
    done = run(*base, "--batch_map", '{"b1": ["s1", "s2"], "b2": ["s3", "s9"]}')
    assert done.returncode != 0 and "s9" in done.stderr and "not columns" in done.stderr
    done = run(*base)
    assert done.returncode != 0 and "--batch_map" in done.stderr
    found = skills.load(SKILLS)
    assert found["batch-correction"].runnable
    script = execute.script_for(SKILLS / "batch-correction")
    assert all(script.flag(p.name) for p in found["batch-correction"].parameters)
