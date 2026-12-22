"""limma-differential-expression: the limits and a forced prior worked by hand, and the prior fit on simulated variances."""

import importlib.util
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import polygamma
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "limma-differential-expression/scripts/limma_differential_expression.py"
C, T, H = ["c1", "c2", "c3"], ["t1", "t2", "t3"], ["h1", "h2"]


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(tmp_path, rows=60):
    rng = np.random.default_rng(5)
    x = rng.normal(20, 1, (rows, 8)) * rng.uniform(0.5, 1.5, (rows, 1))
    x[:8, 3:6] += 4
    frame = pd.DataFrame(x, columns=C + T + H)
    frame.insert(0, "Protein", [f"P{i}" for i in range(rows)])
    frame.insert(1, "Gene", [f"G{i}" for i in range(rows)])
    frame.to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    return frame


def run(tmp_path, groups, *more):
    done = subprocess.run([sys.executable, str(SCRIPT), "--input", str(tmp_path / "m.tsv"), "--output_dir", str(tmp_path / "out"),
                           "--group_dict", json.dumps(groups), *more], capture_output=True, text=True)
    return done


def results(tmp_path, frame, name="limma_results.csv"):
    return pd.read_csv(tmp_path / "out" / name).set_index("Protein").loc[frame["Protein"]]


def test_no_prior_is_the_ordinary_t_test_and_a_block_makes_it_paired(tmp_path):
    frame = table(tmp_path)
    x = frame[C + T].to_numpy()
    two = {"control": C, "treated": T}
    done = run(tmp_path, two, "--contrasts", "treated-control", "--prior_df", "0")
    assert done.returncode == 0, done.stdout + done.stderr
    got = results(tmp_path, frame)
    plain = stats.ttest_ind(x[:, 3:], x[:, :3], axis=1)
    assert np.allclose(got["t"], plain.statistic) and np.allclose(got["pvalue"], plain.pvalue)
    assert np.allclose(got["log2FC"], x[:, 3:].mean(axis=1) - x[:, :3].mean(axis=1))
    assert np.allclose(got["padj"], multipletests(plain.pvalue, method="fdr_bh")[1])
    assert list(got.columns[:3]) == ["Gene", "contrast", "log2FC"] and set(got["contrast"]) == {"treated-control"}

    pairs = {"p1": ["c1", "t1"], "p2": ["c2", "t2"], "p3": ["c3", "t3"]}
    assert run(tmp_path, two, "--prior_df", "0", "--block_dict", json.dumps(pairs)).returncode == 0
    got = results(tmp_path, frame)
    paired = stats.ttest_rel(x[:, 3:], x[:, :3], axis=1)
    assert np.allclose(got["t"], paired.statistic) and np.allclose(got["pvalue"], paired.pvalue)


def test_a_given_prior_gives_the_moderated_t_worked_by_hand(tmp_path):
    frame = table(tmp_path)
    x = frame[C + T].to_numpy()
    diff = x[:, 3:].mean(axis=1) - x[:, :3].mean(axis=1)
    s2 = (x[:, :3].var(axis=1, ddof=1) * 2 + x[:, 3:].var(axis=1, ddof=1) * 2) / 4      # pooled, 4 degrees of freedom
    two = {"control": C, "treated": T}

    assert run(tmp_path, two, "--prior_df", "6", "--prior_variance", "0.5").returncode == 0
    got = results(tmp_path, frame)
    posterior = (6 * 0.5 + 4 * s2) / (6 + 4)                                           # Smyth (2004), section 3
    t = diff / np.sqrt(posterior * (1 / 3 + 1 / 3))
    assert np.allclose(got["s2_post"], posterior) and np.allclose(got["t"], t) and np.allclose(got["df_total"], 10)
    assert np.allclose(got["pvalue"], 2 * stats.t.sf(np.abs(t), 10))
    assert np.allclose(got["sigma"], np.sqrt(s2))

    # an endless prior: every protein has the prior variance and the statistic is normal
    assert run(tmp_path, two, "--prior_df", "inf", "--prior_variance", "0.5").returncode == 0
    got = results(tmp_path, frame)
    z = diff / np.sqrt(0.5 * 2 / 3)
    assert np.allclose(got["t"], z) and np.allclose(got["pvalue"], 2 * stats.norm.sf(np.abs(z)))

    # fitted prior: the output must follow from the prior the script prints
    done = run(tmp_path, two, "--padj_threshold", "0.05", "--fc_threshold", "1")
    assert done.returncode == 0
    d0, v0 = (float(part.split("=")[1]) for part in done.stdout.split("Prior:")[1].splitlines()[0].split(","))
    got = results(tmp_path, frame)
    posterior = (d0 * v0 + 4 * s2) / (d0 + 4)
    assert 0 < d0 < np.inf and np.allclose(got["s2_post"], posterior, rtol=1e-4)
    assert np.allclose(got["t"], diff / np.sqrt(posterior * 2 / 3), rtol=1e-4)
    assert np.allclose(got["pvalue"], 2 * stats.t.sf(np.abs(got["t"]), d0 + 4), rtol=1e-3)
    assert list(got["significant"]) == list((got["padj"] < 0.05) & (got["log2FC"].abs() >= 1))
    assert got["significant"][:8].all() and set(got["direction"][:8]) == {"Up"}


def test_the_prior_fit_recovers_the_prior_that_made_the_variances():
    limma = load()
    assert np.isclose(limma.trigamma_inverse(float(polygamma(1, 3.7))), 3.7)
    rng = np.random.default_rng(0)
    d0, v0, d = 5.0, 0.04, 4.0
    true = v0 * d0 / rng.chisquare(d0, 40000)                  # sigma^2 ~ scaled inverse chi-square
    s2 = true * rng.chisquare(d, 40000) / d
    fitted_d0, fitted_v0 = limma.fit_prior(s2, np.full(40000, d))
    assert abs(fitted_d0 - d0) < 0.4 and abs(fitted_v0 - v0) < 0.003
    same = rng.chisquare(d, 40000) / d * 0.3                   # one true variance: no spread beyond chance
    fitted_d0, fitted_v0 = limma.fit_prior(same, np.full(40000, d))
    assert fitted_d0 > 200 and abs(fitted_v0 - 0.3) < 0.01


def test_three_groups_several_contrasts_missing_values_and_errors(tmp_path):
    frame = table(tmp_path)
    frame.loc[3, ["h1", "h2"]] = np.nan                        # P3 has no healthy sample
    frame.loc[4, "c1"] = np.nan
    frame.to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    x = frame[C + T + H].to_numpy()
    three = {"control": C, "treated": T, "healthy": H}
    done = run(tmp_path, three, "--contrasts", "treated-control,healthy-control", "--prior_df", "0")
    assert done.returncode == 0, done.stdout + done.stderr
    both = pd.read_csv(tmp_path / "out/limma_results.csv")
    assert list(dict.fromkeys(both["contrast"])) == ["treated-control", "healthy-control"] and len(both) == 2 * len(frame)
    got = results(tmp_path, frame, "limma_healthy_vs_control.csv")
    assert np.isnan(got["pvalue"]["P3"]) and not got["significant"]["P3"]
    # the variance is pooled over all three groups: rows without gaps have 8 - 3 = 5 degrees of freedom
    full = ~np.isnan(x).any(axis=1)
    within = sum(((x[:, cols] - x[:, cols].mean(axis=1, keepdims=True)) ** 2).sum(axis=1) for cols in (slice(0, 3), slice(3, 6), slice(6, 8)))
    t = (x[:, 6:].mean(axis=1) - x[:, :3].mean(axis=1)) / np.sqrt(within / 5 * (1 / 2 + 1 / 3))
    assert np.allclose(got["t"][full], t[full]) and np.allclose(got["pvalue"][full], 2 * stats.t.sf(np.abs(t[full]), 5))
    # P4 lost a control: two controls left, 4 degrees of freedom
    row = x[4]
    ss = sum(((row[cols] - np.nanmean(row[cols])) ** 2)[~np.isnan(row[cols])].sum() for cols in (slice(0, 3), slice(3, 6), slice(6, 8)))
    assert np.isclose(got["t"]["P4"], (row[6:].mean() - np.nanmean(row[:3])) / np.sqrt(ss / 4 * (1 / 2 + 1 / 2)))
    treated = results(tmp_path, frame, "limma_treated_vs_control.csv")
    assert np.isfinite(treated["pvalue"]["P3"])                # that contrast does not need the healthy samples

    done = run(tmp_path, three, "--contrasts", "treated-sick")
    assert done.returncode != 0 and "contrast 'treated-sick'" in done.stderr and "control, treated, healthy" in done.stderr
    done = run(tmp_path, {"control": C, "treated": ["t1", "t2", "t9"]})
    assert done.returncode != 0 and "no sample column(s) t9" in done.stderr
    found = skills.load(SKILLS)
    assert found["limma-differential-expression"].runnable
    script = execute.script_for(SKILLS / "limma-differential-expression")
    assert all(script.flag(p.name) for p in found["limma-differential-expression"].parameters)
