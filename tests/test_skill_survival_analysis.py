"""survival-analysis: Kaplan-Meier, log-rank and Cox numbers agree with statsmodels."""

import importlib.util
import subprocess
import sys

import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight, survdiff

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "survival-analysis/scripts/survival_analysis.py"


def module():
    spec = importlib.util.spec_from_file_location("survival_analysis", SCRIPT)
    found = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(found)
    return found


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def cohort(n=60, seed=3):
    rng = np.random.default_rng(seed)
    risk = rng.normal(0, 1, n)                                   # P1 carries the hazard
    time = np.round(rng.exponential(24 * np.exp(-0.9 * risk)), 0) + 1     # rounded, so there are tied times
    event = rng.random(n) < 0.7
    age = rng.normal(60, 8, n)
    samples = [f"s{i}" for i in range(n)]
    clinical = pd.DataFrame({"Sample": samples, "Time": time, "Event": event.astype(int), "Age": age,
                             "Stage": rng.choice(["I", "II", "III"], n)})
    matrix = pd.DataFrame([risk + 20, rng.normal(20, 1, n), rng.normal(18, 1, n), rng.normal(22, 1, n)], columns=samples)
    matrix.insert(0, "Gene", ["GA", "GB", "GC", "GD"])
    matrix.insert(0, "Protein", ["P1", "P2", "P3", "P4"])
    return matrix, clinical


def test_kaplan_meier_and_log_rank_match_statsmodels():
    sa = module()
    matrix, clinical = cohort()
    time, event = clinical["Time"].to_numpy(float), clinical["Event"].to_numpy(bool)
    curve = sa.kaplan_meier(time, event)
    want = SurvfuncRight(time, event.astype(int))
    at_events = curve[curve["events"] > 0]
    assert np.allclose(at_events["time"], want.surv_times) and np.allclose(at_events["survival"], want.surv_prob)
    assert np.allclose(at_events["se"], want.surv_prob_se, equal_nan=True)    # both undefined once nobody is left
    # by hand: 5 at risk, one event -> 4/5; then one censored; then one of 3 dies -> 4/5 * 2/3
    small = sa.kaplan_meier([2, 3, 4, 5, 6], [1, 0, 1, 0, 0])
    assert np.allclose(small["survival"], [0.8, 0.8, 0.8 * 2 / 3, 0.8 * 2 / 3, 0.8 * 2 / 3])
    assert sa.median_survival(sa.kaplan_meier([1, 2, 3, 4], [1, 1, 1, 1])) == 2

    values = matrix.iloc[0, 2:].to_numpy(float)
    two = np.where(values > np.median(values), "high", "low")
    chi2, df, p = sa.logrank(time, event, two)
    want_chi2, want_p = survdiff(time, event.astype(int), two)
    assert df == 1 and np.isclose(chi2, want_chi2) and np.isclose(p, want_p)
    three = clinical["Stage"].to_numpy()
    chi2, df, p = sa.logrank(time, event, three)
    want_chi2, want_p = survdiff(time, event.astype(int), three)
    assert df == 2 and np.isclose(chi2, want_chi2) and np.isclose(p, want_p)
    many = sa.logrank_many(time, event, (two == "high").astype(float)[:, None])
    assert np.isclose(many[0], sa.logrank(time, event, two)[0])
    # Altman et al. 1994 give, for cutpoints between the 10% and 90% quantiles, p_cor ~ -1.63 p (1 + 2.35 ln p)
    assert np.isclose(sa.corrected_p(0.002, 0.1), -1.63 * 0.002 * (1 + 2.35 * np.log(0.002)), rtol=0.1)
    assert sa.corrected_p(0.8, 0.1) == 1.0


def test_cox_table_and_plots_from_the_command_line(tmp_path):
    matrix, clinical = cohort()
    matrix.to_csv(tmp_path / "matrix.csv", index=False)
    clinical.assign(Event=np.where(clinical["Event"] == 1, "Dead", "Alive")).to_csv(tmp_path / "clinical.tsv", sep="\t", index=False)
    samples = list(clinical["Sample"])
    time, event = clinical["Time"].to_numpy(float), clinical["Event"].to_numpy(int)

    done = run("--input", tmp_path / "matrix.csv", "--input_clinical", tmp_path / "clinical.tsv", "--output_dir", tmp_path / "uni",
               "--event_value", "Dead", "--proteins", "GA", "--signature", "P1,P2", "--signature_name", "risk score")
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(tmp_path / "uni/cox_results.csv").set_index("Protein")
    for protein in ("P1", "P2"):
        x = matrix.set_index("Protein").loc[protein, samples].to_numpy(float)
        want = PHReg(time, x[:, None], status=event, ties="efron").fit()
        assert np.isclose(got.loc[protein, "HR"], np.exp(want.params[0])) and np.isclose(got.loc[protein, "p_value"], want.pvalues[0])
        assert np.isclose(got.loc[protein, "HR_CI_low"], np.exp(want.params[0] - 1.96 * want.bse[0]))
        groups = np.where(x > np.median(x), "high", "low")
        assert np.isclose(got.loc[protein, "logrank_p_value"], survdiff(time, event, groups)[1])
    assert got.loc["P1", "HR"] > 1.5 and bool(got.loc["P1", "significant"]) and got.loc["P1", "events"] == event.sum()
    assert (tmp_path / "uni/km_GA.png").stat().st_size > 5000 and (tmp_path / "uni/km_risk_score.png").is_file()
    curve = pd.read_csv(tmp_path / "uni/km_GA.csv")
    assert set(curve["group"]) == {"low", "high"} and curve["survival"].between(0, 1).all()
    groups = pd.read_csv(tmp_path / "uni/km_groups.csv")
    assert list(groups["feature"].unique()) == ["GA", "risk score"] and groups[groups["feature"] == "GA"]["n"].sum() == 60

    done = run("--input", tmp_path / "matrix.csv", "--input_clinical", tmp_path / "clinical.tsv", "--output_dir", tmp_path / "multi",
               "--event_value", "Dead", "--covariates", "Age,Stage", "--stratify", "optimal", "--ties", "breslow", "--plot_top", 1)
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(tmp_path / "multi/cox_results.csv").set_index("Protein")
    x = matrix.set_index("Protein").loc["P1", samples].to_numpy(float)
    exog = np.column_stack([x, clinical["Age"], clinical["Stage"] == "II", clinical["Stage"] == "III"]).astype(float)
    want = PHReg(time, exog, status=event, ties="breslow").fit()
    assert np.isclose(got.loc["P1", "HR"], np.exp(want.params[0])) and np.isclose(got.loc["P1", "p_value"], want.pvalues[0])
    # the optimal cutpoint has the largest log-rank statistic of all cutpoints that leave 10% on each side
    best = max(survdiff(time, event, x > c)[0] for c in np.sort(x)[5:-6] + 1e-9)
    assert np.isclose(got.loc["P1", "logrank_chi2"], best)
    assert got.loc["P1", "logrank_p_value"] > got.loc["P1", "logrank_p_at_cutpoint"]
    assert list(pd.read_csv(tmp_path / "multi/cox_covariates.csv")["term"]) == ["Age", "Stage_II", "Stage_III"]
    assert (tmp_path / "multi/km_GA.png").is_file()

    done = run("--input", tmp_path / "matrix.csv", "--input_clinical", tmp_path / "clinical.tsv", "--output_dir", tmp_path / "bad")
    assert done.returncode != 0 and "'Event' must be 1 (event) or 0 (censored)" in done.stderr and "Dead" in done.stderr


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["survival-analysis"].runnable
    script = execute.script_for(SKILLS / "survival-analysis")
    assert all(script.flag(p.name) for p in found["survival-analysis"].parameters)
    assert execute.is_input("input_clinical") and {"--covariates", "--proteins", "--signature"} <= script.lists
