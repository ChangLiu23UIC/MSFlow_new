"""classifier-roc: the metrics can be recomputed from the predictions, and single-marker AUROC agrees with scikit-learn and scipy."""

import importlib.util
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import cohen_kappa_score, roc_auc_score

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "classifier-roc/scripts/classifier_roc.py"


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def cohort(tmp_path, n=20, proteins=12, seed=5):
    rng = np.random.default_rng(seed)
    x = rng.normal(20, 1, (proteins, 2 * n))
    x[0, n:] += 2.5                       # P0 and P1 are higher in the cases, P2 is lower
    x[1, n:] += 2.0
    x[2, n:] -= 1.5
    samples = [f"ctrl{i}" for i in range(n)] + [f"case{i}" for i in range(n)]
    table = pd.DataFrame(x, columns=samples)
    table.iloc[5, 3] = np.nan
    table.insert(0, "Gene", [f"G{i}" for i in range(proteins)])
    table.insert(0, "Protein", [f"P{i}" for i in range(proteins)])
    table.to_csv(tmp_path / "matrix.csv", index=False)
    return table, samples, json.dumps({"control": samples[:n], "case": samples[n:]})


def test_single_marker_auroc_is_the_mann_whitney_statistic():
    spec = importlib.util.spec_from_file_location("classifier_roc", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # by hand: three cases all above three controls -> AUROC 1; 2 of the 20 ways to label are this extreme -> p = 0.1
    found = module.single_marker(np.array([1.0, 2, 3, 4, 5, 6]), np.array([0, 0, 0, 1, 1, 1], bool), np.random.default_rng(0), 200, 4000)
    assert found["auroc"] == 1.0 and abs(found["p_value"] - 0.1) < 0.02 and found["ci_low"] == 1.0
    rng = np.random.default_rng(1)
    x = np.r_[rng.normal(0, 1, 15), rng.normal(0.9, 1, 12), np.nan]
    x[3] = x[20]                                                    # a tie counts half
    y = np.r_[np.zeros(15), np.ones(12), 1].astype(bool)
    found = module.single_marker(x, y, np.random.default_rng(0), 2000, 5000)
    assert np.isclose(found["auroc"], roc_auc_score(y[:-1], x[:-1])) and found["n_positive"] == 12
    exact = stats.mannwhitneyu(x[:-1][y[:-1]], x[:-1][~y[:-1]], method="exact" if len(set(x[:-1])) == 27 else "asymptotic").pvalue
    assert abs(found["p_value"] - exact) < 0.02
    assert found["ci_low"] < found["auroc"] < found["ci_high"] and found["ci_high"] - found["ci_low"] < 0.5


def test_cross_validated_metrics_can_be_recomputed_from_the_predictions(tmp_path):
    table, samples, groups = cohort(tmp_path)
    done = run("--input", tmp_path / "matrix.csv", "--output_dir", tmp_path / "out", "--group_dict", groups,
               "--models", "logistic_l2,random_forest", "knn", "--n_repeats", 1, "--n_estimators", 40,
               "--n_bootstrap", 200, "--n_permutations", 500)
    assert done.returncode == 0, done.stdout + done.stderr
    metrics = pd.read_csv(tmp_path / "out/cv_metrics.csv").pivot(index="model", columns="metric", values="mean")
    predictions = pd.read_csv(tmp_path / "out/predictions.csv")
    assert list(predictions["sample"]) == samples
    truth = (predictions["class"] == "case").to_numpy()
    for model in ("logistic_l2", "random_forest", "knn"):           # one repeat: every sample was tested exactly once
        called = predictions[f"called_case_{model}"].to_numpy() == 1
        assert np.isclose(metrics.loc[model, "auroc"], roc_auc_score(truth, predictions[f"score_{model}"]))
        assert np.isclose(metrics.loc[model, "sensitivity"], (called & truth).sum() / truth.sum())
        assert np.isclose(metrics.loc[model, "specificity"], (~called & ~truth).sum() / (~truth).sum())
        assert np.isclose(metrics.loc[model, "accuracy"], (called == truth).mean())
        assert np.isclose(metrics.loc[model, "kappa"], cohen_kappa_score(truth, called))
        assert metrics.loc[model, "auroc"] > 0.9
    importance = pd.read_csv(tmp_path / "out/feature_importance.csv")
    assert set(importance[importance["model"] == "logistic_l2"]["Protein"][:3]) == {"P0", "P1", "P2"}
    assert importance[importance["model"] == "logistic_l2"].set_index("Protein").loc["P2", "coefficient"] < 0
    assert importance[importance["model"] == "knn"]["importance"].isna().all() and "No feature importance for knn" in done.stdout
    roc = pd.read_csv(tmp_path / "out/roc_curve.csv")
    assert len(roc) == 3 * 101 and roc.groupby("model")["tpr"].apply(lambda t: t.is_monotonic_increasing).all()
    assert (tmp_path / "out/roc_curve.png").stat().st_size > 5000 and (tmp_path / "out/pr_curve.png").stat().st_size > 5000
    marker = pd.read_csv(tmp_path / "out/single_marker_auc.csv").set_index("Protein")
    values = table.set_index("Protein")[samples]
    for protein in ("P0", "P2", "P5"):
        have = values.loc[protein].notna().to_numpy()
        assert np.isclose(marker.loc[protein, "auroc"], roc_auc_score(truth[have], values.loc[protein].to_numpy(float)[have]))
    assert marker.loc["P2", "auroc"] < 0.2 and marker.loc["P2", "higher_in"] == "control" and marker.loc["P2", "adj_p_value"] < 0.05
    assert marker.loc["P5", "n_negative"] == 19


def test_monte_carlo_with_feature_elimination_and_a_hold_out_set(tmp_path):
    table, samples, groups = cohort(tmp_path)
    args = ["--input", tmp_path / "matrix.csv", "--group_dict", groups, "--models", "logistic_l1", "svm", "--cv", "monte_carlo",
            "--n_repeats", 8, "--test_fraction", 0.25, "--holdout_fraction", 0.2, "--rfe_features", 3, "--skip_single_marker",
            "--positive_class", "control", "--seed", 7]
    done = run(*args, "--output_dir", tmp_path / "a")
    assert done.returncode == 0, done.stdout + done.stderr
    again = run(*args, "--output_dir", tmp_path / "b")
    assert (tmp_path / "a/cv_metrics_per_split.csv").read_text() == (tmp_path / "b/cv_metrics_per_split.csv").read_text()
    splits = pd.read_csv(tmp_path / "a/cv_metrics_per_split.csv")
    assert len(splits) == 16 and set(splits["n_tested"]) == {8}          # a quarter of the 32 samples left after the hold-out
    held = pd.read_csv(tmp_path / "a/holdout_metrics.csv")
    assert list(held["n_test"]) == [8, 8] and (held["auroc"] > 0.8).all()
    predictions = pd.read_csv(tmp_path / "a/predictions.csv")
    assert (predictions["set"] == "hold-out").sum() == 8 and "called_control_svm" in predictions.columns
    importance = pd.read_csv(tmp_path / "a/feature_importance.csv")
    chosen = importance[importance["model"] == "svm"].set_index("Protein")["selection_frequency"]
    assert chosen["P0"] == 1.0 and np.isclose(chosen.sum(), 3)           # three proteins kept in every split
    assert not (tmp_path / "a/single_marker_auc.csv").exists()


def test_errors_name_what_is_wrong_and_the_skill_is_runnable(tmp_path):
    table, samples, groups = cohort(tmp_path, n=4)
    done = run("--input", tmp_path / "matrix.csv", "--output_dir", tmp_path / "out", "--group_dict", groups)
    assert done.returncode != 0 and "--n_splits 5 must be between 2 and the size of the smaller class" in done.stderr
    done = run("--input", tmp_path / "matrix.csv", "--output_dir", tmp_path / "out",
               "--group_dict", json.dumps({"control": samples[:4], "case": ["case0", "nobody"]}))
    assert done.returncode != 0 and "samples that are not columns: nobody" in done.stderr
    found = skills.load(SKILLS)
    assert found["classifier-roc"].runnable
    script = execute.script_for(SKILLS / "classifier-roc")
    assert all(script.flag(p.name) for p in found["classifier-roc"].parameters)
    assert {"--models", "--features"} <= script.lists and "--balanced" in script.switches
