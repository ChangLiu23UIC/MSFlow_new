"""plsda-analysis: the model is scikit-learn's PLS regression on the class dummies, the sparse
variant written here agrees with it when it keeps every protein, and VIP follows its definition."""

import importlib.util
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = SKILLS / "plsda-analysis/scripts/plsda_analysis.py"


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    rng = np.random.default_rng(3)
    data = rng.normal(20, 1, (60, 12))
    data[:20, 6:] += 4                                      # twenty proteins carry the difference between the groups
    frame = pd.DataFrame(data, columns=[f"s{i}" for i in range(1, 13)])
    frame.insert(0, "Protein", [f"P{i}" for i in range(60)])
    path = tmp_path / "matrix.csv"
    frame.to_csv(path, index=False)
    return path, frame


GROUPS = json.dumps({"a": [f"s{i}" for i in range(1, 7)], "b": [f"s{i}" for i in range(7, 13)]})


def test_scores_vip_and_validation(tmp_path):
    path, frame = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "out", "--group_dict", GROUPS, "--n_permutations", 19, "--cv_folds", 6)
    assert done.returncode == 0, done.stdout + done.stderr
    X = frame.drop(columns="Protein").to_numpy().T
    Z = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
    Y = np.repeat(np.eye(2), 6, axis=0)
    reference = PLSRegression(n_components=2, scale=False).fit(Z, Y)
    scores = pd.read_csv(tmp_path / "out/plsda_scores.csv")
    assert np.allclose(np.abs(scores[["LV1", "LV2"]].to_numpy()), np.abs(reference.x_scores_), atol=1e-6)
    assert list(scores["predicted_group_cv"]) == list(scores["group"])           # the groups are far apart
    vip = pd.read_csv(tmp_path / "out/plsda_vip.csv")
    assert np.isclose((vip["VIP"] ** 2).mean(), 1.0)                             # true of VIP by its definition
    assert set(vip["Protein"][:20]) == {f"P{i}" for i in range(20)}
    performance = pd.read_csv(tmp_path / "out/plsda_performance.csv")
    assert np.isclose(performance["R2Y"].iloc[-1], reference.score(Z, Y))        # the same R2 scikit-learn reports
    assert 0.5 < performance["Q2"].iloc[0] <= performance["R2Y"].iloc[0]
    summary = pd.read_csv(tmp_path / "out/plsda_summary.csv").set_index("metric")["value"]
    assert float(summary["cv_accuracy"]) == 1.0
    assert float(summary["permutation_p_Q2"]) == 1 / 20                          # no shuffle of 19 does as well
    for name in ("plsda_scores.png", "plsda_vip.png", "plsda_permutations.png"):
        assert (tmp_path / "out" / name).stat().st_size > 5000


def test_sparse_variant_and_pca_lda(tmp_path):
    path, frame = table(tmp_path)
    spec = importlib.util.spec_from_file_location("plsda_analysis", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    X = frame.drop(columns="Protein").to_numpy().T
    Z = X - X.mean(axis=0)
    Y = np.repeat(np.eye(2), 6, axis=0) - 0.5
    full, own = module.fit_pls(Z, Y, 2, 0), module.fit_pls(Z, Y, 2, 60)          # keeping all 60 is ordinary PLS
    assert np.allclose(np.abs(full[3]), np.abs(own[3]), atol=1e-6)
    reference = PLSRegression(n_components=2, scale=False).fit(Z, Y)
    assert np.allclose(module.predict(own, Z[:4])[0][-1], reference.predict(Z[:4]), atol=1e-6)

    done = run("--input", path, "--output_dir", tmp_path / "sparse", "--group_dict", GROUPS, "--sparse_top_n", 20, "--n_components", 1,
               "--n_permutations", 0, "--scaling", "pareto")
    assert done.returncode == 0, done.stdout + done.stderr
    vip = pd.read_csv(tmp_path / "sparse/plsda_vip.csv")
    assert set(vip.loc[vip["selected"], "Protein"]) == {f"P{i}" for i in range(20)}
    assert (vip.loc[~vip["selected"], "VIP"] == 0).all()

    done = run("--input", path, "--output_dir", tmp_path / "lda", "--group_dict", GROUPS, "--method", "pca_lda", "--n_permutations", 0)
    assert done.returncode == 0, done.stdout + done.stderr
    scores = pd.read_csv(tmp_path / "lda/pca_lda_scores.csv")
    assert "LD1" in scores.columns and (scores["predicted_group_cv"] == scores["group"]).all()


def test_what_goes_wrong_and_the_workflow_can_run_it(tmp_path):
    path, _ = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "x", "--group_dict", '{"a": ["s1", "s2"], "b": ["s2", "s3"]}')
    assert done.returncode != 0 and "more than one group" in done.stderr
    found = skills.load(SKILLS)
    assert found["plsda-analysis"].runnable
    script = execute.script_for(SKILLS / "plsda-analysis")
    assert all(script.flag(p.name) for p in found["plsda-analysis"].parameters)
