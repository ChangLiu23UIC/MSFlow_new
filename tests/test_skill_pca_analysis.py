"""pca-analysis: the scores are those of a singular value decomposition, and classical MDS on
Euclidean distance gives the same picture."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "pca-analysis/scripts/pca_analysis.py")


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    rng = np.random.default_rng(1)
    data = rng.normal(20, 1, (40, 6))
    data[:, 3:] += np.linspace(-2, 2, 40)[:, None]          # the last three samples differ along a gradient
    frame = pd.DataFrame(data, columns=[f"s{i}" for i in range(1, 7)])
    frame.insert(0, "Gene", [f"G{i}" for i in range(40)])
    frame.insert(0, "Protein", [f"P{i}" for i in range(40)])
    frame.loc[5, "s2"] = np.nan
    path = tmp_path / "matrix.csv"
    frame.to_csv(path, index=False)
    return path, frame


def test_pca_scores_are_the_svd_of_the_centred_complete_rows(tmp_path):
    path, frame = table(tmp_path)
    groups = json.dumps({"a": ["s1", "s2", "s3"], "b": ["s4", "s5", "s6"]})
    done = run("--input", path, "--output_dir", tmp_path / "pca", "--scaling", "center", "--group_dict", groups, "--ellipses", "--biplot")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "dropped 1" in done.stdout
    X = frame.drop(index=5)[[f"s{i}" for i in range(1, 7)]].to_numpy().T
    X = X - X.mean(axis=0)
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    scores = pd.read_csv(tmp_path / "pca/pca_scores.csv")
    assert list(scores["group"]) == ["a"] * 3 + ["b"] * 3
    assert np.allclose(np.abs(scores[["PC1", "PC2"]].to_numpy()), np.abs(u[:, :2] * s[:2]), atol=1e-8)
    variance = pd.read_csv(tmp_path / "pca/pca_explained_variance.csv")
    assert np.allclose(variance["explained_variance_percent"][:5], 100 * s[:5] ** 2 / (s ** 2).sum())
    assert np.allclose(variance["eigenvalue"][:5], s[:5] ** 2 / 5)                     # n - 1 below the line
    loadings = pd.read_csv(tmp_path / "pca/pca_loadings.csv")
    assert len(loadings) == 39 and np.allclose(np.abs(loadings["PC1"]), np.abs(vt[0]))
    top = pd.read_csv(tmp_path / "pca/pca_top_loadings.csv")
    assert top[top["component"] == "PC1"]["Protein"].iloc[0] == loadings.loc[loadings["PC1"].abs().idxmax(), "Protein"]
    for name in ("pca_scores.png", "pca_scree.png", "pca_top_loadings.png"):
        assert (tmp_path / "pca" / name).stat().st_size > 5000

    # Classical MDS on Euclidean distance is the same projection, and with all its axes it gives the distances back.
    done = run("--input", path, "--output_dir", tmp_path / "mds", "--method", "mds", "--scaling", "none")
    assert done.returncode == 0, done.stdout + done.stderr
    mds = pd.read_csv(tmp_path / "mds/mds_scores.csv")
    assert np.allclose(np.abs(mds[["MDS1", "MDS2"]].to_numpy()), np.abs(u[:, :2] * s[:2]), atol=1e-6)
    assert np.allclose(pdist(mds[[f"MDS{i}" for i in range(1, 6)]].to_numpy()), pdist(X), atol=1e-6)


def test_row_mean_filling_bray_curtis_and_what_goes_wrong(tmp_path):
    path, frame = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "pcoa", "--method", "pcoa", "--distance", "braycurtis", "--missing", "row_mean")
    assert done.returncode == 0, done.stdout + done.stderr
    assert "filled 1 rows" in done.stdout
    values = frame[[f"s{i}" for i in range(1, 7)]].T
    values = values.fillna(values.mean())                   # a protein's mean over the samples
    variance = pd.read_csv(tmp_path / "pcoa/pcoa_explained_variance.csv")
    # the eigenvalues of the double-centred squared distances add up to the sum of squared distances over n
    assert np.isclose(variance["eigenvalue"].sum(), (pdist(values.to_numpy(), "braycurtis") ** 2).sum() / 6)

    frame.loc[0, "s1"] = -1.0
    frame.to_csv(path, index=False)
    done = run("--input", path, "--output_dir", tmp_path / "x", "--method", "pcoa", "--distance", "braycurtis")
    assert done.returncode != 0 and "Bray-Curtis needs non-negative" in done.stderr
    done = run("--input", path, "--output_dir", tmp_path / "x", "--group_dict", '{"a": ["s1", "s9"]}')
    assert done.returncode != 0 and "does not have: s9" in done.stderr


def test_the_skill_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["pca-analysis"].runnable
    script = execute.script_for(SKILLS / "pca-analysis")
    assert all(script.flag(p.name) for p in found["pca-analysis"].parameters)
