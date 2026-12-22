"""profile-clustering: fuzzy c-means ends where Bezdek's two update equations hold, with the
fuzzifier of Schwammle & Jensen, and the three planted trends come back."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "profile-clustering/scripts/profile_clustering.py")
TIMES = ["t0", "t1", "t2", "t3", "t4", "t5"]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def table(tmp_path):
    rng = np.random.default_rng(2)
    shapes = np.array([[0, 1, 2, 3, 4, 5], [5, 4, 3, 2, 1, 0], [0, 3, 5, 5, 3, 0]], dtype=float)     # up, down, peak
    truth = np.repeat([0, 1, 2], [40, 30, 20])
    data = 20 + shapes[truth] + rng.normal(0, 0.3, (90, 6))
    frame = pd.DataFrame(data, columns=TIMES)
    frame.insert(0, "Protein", [f"P{i}" for i in range(90)])
    frame.loc[len(frame)] = ["flat", 7, 7, 7, 7, 7, 7]
    frame.loc[len(frame)] = ["holed", 1, np.nan, 3, 4, 5, 6]
    path = tmp_path / "matrix.csv"
    frame.to_csv(path, index=False)
    return path, frame


def test_fuzzy_c_means_satisfies_its_update_equations(tmp_path):
    path, frame = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "out", "--n_clusters", 3, "--sample_order", ",".join(TIMES))
    assert done.returncode == 0, done.stdout + done.stderr
    m = 1 + (1418 / 90 + 22.05) * 6 ** -2 + (12.33 / 90 + 0.243) * 6 ** (-0.0406 * np.log(90) - 0.1134)   # eq. 5, N = 90, D = 6
    assert f"Fuzzifier m = {m:.4f}" in done.stdout
    assert "kept 91 of 92" in done.stdout and "Dropped 1 profiles" in done.stdout

    clusters = pd.read_csv(tmp_path / "out/clusters.csv")
    assert list(clusters["Protein"]) == [f"P{i}" for i in range(90)]
    assert list(clusters["cluster"]) == [1] * 40 + [2] * 30 + [3] * 20              # the planted trends, largest first
    u = clusters[["membership_1", "membership_2", "membership_3"]].to_numpy()
    assert np.allclose(u.sum(axis=1), 1) and np.allclose(clusters["membership"], u.max(axis=1))

    X = frame.iloc[:90][TIMES].to_numpy(float)
    X = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, ddof=1, keepdims=True)  # Mfuzz standardise
    assert np.allclose(pd.read_csv(tmp_path / "out/cluster_profiles.csv")[TIMES].to_numpy(), X)
    centres = pd.read_csv(tmp_path / "out/cluster_centroids.csv")
    assert list(centres["n_proteins"]) == [40, 30, 20]
    C = centres[TIMES].to_numpy()
    assert np.allclose(C, (u ** m).T @ X / (u ** m).sum(axis=0)[:, None], atol=1e-5)      # centres from memberships
    inverse = cdist(X, C, "sqeuclidean") ** (-1 / (m - 1))
    assert np.allclose(u, inverse / inverse.sum(axis=1, keepdims=True), atol=1e-5)        # memberships from centres
    assert (tmp_path / "out/cluster_profiles.png").stat().st_size > 5000


def test_choice_of_k_group_means_and_the_hard_methods(tmp_path):
    path, frame = table(tmp_path)
    groups = json.dumps({"early": ["t0", "t1"], "mid": ["t2", "t3"], "late": ["t4", "t5"]})
    done = run("--input", path, "--output_dir", tmp_path / "km", "--method", "kmeans", "--group_dict", groups, "--k_max", 6)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "Chose k = 3" in done.stdout
    scan = pd.read_csv(tmp_path / "km/k_selection.csv")
    assert list(scan["k"]) == [2, 3, 4, 5, 6] and scan.loc[scan["chosen"], "k"].item() == 3
    centres = pd.read_csv(tmp_path / "km/cluster_centroids.csv")
    assert list(centres.columns) == ["cluster", "n_proteins", "n_core", "early", "mid", "late"]
    assert centres.loc[0, "early"] < centres.loc[0, "mid"] < centres.loc[0, "late"]       # the 40 rising profiles

    done = run("--input", path, "--output_dir", tmp_path / "hc", "--method", "hierarchical", "--n_clusters", 3, "--missing", "row_mean")
    assert done.returncode == 0, done.stdout + done.stderr
    clusters = pd.read_csv(tmp_path / "hc/clusters.csv")
    assert len(clusters) == 91 and list(clusters["cluster"][:90]) == [1] * 40 + [2] * 30 + [3] * 20


def test_what_goes_wrong_and_the_workflow_can_run_it(tmp_path):
    path, _ = table(tmp_path)
    done = run("--input", path, "--output_dir", tmp_path / "x", "--sample_order", "t0", "t1", "t9")
    assert done.returncode != 0 and "does not have: t9" in done.stderr
    found = skills.load(SKILLS)
    assert found["profile-clustering"].runnable
    script = execute.script_for(SKILLS / "profile-clustering")
    assert all(script.flag(p.name) for p in found["profile-clustering"].parameters)
