"""tmt-irs-normalization: a two-plex table built so that the right answer is known exactly."""

import subprocess
import sys

import numpy as np
import pandas as pd

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "tmt-irs-normalization/scripts/tmt_irs_normalization.py")

# Sample A and sample B (proteins 1 and 2 swapped), a pool of both. Each plex multiplies every protein by its own
# factor (the same for the two swapped proteins, so all channels of a plex carry the same total), and each
# channel has its own loading. Sample loading removes the loading, IRS the plex factors.
A, B = np.array([100.0, 200, 400, 800]), np.array([200.0, 100, 400, 800])
POOL = (A + B) / 2
PLEX_EFFECT = {"x": np.array([1.0, 1, 1, 1]), "y": np.array([2.0, 2, 0.5, 4])}
LOADING = {"x_pool": 1, "x_A": 2, "x_B": 0.5, "y_pool": 1, "y_A": 3, "y_B": 1}
PLEXES = '{"x": ["x_pool", "x_A", "x_B"], "y": ["y_pool", "y_A", "y_B"]}'
GROUPS = '{"A": ["x_A", "y_A"], "B": ["x_B", "y_B"]}'


def table():
    data = {"Protein": ["P1", "P2", "P3", "P4"]}
    for channel, loading in LOADING.items():
        plex, sample = channel.split("_")
        data[channel] = {"pool": POOL, "A": A, "B": B}[sample] * PLEX_EFFECT[plex] * loading
    return pd.DataFrame(data)


def run(tmp_path, *options):
    table().to_csv(tmp_path / "m.csv", index=False)
    return subprocess.run([sys.executable, SCRIPT, "--input", str(tmp_path / "m.csv"), "--output_dir", str(tmp_path / "out"),
                           *options], capture_output=True, text=True)


def test_sample_loading_then_irs_brings_the_plexes_together(tmp_path):
    done = run(tmp_path, "--plex_dict", PLEXES, "--reference_channels", "x_pool", "y_pool", "--group_dict", GROUPS, "--ratio_to_reference")
    assert done.returncode == 0, done.stderr
    sl = pd.read_csv(tmp_path / "out/sl_normalized.csv").set_index("Protein")
    assert np.allclose(sl[["x_pool", "x_A", "x_B"]].sum(), sl["x_pool"].sum())          # equal totals within a plex
    assert np.allclose(sl["x_A"] / sl["x_B"], A / B)
    irs = pd.read_csv(tmp_path / "out/irs_normalized.csv").set_index("Protein")
    assert np.allclose(irs["x_A"], irs["y_A"]) and np.allclose(irs["x_B"], irs["y_B"]) and np.allclose(irs["x_pool"], irs["y_pool"])
    assert np.allclose(irs["y_A"] / irs["y_B"], A / B)
    # The pooled channel ends at the geometric mean of its two sample-loading values.
    assert np.allclose(irs["x_pool"], np.sqrt(sl["x_pool"] * sl["y_pool"]))
    factors = pd.read_csv(tmp_path / "out/channel_factors.csv").set_index("channel")
    assert np.isclose(factors.loc["x_A", "sl_factor"], np.mean([1500, 3000, 750]) / 3000)
    cv = pd.read_csv(tmp_path / "out/cv_summary.csv").set_index(["group", "stage"])["median_cv_pct"]
    assert cv["A", "raw"] > 50 and np.isclose(cv["A", "irs"], 0, atol=1e-9) and np.isclose(cv["B", "irs"], 0, atol=1e-9)
    ratio = pd.read_csv(tmp_path / "out/log2_ratio_to_reference.csv").set_index("Protein")
    assert np.allclose(ratio["y_A"], np.log2(A / POOL)) and np.allclose(ratio["x_pool"], 0)
    assert (tmp_path / "out/intensity_boxplot.png").stat().st_size > 5000
    assert len(pd.read_csv(tmp_path / "out/intensity_boxplot.csv")) == 18                # three stages, six channels


def test_plex_average_from_an_annotation_table_and_a_plex_without_reference(tmp_path):
    notes = pd.DataFrame({"Sample": list(LOADING), "Plex": [c[0] for c in LOADING], "Group": [c[2:] for c in LOADING]})
    notes.to_csv(tmp_path / "notes.csv", index=False)
    done = run(tmp_path, "--input_annotation", str(tmp_path / "notes.csv"))
    assert done.returncode == 0, done.stderr
    assert "average of all channels of each plex" in done.stdout
    irs = pd.read_csv(tmp_path / "out/irs_normalized.csv").set_index("Protein")
    assert np.allclose(irs["x_A"], irs["y_A"]) and np.allclose(irs["x_A"] / irs["x_B"], A / B)

    done = run(tmp_path, "--plex_dict", PLEXES, "--reference_channels", "x_pool")
    assert done.returncode != 0 and "no reference channel in plex y" in done.stderr


def test_the_step_can_be_run_from_a_workflow():
    found = skills.load(SKILLS)
    assert found["tmt-irs-normalization"].runnable
    script = execute.script_for(SKILLS / "tmt-irs-normalization")
    assert all(script.flag(p.name) for p in found["tmt-irs-normalization"].parameters)
