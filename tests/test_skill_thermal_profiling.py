"""thermal-profiling: melting points of curves with known parameters, and the z-test redone by hand."""

import json
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.special import erfc
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "thermal-profiling/scripts/thermal_profiling.py")
T = np.array([37, 41, 44, 47, 50, 53, 56, 59, 63, 67], dtype=float)
CURVES = ["vehicle_1", "treated_1", "vehicle_2", "treated_2"]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def curve(tm, plateau=0.0, b=40.0):
    """A melting curve with its melting point at tm: for plateau 0, Tm = a / b."""
    a = tm * (b - np.log((1 - plateau) / (0.5 - plateau) - 1))
    return (1 - plateau) / (1 + np.exp(-(a / T - b))) + plateau


def test_melting_points_shift_z_test_and_hit(tmp_path):
    rng = np.random.default_rng(5)
    n = 40
    base = rng.uniform(46, 58, n)
    table = pd.DataFrame({"Protein": [f"P{i}" for i in range(n)]})
    tms = {}
    for name in CURVES:
        tms[name] = base + rng.normal(0, 0.3, n)
        if name.startswith("treated"):
            tms[name][0] += 6                                  # P0 is stabilised by 6 degrees in both replicates
        values = np.array([curve(x) for x in tms[name]])
        values[1] = curve(tms[name][1], plateau=0.4)           # P1 never melts below 40%: fails the plateau filter
        for k, temperature in enumerate(T):
            table[f"{name}_{temperature:g}"] = values[:, k]
    table.to_csv(tmp_path / "tpp.csv", index=False)
    out = tmp_path / "out"
    common = ["--input", tmp_path / "tpp.csv", "--output_dir", out,
              "--curve_dict", json.dumps({name: [f"{name}_{t:g}" for t in T] for name in CURVES})]
    done = run(*common, "--temperatures", ",".join(f"{t:g}" for t in T))
    assert done.returncode == 0, done.stdout + done.stderr
    got = pd.read_csv(out / "thermal_profiling_results.csv")
    for name in CURVES:                                        # noise-free curves: the melting point comes back
        assert np.allclose(got[f"tm_{name}"], tms[name], atol=1e-3) and (got[f"r2_{name}"] > 0.9999).all()
    assert np.isclose(got.loc[1, "plateau_vehicle_1"], 0.4, atol=1e-3) and np.isclose(got.loc[0, "plateau_vehicle_1"], 0, atol=1e-3)
    shift = tms["treated_1"] - tms["vehicle_1"]
    assert np.allclose(got["delta_tm_1"], shift, atol=2e-3)
    # the z-test by hand, on the proteins that pass the plateau filter (all but P1), in one bin
    tested = np.arange(n) != 1
    x = got["delta_tm_1"].values[tested]
    low, middle, high = np.percentile(x, [15.87, 50, 84.13])
    z = np.where(x >= middle, (x - middle) / (high - middle), (middle - x) / (middle - low))
    assert np.allclose(got["p_value_1"][tested], 0.5 * erfc(z / np.sqrt(2)))
    assert np.allclose(got["adj_p_value_1"][tested], multipletests(got["p_value_1"][tested], method="fdr_bh")[1])
    assert np.isnan(got.loc[1, "p_value_1"]) and not got.loc[1, "passes_filters"]
    assert got.index[got["significant"]].tolist() == [0] and np.isclose(got.loc[0, "mean_delta_tm"], (shift[0] + tms["treated_2"][0] - tms["vehicle_2"][0]) / 2, atol=2e-3)
    assert (out / "tm_shift_scatter.png").stat().st_size > 5000 and (out / "melting_curves.png").stat().st_size > 5000
    assert set(pd.read_csv(out / "melting_curves.csv")["id"]) == {"P0"}

    done = run(*common, "--temperatures", "37", "41", "44", "47", "50", "53")
    assert done.returncode != 0 and "curve 'vehicle_1' has 10 columns but --temperatures has 6 values" in done.stderr


def test_the_skill_is_runnable_and_every_parameter_is_a_flag():
    found = skills.load(SKILLS)
    assert found["thermal-profiling"].runnable
    script = execute.script_for(SKILLS / "thermal-profiling")
    assert all(script.flag(p.name) for p in found["thermal-profiling"].parameters)
