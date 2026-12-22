"""The sequence-logo skill: residue counts, information content, the comparison with a background and motif counts."""

import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from msflow import config, execute, skills

SKILLS = config.skills_dir()
SCRIPT = str(SKILLS / "sequence-logo/scripts/sequence_logo.py")

# centre: S six times, T twice. +1: P six times. -2: R four times.
SITES = ["RASPA", "RASPG", "RLSPK", "RGTPE", "AASPL", "GLTPK", "KDSAE", "EDSGK"]
# +1: P once in ten. -2: R once in ten.
BACKGROUND = ["AASAA", "GLSGK", "KDTAE", "EDSGK", "LLSLL", "AKSEE", "GGTGG", "VVSPV", "RISAI", "DESDD"]


def run(*args):
    return subprocess.run([sys.executable, SCRIPT, *map(str, args)], capture_output=True, text=True)


def write(tmp_path):
    pd.DataFrame({"Gene": [f"G{i}" for i in range(8)], "Sequence window": SITES}).to_csv(tmp_path / "sites.csv", index=False)
    (tmp_path / "background.txt").write_text("\n".join(BACKGROUND) + "\n", encoding="utf-8")     # a bare list, no header


def test_logo_numbers_difference_and_motif_fractions(tmp_path):
    write(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.csv", "--input_background", tmp_path / "background.txt", "--output_dir", out,
               "--motifs", "S/T-P,R-x-S/T*", "[ST]*P")
    assert done.returncode == 0, done.stdout + done.stderr
    freq = pd.read_csv(out / "position_frequencies.csv").set_index(["position", "residue"])
    assert freq.loc[(0, "S"), "count"] == 6 and freq.loc[(0, "T"), "frequency"] == 0.25 and freq.loc[(1, "P"), "frequency"] == 0.75
    assert freq.loc[(-2, "R"), "count"] == 4 and (freq["n"] == 8).all()
    # position 0 holds S (3/4) and T (1/4): entropy 0.8113 bits; 20 letters and 8 sequences
    entropy = -(0.75 * np.log2(0.75) + 0.25 * np.log2(0.25))
    bits = np.log2(20) - entropy - 19 / (2 * np.log(2) * 8)
    assert abs(freq.loc[(0, "S"), "information_bits"] - bits) < 1e-9 and abs(freq.loc[(0, "S"), "height_bits"] - 0.75 * bits) < 1e-9
    assert abs(freq.groupby("position")["frequency"].sum() - 1).max() < 1e-12

    diff = pd.read_csv(out / "position_differences.csv").set_index(["position", "residue"])
    proline = diff.loc[(1, "P")]
    assert proline["percent"] == 75 and proline["background_percent"] == 10 and proline["difference"] == 65
    assert abs(proline["p_value"] - stats.fisher_exact([[6, 2], [1, 9]])[1]) < 1e-12 and proline["significant"]
    assert not diff.loc[(0, "S"), "significant"]                       # S is at the centre of both sets
    assert (1, "W") not in diff.index                                  # seen in neither set: nothing to test

    motifs = pd.read_csv(out / "motif_matches.csv").set_index("motif")
    assert motifs.loc["S/T-P", "n_matching"] == 6 and motifs.loc["S/T-P", "fraction"] == 0.75
    assert motifs.loc["[ST]*P", "n_matching"] == 6 and motifs.loc["R-x-S/T*", "fraction"] == 0.5
    assert motifs.loc["S/T-P", "background_n_matching"] == 1
    assert abs(motifs.loc["S/T-P", "p_value"] - stats.fisher_exact([[6, 2], [1, 9]])[1]) < 1e-12
    windows = pd.read_csv(out / "windows.csv")
    assert list(windows["window"]) == SITES and list(windows["motif_R-x-S/T*"]) == [True] * 4 + [False] * 4
    for name in ("logo_frequency.png", "logo_information.png", "logo_difference.png"):
        assert (out / name).stat().st_size > 2000


def test_t_test_on_presence_matches_scipy_and_bh_is_applied(tmp_path):
    write(tmp_path)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.csv", "--input_background", tmp_path / "background.txt", "--output_dir", out,
               "--test", "t-test", "--adjust_p")
    assert done.returncode == 0, done.stdout + done.stderr
    diff = pd.read_csv(out / "position_differences.csv")
    proline = diff[(diff["position"] == 1) & (diff["residue"] == "P")].iloc[0]
    expected = stats.ttest_ind([1] * 6 + [0] * 2, [1] + [0] * 9, equal_var=False).pvalue
    assert abs(proline["p_value"] - expected) < 1e-12
    assert np.allclose(diff["adj_p_value"], multipletests(diff["p_value"], method="fdr_bh")[1])
    assert list(diff["significant"]) == list(diff["adj_p_value"] <= 0.05)


def test_windows_cut_from_a_fasta_and_compared_with_its_composition(tmp_path):
    (tmp_path / "db.fasta").write_text(">sp|P1|ONE_HUMAN first\nMKRAS\nPLQ\n>sp|P2|TWO_HUMAN\nGGSPGG\n", encoding="utf-8")
    pd.DataFrame({"Protein": ["P1", "sp|P1|ONE_HUMAN", "TWO_HUMAN;P9", "P404", "P2"], "Position": [5, 1, 3, 2, 99]}).to_csv(tmp_path / "sites.csv", index=False)
    out = tmp_path / "out"
    done = run("--input", tmp_path / "sites.csv", "--input_fasta", tmp_path / "db.fasta", "--output_dir", out, "--flank", 2,
               "--fasta_background", "--test", "z-test")
    assert done.returncode == 0, done.stdout + done.stderr
    assert list(pd.read_csv(out / "windows.csv")["window"]) == ["RASPL", "__MKR", "GGSPG"]    # P404 unknown, 99 beyond the end
    assert "1 sites with a protein not in the FASTA, 1 with a position outside" in done.stdout
    diff = pd.read_csv(out / "position_differences.csv").set_index(["position", "residue"])
    serine = diff.loc[(0, "S")]                    # 2 of 3 centres are S; the FASTA has 2 S in 14 residues
    assert serine["background_count"] == 2 and serine["background_n"] == 14
    z = (2 / 3 - 2 / 14) / np.sqrt((2 / 14) * (12 / 14) / 3)
    assert abs(serine["p_value"] - 2 * stats.norm.sf(z)) < 1e-12
    assert pd.read_csv(out / "position_frequencies.csv").query("position == -2")["n"].iloc[0] == 2   # one window is padded there

    bond = run("--input", tmp_path / "sites.csv", "--input_fasta", tmp_path / "db.fasta", "--output_dir", tmp_path / "bond", "--flank", 2,
               "--site_type", "bond_before")
    assert bond.returncode == 0, bond.stdout + bond.stderr
    assert list(pd.read_csv(tmp_path / "bond/windows.csv")["window"]) == ["RASP", "__MK", "GGSP"]
    assert sorted(pd.read_csv(tmp_path / "bond/position_frequencies.csv")["position"].unique()) == [-2, -1, 1, 2]


def test_errors_name_what_is_wrong_and_the_parameters_are_flags(tmp_path):
    (tmp_path / "ragged.txt").write_text("RASPA\nRASP\nRLSPK\n", encoding="utf-8")
    done = run("--input", tmp_path / "ragged.txt", "--output_dir", tmp_path / "out")
    assert done.returncode != 0 and "not all the same length" in done.stderr and "5 (2 sequences)" in done.stderr
    write(tmp_path)
    done = run("--input", tmp_path / "sites.csv", "--output_dir", tmp_path / "out", "--sequence_column", "Window")
    assert done.returncode != 0 and "no column 'Window'" in done.stderr and "Sequence window" in done.stderr
    found = skills.load(SKILLS)
    assert found["sequence-logo"].runnable
    script = execute.script_for(SKILLS / "sequence-logo")
    assert all(script.flag(p.name) for p in found["sequence-logo"].parameters)
