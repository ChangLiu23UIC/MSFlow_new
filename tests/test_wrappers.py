"""The scripts that drive outside programs: what they write for the program, without running it."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

from msflow import config, execute, skills

SKILLS = config.skills_dir()


def load(path: str):
    spec = importlib.util.spec_from_file_location(Path(path).stem, SKILLS / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


search = load("mzml-database-search/scripts/fragpipe_search.py")
pride = load("download-pride-files/scripts/download_pride.py")

FIX = "0.0,N-Term Peptide,true,-1; 57.02146,C (cysteine),true,-1; 229.16293,K (lysine),true,-1; 0.0,M (methionine),true,-1"
VAR = "15.9949,M,true,3; 42.0106,[^,true,1; 79.96633,STY,false,3; 229.16293,n^,true,1; 0.0,site_05,false,1"


def test_modifications_are_read_by_name_site_and_mass():
    mods, unknown = search.parse_mods("Oxidation (M), Acetyl (Protein N-term); Phospho (STY), 114.04293 (K), Sparkle (Q)")
    assert [(m, s) for m, s, _ in mods] == [(15.9949, "M"), (42.0106, "Protein N-term"), (79.96633, "STY"), (114.04293, "K")]
    assert unknown == ["Sparkle (Q)"]
    assert search.site_code("Protein N-term", True) == ("[^", "") and search.site_code("N-term", False) == ("n^", "")
    assert search.site_code("STY", True) == ("", "STY")


def test_tolerance_units():
    assert search.tolerance("20 ppm", "x", 1) == (20, 1)
    assert search.tolerance("0.02 Da", "x", 5) == (0.02, 0)
    assert search.tolerance("20 mDa", "x", 5) == (0.02, 0)
    assert search.tolerance("0.5", "x", 5) == (0.5, 0)        # no unit and small: Da
    assert search.tolerance("20", "x", 5) == (20, 1)          # no unit and large: ppm


def test_given_modifications_replace_the_defaults_but_never_the_label():
    settings = {"msfragger.table.fix-mods": FIX, "msfragger.table.var-mods": VAR}
    fixed, _ = search.parse_mods("Propionamide (C)")
    variable, _ = search.parse_mods("Oxidation (M), Phospho (STY)")
    search.set_mods(settings, fixed, variable, None, [])
    fix = settings["msfragger.table.fix-mods"]
    assert "71.03711,C (cysteine)" in fix and "57.02146" not in fix
    assert "229.16293,K (lysine)" in fix                      # the TMT label stays
    rows = settings["msfragger.table.var-mods"].split("; ")
    assert rows[:3] == ["229.16293,n^,true,1", "15.9949,M,true,3", "79.96633,STY,true,3"]
    assert len(rows) == 16 and "42.0106" not in settings["msfragger.table.var-mods"]


def test_untouched_modifications_keep_fragpipes_defaults():
    settings = {"msfragger.table.fix-mods": FIX, "msfragger.table.var-mods": VAR}
    search.set_mods(settings, None, None, None, [])
    assert settings == {"msfragger.table.fix-mods": FIX, "msfragger.table.var-mods": VAR}


def test_decoys_are_found_or_added(tmp_path):
    plain = tmp_path / "db.fasta"
    plain.write_text(">sp|P1|A\nMKTAY\nIAK\n>sp|P2|B\nMSSR\n", encoding="utf-8")
    assert search.decoy_tag(plain) == (None, 2)
    both = tmp_path / "both.fasta"
    search.add_decoys(plain, both)
    assert search.decoy_tag(both) == ("rev_", 4)
    assert ">rev_sp|P1|A\nKAIYATKM\n" in both.read_text(encoding="utf-8")


def test_samples_file_names_the_experiments(tmp_path):
    files = [tmp_path / "a_F1.mzML", tmp_path / "a_F2.mzML", tmp_path / "b.mzML"]
    assert search.samples(files, "lfq")[0] == [("a_F1", ""), ("a_F2", ""), ("b", "")]
    assert search.samples(files, "tmt10")[0] == [("plex1", "")] * 3
    (tmp_path / "samples.tsv").write_text("file\texperiment\treplicate\na_F1.mzML\tcontrol\t1\na_F2\tcontrol\t1\n", encoding="utf-8")
    named, from_table = search.samples(files, "lfq")
    assert from_table and named == [("control", "1"), ("control", "1"), ("b", "")]


def test_search_without_fragpipe_says_where_to_set_it(tmp_path):
    done = subprocess.run([sys.executable, str(SKILLS / "mzml-database-search/scripts/fragpipe_search.py"), "--mzml_input", str(tmp_path),
                           "--fasta_db", "x.fasta", "--output_dir", str(tmp_path / "out")],
                          capture_output=True, text=True, env={"SYSTEMROOT": "C:/Windows", "PATH": ""})
    assert done.returncode == 1 and "tools.yaml" in done.stdout


def test_pride_downloads_only_from_ebi_over_https():
    pride.check_url("https://ftp.pride.ebi.ac.uk/pride/data/archive/2012/03/PXD000001/a.raw")
    for bad in ("http://ftp.pride.ebi.ac.uk/a.raw", "https://example.org/a.raw", "https://ebi.ac.uk.example.org/a.raw", "ftp://ftp.pride.ebi.ac.uk/a"):
        with pytest.raises(ValueError):
            pride.check_url(bad)
    entry = {"publicFileLocations": [{"value": "prd_ascp@fasp.ebi.ac.uk:pride/x"},
                                     {"value": "ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2012/03/PXD000001/my file.raw"}]}
    assert pride.https_address(entry) == "https://ftp.pride.ebi.ac.uk/pride/data/archive/2012/03/PXD000001/my%20file.raw"


def test_pride_refuses_a_bad_accession(tmp_path):
    done = subprocess.run([sys.executable, str(SKILLS / "download-pride-files/scripts/download_pride.py"),
                           "--accession", "PXD1; rm", "--output_dir", str(tmp_path)], capture_output=True, text=True)
    assert done.returncode != 0 and "not a PRIDE accession" in done.stderr


def psm_table(path: Path) -> None:
    rows = ["Spectrum\tPeptide\tPurity\tIs Unique\tProtein ID\tGene\tIntensity channel_126\tIntensity channel_127N\tIntensity channel_127C"]
    for n in range(20):
        protein = "P1" if n < 10 else "P2"
        rows.append(f"s{n}\tPEP{n}\t0.9\ttrue\t{protein}\tG{protein}\t100\t200\t0")
    rows.append("s98\tPEPX\t0.2\ttrue\tP1\tGP1\t1000000\t1\t0")        # impure
    rows.append("s99\tPEPY\t0.9\tfalse\tP1\tGP1\t1000000\t1\t0")       # shared
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def tmt(tmp_path, *extra):
    psm_table(tmp_path / "psm_search_results.tsv")
    done = subprocess.run([sys.executable, str(SKILLS / "tmt-reporter-quant/scripts/tmt_quant.py"), "--input", str(tmp_path / "psm_search_results.tsv"),
                           "--output", str(tmp_path / "protein_matrix.csv"), "--plex", "tmt10", *extra], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    lines = (tmp_path / "protein_matrix.csv").read_text(encoding="utf-8").splitlines()
    return lines[0].split(","), [line.split(",") for line in lines[1:]], (tmp_path / "tmt_quant_log.txt").read_text(encoding="utf-8")


def test_tmt_sums_per_protein_filters_and_evens_out_channels(tmp_path):
    head, rows, log = tmt(tmp_path, "--channel_map", json.dumps({"126": "control", "127N": "treated"}))
    assert head == ["Protein", "Gene", "control", "treated", "channel_127C"]
    assert rows[0][:2] == ["P1", "GP1"]
    assert float(rows[0][2]) == pytest.approx(1500) and float(rows[0][3]) == pytest.approx(1500)   # 1000 and 2000 evened out
    assert rows[0][4] == "" and "channel_127C" in log         # no signal is empty, and the unused channel is named
    assert "P1,10" in (tmp_path / "psm_counts.csv").read_text(encoding="utf-8")   # the impure and the shared PSM are not counted


def test_tmt_reference_channel_gives_ratios(tmp_path):
    head, rows, _ = tmt(tmp_path, "--normalization", "none", "--reference_channel", "126")
    assert head == ["Protein", "Gene", "channel_127N", "channel_127C"]
    assert float(rows[0][2]) == pytest.approx(2.0)


def test_working_folders_are_not_passed_on(tmp_path):
    (tmp_path / "_fragpipe" / "results").mkdir(parents=True)
    (tmp_path / "_fragpipe" / "results" / "psm.tsv").write_text("x", encoding="utf-8")
    (tmp_path / "protein_matrix.csv").write_text("x", encoding="utf-8")
    assert [p.name for p in execute._files(tmp_path)] == ["protein_matrix.csv"]


def test_search_step_is_wired_from_download_and_database(tmp_path):
    found = skills.load(SKILLS)
    raw, fasta = tmp_path / "01_get" / "a.raw", tmp_path / "02_db" / "human.fasta"
    other = tmp_path / "01_get" / "pride_files.tsv"
    node = {"id": "search", "skill": "mzml-database-search",
            "parameters": {"mzml_input": "C:/somewhere/else", "fasta_db": "x", "quantification": "tmt10", "variable_mods": "Oxidation (M),Phospho (STY)"}}
    script = execute.script_for(SKILLS / "mzml-database-search")
    cmd, notes, problem = execute.command(node, found["mzml-database-search"], script, tmp_path / "03_search",
                                          [(found["download-pride-files"], raw), (found["download-pride-files"], other),
                                           (found["download-fasta"], fasta)], "python")
    assert not problem
    assert f"--mzml_input={raw}" in cmd and f"--fasta_db={fasta}" in cmd and f"--output_dir={tmp_path / '03_search'}" in cmd
    assert "--quantification=tmt10" in cmd and "--variable_mods=Oxidation (M),Phospho (STY)" in cmd
