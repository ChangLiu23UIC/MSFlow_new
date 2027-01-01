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
    assert search.site_code("N-term Q", True) == ("nQ", "") and search.site_code("Any N-term", True) == ("n^", "")
    mods, unknown = search.parse_mods("Gln->pyro-Glu (N-term Q), Succinyl (K), HexNAc (ST)")
    assert [m[0] for m in mods] == [-17.0265, 100.016044, 203.079373] and not unknown
    # Unimod and SDRF files call the ubiquitin remnant "GG"
    mods, unknown = search.parse_mods("GG (K), GlyGly (K)")
    assert [m[0] for m in mods] == [114.04293, 114.04293] and not unknown
    mods, unknown = search.parse_mods("Biotin (K)")
    assert [m[0] for m in mods] == [226.077598] and not unknown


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


class _Reply:
    """A reply that gives `data` and then ends, as a dropped connection does."""

    def __init__(self, data, status):
        self.data, self.status = data, status

    def read(self, n):
        block, self.data = self.data[:n], self.data[n:]
        return block

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _server(monkeypatch, content, plan):
    """Stand in for PRIDE. `plan` yields, per connection, how many bytes it gives before it drops, or an error to raise."""
    calls, steps = [], iter(plan)
    def opener(request, timeout=0):
        start = int((request.get_header("Range") or "bytes=0-")[6:-1])
        calls.append(start)
        step = next(steps)
        if isinstance(step, Exception):
            raise step
        return _Reply(content[start:start + step], 206 if start else 200)
    monkeypatch.setattr(pride, "_open", opener)
    monkeypatch.setattr(pride.time, "sleep", lambda s: None)
    return calls


URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/01/PXD000001/a.raw"


def test_pride_download_carries_on_for_as_long_as_each_try_adds_something(monkeypatch, tmp_path):
    content = bytes(range(100))
    drop = ConnectionResetError("closed")
    calls = _server(monkeypatch, content, [30, drop, 30, drop, drop, 30, 30])   # seven connections, more than three
    log = []
    assert pride.download(URL, tmp_path / "a.raw", 100, log.append) is True
    assert (tmp_path / "a.raw").read_bytes() == content and not (tmp_path / "a.raw.part").exists()
    assert calls == [0, 30, 30, 60, 60, 60, 90]            # each one asks for the rest only


def test_pride_download_gives_up_after_tries_that_add_nothing(monkeypatch, tmp_path):
    calls = _server(monkeypatch, b"x" * 100, [30] + [ConnectionResetError("closed")] * 50)
    log = []
    assert pride.download(URL, tmp_path / "a.raw", 100, log.append) is False
    assert len(calls) == 1 + pride.EMPTY_TRIES
    assert (tmp_path / "a.raw.part").stat().st_size == 30  # kept for the next run
    assert "nothing new" in log[-1]


def test_pride_download_finishes_a_part_file_that_is_already_whole(monkeypatch, tmp_path):
    calls = _server(monkeypatch, b"x" * 100, [])
    (tmp_path / "a.raw.part").write_bytes(b"x" * 100)
    assert pride.download(URL, tmp_path / "a.raw", 100, print) is True and calls == []
    assert (tmp_path / "a.raw").stat().st_size == 100


def test_pride_goes_round_the_failed_files_once_more(monkeypatch, tmp_path):
    seen = []
    def download(url, target, size, log):
        seen.append(target.name)
        if seen.count(target.name) == 2 or target.name == "a.raw":
            target.write_bytes(b"x")
            return True
        return False
    monkeypatch.setattr(pride, "download", download)
    monkeypatch.setattr(pride.time, "sleep", lambda s: None)
    rows = [{"name": n, "bytes": 1, "url": URL, "status": ""} for n in ("a.raw", "b.raw", "c.raw")]
    (tmp_path / "c.raw").write_bytes(b"x")
    assert pride.fetch_all(rows, tmp_path, lambda text: None) == 0
    assert seen == ["a.raw", "b.raw", "b.raw"]
    assert [r["status"] for r in rows] == ["downloaded", "downloaded", "already there"]


def test_search_counts_each_peptide_and_protein_once_over_the_samples(tmp_path):
    work, out = tmp_path / "results", tmp_path / "out"
    out.mkdir()
    for sample, peptides, proteins in (("s1", ["AAK", "CCK"], ["P1", "P2"]), ("s2", ["AAK", "DDK"], ["P1", "P3"])):
        (work / sample).mkdir(parents=True)
        (work / sample / "psm.tsv").write_text("Spectrum\tPeptide\n" + "".join(f"{sample}.{n}\t{p}\n" for n, p in enumerate(peptides * 2)), encoding="utf-8")
        (work / sample / "peptide.tsv").write_text("Peptide\tProtein ID\n" + "".join(f"{p}\tP1\n" for p in peptides), encoding="utf-8")
        (work / sample / "protein.tsv").write_text("Protein\tProtein ID\tGene\tTotal Spectral Count\n" + "".join(f"sp|{p}|X\t{p}\tG\t3\n" for p in proteins), encoding="utf-8")
    counts = search.gather(work, out, "lfq", [])
    assert counts == {"psm": 8, "peptide": 3, "protein": 3}
    assert len((out / "peptides.tsv").read_text(encoding="utf-8").splitlines()) == 5     # the table still has every row


def test_several_organisms_make_one_database(monkeypatch, tmp_path, capsys):
    fasta = load("download-fasta/scripts/download_fasta.py")
    asked = []
    def download_file(url, path):
        asked.append(url)
        human = "UP000005640" in url
        text = ">sp|P1|A_HUMAN\nMKT\n>sp|P9|SHARED\nMAA\n" if human else ">sp|P2|B_MOUSE\nMSS\n>sp|P9|SHARED\nMAA\n"
        Path(path).write_text(text, encoding="utf-8")
        return len(text)
    monkeypatch.setattr(fasta, "download_file", download_file)
    out = tmp_path / "db.fasta"
    monkeypatch.setattr(sys, "argv", ["x", "--organism", "Homo sapiens, Mus musculus", "--reviewed_only", "--output", str(out)])
    fasta.main()
    assert len(asked) == 2 and all("reviewed%3Atrue" in u for u in asked)
    assert out.read_text(encoding="utf-8").count(">") == 3            # the entry both have is kept once
    assert [p.name for p in tmp_path.glob("*.fasta")] == ["db.fasta"]  # no part files left to be read as databases
    assert "Homo sapiens: 2" in capsys.readouterr().out


def test_merge_tables_joins_on_the_key_and_keeps_each_tables_numbers(tmp_path):
    (tmp_path / "a.csv").write_text("Protein,Gene,s1\nP1,G1,10\nP2,G2,20\n", encoding="utf-8")
    (tmp_path / "b.tsv").write_text("Protein\tGene\ts1\ts9\nP2\tG2\t5\t1\nP3\tG3\t7\t2\n", encoding="utf-8")
    script = str(SKILLS / "merge-tables/scripts/merge_tables.py")
    done = subprocess.run([sys.executable, script, "--inputs", str(tmp_path / "a.csv"), str(tmp_path / "b.tsv"),
                           "--output", str(tmp_path / "m.csv")], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    lines = (tmp_path / "m.csv").read_text(encoding="utf-8").splitlines()
    assert lines[0] == "Protein,Gene,s1_x,s1_y,s9"
    assert lines[1:] == ["P1,G1,10.0,,", "P2,G2,20.0,5.0,1.0", "P3,G3,,7.0,2.0"]
    done = subprocess.run([sys.executable, script, "--inputs", str(tmp_path / "a.csv"), str(tmp_path / "b.tsv"),
                           "--output", str(tmp_path / "m.csv"), "--on", "Accession"], capture_output=True, text=True)
    assert done.returncode != 0 and "no column 'Accession'" in done.stderr
    found = skills.load(SKILLS)
    assert found["merge-tables"].runnable and execute.script_for(SKILLS / "merge-tables").flag("inputs") == "--inputs"
