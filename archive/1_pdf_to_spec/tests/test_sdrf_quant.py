from msflow_spec.sdrf import parse_sdrf_text

HEADER = (
    "source name\tcharacteristics[organism]\tcharacteristics[phenotype]\t"
    "comment[data file]\tcomment[label]\n"
)


def _sdrf(rows):
    return HEADER + "".join(rows)


def _tmt_row(sample, group, plex, channel):
    return f"{sample}\tHomo sapiens\t{group}\tLCMS_TMT{plex}_Frac1.raw\tTMT{channel}\n"


def test_tmt_channel_count_produces_a_plexed_vocabulary_value():
    channels = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131"]
    rows = [_tmt_row(f"S{i}", "ctrl" if i < 5 else "treat", 1, c)
            for i, c in enumerate(channels)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["n_label_channels"] == 10
    assert out["quant_strategy"] == "TMT-10plex"
    assert out["quant_flag"] is None


def test_label_free_has_no_channel_count():
    rows = [f"S{i}\tHomo sapiens\tctrl\trun{i}.wiff\tAC=MS:1002038;NT=label free sample\n"
            for i in range(4)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["quant_strategy"] == "LFQ"
    assert out["n_label_channels"] is None
    assert out["quant_flag"] is None


def test_illegal_channel_count_is_flagged_not_snapped():
    channels = ["114", "115", "116", "117", "118", "119", "121", "113", "120"]  # 9
    rows = [_tmt_row(f"S{i}", "ctrl", 1, c) for i, c in enumerate(channels)]
    text = _sdrf(rows).replace("TMT1", "iTRAQ1").replace("\tTMT", "\tiTRAQ")
    out = parse_sdrf_text(text)
    assert out["n_label_channels"] == 9
    assert out["quant_strategy"] == "iTRAQ"      # NOT iTRAQ-8plex
    assert out["quant_flag"] == "review"


def test_channels_are_counted_per_plex_not_across_plexes():
    """Two 10-plex batches are still a 10-plex experiment, not a 20-plex one."""
    channels = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131"]
    rows = [_tmt_row(f"A{i}", "ctrl", 1, c) for i, c in enumerate(channels)]
    rows += [_tmt_row(f"B{i}", "treat", 2, c) for i, c in enumerate(channels)]
    out = parse_sdrf_text(_sdrf(rows))
    assert out["n_label_channels"] == 10
    assert out["quant_strategy"] == "TMT-10plex"
