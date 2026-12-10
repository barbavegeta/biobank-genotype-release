from biobank_release.trace import parse_bytes, parse_duration, summarise


def test_parse_duration_and_bytes():
    assert parse_duration("1h 2m 3s") == 3723
    assert abs(parse_duration("345ms") - 0.345) < 1e-9
    assert parse_bytes("1.5 GB") == 1.5 * 1024 ** 3
    assert parse_bytes("-") != parse_bytes("-")  # nan


def test_summarise(tmp_path):
    f = tmp_path / "trace.tsv"
    f.write_text("task_id\tprocess\tstatus\trealtime\tpeak_rss\n"
                 "1\tPREPARE:KING_TABLE\tCOMPLETED\t1m 0s\t2 GB\n"
                 "2\tSIMULATE:SIM_PLATE\tCOMPLETED\t10s\t1 GB\n"
                 "3\tSIMULATE:SIM_PLATE\tCOMPLETED\t20s\t1.5 GB\n")
    proc, stage = summarise(f)
    assert stage.set_index("stage").loc["SIMULATE", "total_realtime_s"] == 30
    assert proc.set_index("step").loc["SIM_PLATE", "peak_rss_gb"] == 1.5
