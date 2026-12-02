"""Pre-flight checks. FASTQ fixtures are generated per test: they must be gzipped and some
deliberately corrupt."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from splice_cohort_quant.preflight import (
    FastqStat,
    PreflightError,
    detect_encoding,
    head_records,
    inventory,
    pair_head_check,
    profile_fastq,
    scan_full,
    tier2_report,
)

P33 = "IIIIIIIIII"          # ord 73 — valid in +33, ambiguous alone
P33_LOW = "!!!!!!!!!!"      # ord 33 — only possible in +33
P64 = "hhhhhhhhhh"          # ord 104 — only possible in +64


def write_fastq(path: Path, n: int, seq_len: int = 10, qual: str = P33_LOW,
                prefix: str = "READ", mate: str = "1") -> Path:
    recs = []
    for i in range(n):
        recs += [f"@{prefix}{i}/{mate}", "A" * seq_len, "+", qual[:seq_len]]
    path.write_bytes(gzip.compress(("\n".join(recs) + "\n").encode()))
    return path


def sheet(runs: list[str]) -> pd.DataFrame:
    return pd.DataFrame({"srr_run": runs})


# --- inventory ----------------------------------------------------------------------


def test_inventory_complete_pairs(tmp_path: Path) -> None:
    for run in ("SRR001", "SRR002"):
        for m in ("1", "2"):
            write_fastq(tmp_path / f"{run}_{m}.fastq.gz", 4, mate=m)
    inv = inventory(tmp_path, sheet(["SRR001", "SRR002"]))
    assert inv.n_complete == 2 and inv.ok


def test_inventory_reports_missing_run(tmp_path: Path) -> None:
    write_fastq(tmp_path / "SRR001_1.fastq.gz", 4)
    write_fastq(tmp_path / "SRR001_2.fastq.gz", 4, mate="2")
    inv = inventory(tmp_path, sheet(["SRR001", "SRR999"]))
    assert inv.missing_runs == ["SRR999"]
    assert not inv.ok


def test_inventory_reports_half_pair(tmp_path: Path) -> None:
    write_fastq(tmp_path / "SRR001_1.fastq.gz", 4)
    inv = inventory(tmp_path, sheet(["SRR001"]))
    assert inv.incomplete == {"SRR001": ["_1"]}
    assert inv.n_complete == 0


def test_inventory_flags_split3_leftover(tmp_path: Path) -> None:
    """fasterq-dump --split-3 emits <RUN>.fastq for unpaired reads."""
    write_fastq(tmp_path / "SRR001_1.fastq.gz", 4)
    write_fastq(tmp_path / "SRR001_2.fastq.gz", 4, mate="2")
    write_fastq(tmp_path / "SRR001.fastq.gz", 2)
    inv = inventory(tmp_path, sheet(["SRR001"]))
    assert inv.n_complete == 1
    assert [p.name for p in inv.unpaired_extra] == ["SRR001.fastq.gz"]
    assert inv.ok  # a decision to make, not a failure


def test_inventory_flags_run_not_in_samplesheet(tmp_path: Path) -> None:
    write_fastq(tmp_path / "SRR001_1.fastq.gz", 4)
    write_fastq(tmp_path / "SRR001_2.fastq.gz", 4, mate="2")
    write_fastq(tmp_path / "SRR777_1.fastq.gz", 4)
    inv = inventory(tmp_path, sheet(["SRR001"]))
    assert list(inv.unknown_runs) == ["SRR777"]


def test_inventory_is_sheet_driven_not_pattern_driven(tmp_path: Path) -> None:
    """GDC stems are UUIDs: the sheet says what to look for, filenames are not parsed."""
    uuid = "a391500c-fb9b-424f-838f-c797172f7da8"
    write_fastq(tmp_path / f"{uuid}_1.fastq.gz", 4)
    write_fastq(tmp_path / f"{uuid}_2.fastq.gz", 4, mate="2")
    (tmp_path / f"{uuid}.done").write_text("ok\n")  # GDC sidecar, not a FASTQ
    (tmp_path / "tmp").mkdir()
    inv = inventory(tmp_path, sheet([uuid]))
    assert inv.n_complete == 1 and inv.ok


def test_inventory_reports_other_mate_conventions_as_unknown(tmp_path: Path) -> None:
    """sample_A_R1 is not sample_A_1: the run is missing and the file is unclaimed."""
    write_fastq(tmp_path / "sample_A_R1.fastq.gz", 4)
    inv = inventory(tmp_path, sheet(["sample_A"]))
    assert inv.missing_runs == ["sample_A"]
    assert list(inv.unknown_runs) == ["sample_A_R1"]
    assert not inv.ok


def test_inventory_rejects_non_directory(tmp_path: Path) -> None:
    with pytest.raises(PreflightError, match="not a directory"):
        inventory(tmp_path / "nope", sheet([]))


# --- encoding — the Phred+64 trap ---------------------------------------------------


def test_encoding_phred33_when_low_chars_present() -> None:
    assert detect_encoding([P33_LOW]) == "phred+33"


def test_encoding_phred64_when_high_chars_and_no_low() -> None:
    assert detect_encoding([P64]) == "phred+64"


def test_encoding_ambiguous_is_not_assumed_phred33() -> None:
    """Range consistent with both. Must say so rather than guess."""
    assert detect_encoding([P33]) == "ambiguous"


def test_encoding_rejects_impossible_char() -> None:
    with pytest.raises(PreflightError, match="below Phred"):
        detect_encoding([" "])  # ord 32


# --- profiling ----------------------------------------------------------------------


def test_profile_fixed_length(tmp_path: Path) -> None:
    f = write_fastq(tmp_path / "a.fastq.gz", 100, seq_len=51)
    s = profile_fastq(f)
    assert (s.modal_len, s.variable_length, s.encoding) == (51, False, "phred+33")
    assert s.n_sampled == 100


def test_profile_detects_variable_length(tmp_path: Path) -> None:
    recs = ["@r1/1", "A" * 50, "+", "!" * 50, "@r2/1", "A" * 76, "+", "!" * 76]
    f = tmp_path / "v.fastq.gz"
    f.write_bytes(gzip.compress(("\n".join(recs) + "\n").encode()))
    s = profile_fastq(f)
    assert s.variable_length and (s.min_len, s.max_len) == (50, 76)


def test_profile_samples_only_n_records(tmp_path: Path) -> None:
    f = write_fastq(tmp_path / "big.fastq.gz", 5000, seq_len=51)
    assert profile_fastq(f, n=100).n_sampled == 100


def test_head_records_rejects_truncated_record(tmp_path: Path) -> None:
    f = tmp_path / "t.fastq.gz"
    f.write_bytes(gzip.compress(b"@r1/1\nAAAA\n+\n"))  # missing qual line
    with pytest.raises(PreflightError, match="truncated"):
        head_records(f)


def test_head_records_rejects_malformed(tmp_path: Path) -> None:
    f = tmp_path / "m.fastq.gz"
    f.write_bytes(gzip.compress(b"r1\nAAAA\n+\n!!!!\n"))  # no @
    with pytest.raises(PreflightError, match="malformed"):
        head_records(f)


def test_empty_file_rejected(tmp_path: Path) -> None:
    f = tmp_path / "e.fastq.gz"
    f.write_bytes(gzip.compress(b""))
    with pytest.raises(PreflightError, match="no records"):
        head_records(f)


# --- pairing ------------------------------------------------------------------------


def test_matching_pair_has_no_problems(tmp_path: Path) -> None:
    a = write_fastq(tmp_path / "a_1.fastq.gz", 10, mate="1")
    b = write_fastq(tmp_path / "a_2.fastq.gz", 10, mate="2")
    assert pair_head_check(a, b) == []


def test_diverging_read_ids_detected(tmp_path: Path) -> None:
    a = write_fastq(tmp_path / "a_1.fastq.gz", 10, prefix="READ", mate="1")
    b = write_fastq(tmp_path / "b_2.fastq.gz", 10, prefix="OTHER", mate="2")
    problems = pair_head_check(a, b)
    assert problems and "diverge at record #1" in problems[0]


def test_unequal_head_counts_detected(tmp_path: Path) -> None:
    a = write_fastq(tmp_path / "a_1.fastq.gz", 10, mate="1")
    b = write_fastq(tmp_path / "a_2.fastq.gz", 5, mate="2")
    assert any("counts differ" in p for p in pair_head_check(a, b))


# --- tier 3 -------------------------------------------------------------------------


def test_scan_full_counts_records(tmp_path: Path) -> None:
    f = write_fastq(tmp_path / "a.fastq.gz", 250)
    assert scan_full(f) == (250, None)


def test_scan_full_detects_truncated_gzip(tmp_path: Path) -> None:
    good = gzip.compress(("\n".join(["@r/1", "AAAA", "+", "!!!!"] * 100) + "\n").encode())
    f = tmp_path / "trunc.fastq.gz"
    f.write_bytes(good[: len(good) // 2])
    _, err = scan_full(f)
    assert err is not None and "gzip error" in err


def test_scan_full_detects_bad_line_count(tmp_path: Path) -> None:
    f = tmp_path / "odd.fastq.gz"
    f.write_bytes(gzip.compress(b"@r1/1\nAAAA\n+\n!!!!\n@r2/1\nAAAA\n"))
    _, err = scan_full(f)
    assert err is not None and "multiple of 4" in err


# --- report -------------------------------------------------------------------------


def test_tier2_report_shape(tmp_path: Path) -> None:
    for run in ("SRR001", "SRR002"):
        for m in ("1", "2"):
            write_fastq(tmp_path / f"{run}_{m}.fastq.gz", 20, seq_len=51, mate=m)
    df = tier2_report(inventory(tmp_path, sheet(["SRR001", "SRR002"])))
    assert len(df) == 2
    assert set(df["read_len_1"]) == {51}
    assert (df["pair_problems"] == "").all()
    assert set(df["encoding"]) == {"phred+33"}


# --- sample selection ---------------------------------------------------------------


def _inv_sheet(n: int, cohorts: list[str]):
    from splice_cohort_quant.preflight import Inventory
    runs = [f"SRR{i:03d}" for i in range(1, n + 1)]
    inv = Inventory(paired={r: {"_1": Path(f"{r}_1"), "_2": Path(f"{r}_2")} for r in runs})
    return inv, pd.DataFrame({"srr_run": runs, "cohort": cohorts})


def test_select_spreads_across_cohorts() -> None:
    from splice_cohort_quant.preflight import select_runs
    inv, sh = _inv_sheet(6, ["I", "I", "I", "II", "II", ""])
    picked = select_runs(inv, sh, 2)
    assert [sh.set_index("srr_run")["cohort"][r] for r in picked] == ["I", "II"]


def test_select_puts_nbm_after_both_tumour_cohorts() -> None:
    from splice_cohort_quant.preflight import select_runs
    inv, sh = _inv_sheet(6, ["I", "I", "I", "II", "II", ""])
    assert select_runs(inv, sh, 3)[2] == "SRR006"


def test_select_all_when_n_exceeds_available() -> None:
    from splice_cohort_quant.preflight import select_runs
    inv, sh = _inv_sheet(3, ["I", "II", ""])
    assert len(select_runs(inv, sh, 99)) == 3
    assert len(select_runs(inv, sh, None)) == 3


def test_select_explicit_runs() -> None:
    from splice_cohort_quant.preflight import select_runs
    inv, sh = _inv_sheet(4, ["I", "I", "II", "II"])
    assert select_runs(inv, sh, 2, only=["SRR003"]) == ["SRR003"]


def test_select_rejects_unknown_explicit_run() -> None:
    from splice_cohort_quant.preflight import PreflightError, select_runs
    inv, sh = _inv_sheet(2, ["I", "II"])
    with pytest.raises(PreflightError, match="not among complete pairs"):
        select_runs(inv, sh, None, only=["SRR999"])
