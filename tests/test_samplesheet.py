"""Samplesheet loader and validator. Each case builds a tiny sheet in tmp_path so the
failure being tested is the only thing in the file."""

from __future__ import annotations

import textwrap
from pathlib import Path

import pandas as pd
import pytest

from splice_cohort_quant.samplesheet import (
    TIMEPOINTS,
    SamplesheetError,
    called_timepoints,
    dx_rel_pairs,
    load_samplesheet,
    read_len_per_mate,
    read_samplesheet,
    validate_samplesheet,
)

HEADER = (
    "sample_id\tpatient\ttimepoint\ttissue\tcohort\tblast_depleted\t"
    "instrument\tavg_spot_len\tlibrary_selection\tsrr_run"
)


def row(
    sample_id: str,
    patient: str,
    timepoint: str,
    *,
    tissue: str = "BM",
    cohort: str = "I",
    blast_depleted: str = "FALSE",
    instrument: str = "Illumina HiSeq 2500",
    avg_spot_len: str = "102",
    library_selection: str = "PolyA",
    srr_run: str | None = None,
) -> str:
    srr_run = srr_run or f"SRR{abs(hash(sample_id)) % 10_000_000:07d}"
    return "\t".join(
        [
            sample_id,
            patient,
            timepoint,
            tissue,
            cohort,
            blast_depleted,
            instrument,
            avg_spot_len,
            library_selection,
            srr_run,
        ]
    )


def write_sheet(tmp_path: Path, *rows: str, header: str = HEADER) -> Path:
    path = tmp_path / "samples.tsv"
    path.write_text("\n".join(["# a comment line", header, *rows]) + "\n")
    return path


@pytest.fixture
def valid_sheet(tmp_path: Path) -> Path:
    """One complete tumour pair, one pair with unknown read length, one NBM control."""
    return write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR0000001"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR0000002"),
        row("P_102_Dx", "P_102", "Dx", cohort="II", blast_depleted="TRUE",
            avg_spot_len="", srr_run="SRR0000003"),
        row("P_102_Rel", "P_102", "Rel", cohort="II", blast_depleted="TRUE",
            avg_spot_len="", tissue="PB_apheresis", srr_run="SRR0000004"),
        row("NBM_01", "NBM_01", "NBM", cohort="", blast_depleted="",
            avg_spot_len="", srr_run="SRR0000005"),
    )


# --- loading ---------------------------------------------------------------------------


def test_load_skips_comments_and_reads_all_rows(valid_sheet: Path) -> None:
    df = load_samplesheet(valid_sheet)
    assert len(df) == 5
    assert list(df["sample_id"])[:2] == ["P_001_Dx", "P_001_Rel"]


def test_load_accepts_interspersed_comment_lines(tmp_path: Path) -> None:
    path = tmp_path / "samples.tsv"
    path.write_text(
        textwrap.dedent(f"""\
        # header block
        # spanning several lines
        {HEADER}
        {row("P_001_Dx", "P_001", "Dx", srr_run="SRR1")}
        {row("P_001_Rel", "P_001", "Rel", srr_run="SRR2")}
        """)
    )
    assert len(read_samplesheet(path)) == 2


def test_valid_sheet_passes(valid_sheet: Path) -> None:
    df = read_samplesheet(valid_sheet)  # must not raise
    assert set(df["timepoint"]) == {"Dx", "Rel", "NBM"}


# --- unknown read length ---------------------------------------------------------------


def test_unknown_read_length_stays_na(valid_sheet: Path) -> None:
    """Blank avg_spot_len must survive as pd.NA --- not 0, not NaN-as-float, not imputed."""
    df = read_samplesheet(valid_sheet)
    assert df["avg_spot_len"].dtype == "Int64"

    known = df.loc[df["sample_id"] == "P_001_Dx", "avg_spot_len"].iloc[0]
    assert known == 102

    unknown = df.loc[df["sample_id"] == "P_102_Dx", "avg_spot_len"].iloc[0]
    assert unknown is pd.NA
    assert df["avg_spot_len"].isna().sum() == 3


def test_unknown_read_length_is_not_imputed_from_pair_mate(tmp_path: Path) -> None:
    """One timepoint known, the other blank: the blank one stays blank."""
    path = write_sheet(
        tmp_path,
        row("P_025_Dx", "P_025", "Dx", avg_spot_len="", srr_run="SRR1"),
        row("P_025_Rel", "P_025", "Rel", avg_spot_len="200", srr_run="SRR2"),
    )
    df = read_samplesheet(path)
    assert df.loc[df["timepoint"] == "Dx", "avg_spot_len"].iloc[0] is pd.NA
    assert df.loc[df["timepoint"] == "Rel", "avg_spot_len"].iloc[0] == 200


def test_read_len_per_mate(valid_sheet: Path) -> None:
    df = read_samplesheet(valid_sheet)
    per_mate = read_len_per_mate(df)
    assert per_mate.dtype == "Int64"
    assert per_mate.iloc[0] == 51  # 102 total spot length over two mates
    assert per_mate.iloc[2] is pd.NA


def test_non_positive_read_length_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", avg_spot_len="0", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR2"),
    )
    with pytest.raises(SamplesheetError, match="avg_spot_len must be positive"):
        read_samplesheet(path)


# --- identifier checks -----------------------------------------------------------------


def test_duplicate_sample_id_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Dx", "P_001", "Rel", srr_run="SRR2"),
    )
    with pytest.raises(SamplesheetError, match="duplicate sample_id: P_001_Dx"):
        read_samplesheet(path)


def test_duplicate_srr_run_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR1"),
    )
    with pytest.raises(SamplesheetError, match="duplicate srr_run: SRR1"):
        read_samplesheet(path)


def test_sample_id_need_not_carry_patient_prefix(tmp_path: Path) -> None:
    """GDC sample IDs do not embed the case ID; pairing comes from patient alone."""
    path = write_sheet(
        tmp_path,
        row("BA2044-01", "2044", "Dx", srr_run="a391500c"),
        row("BA2044-02", "2044", "Rel", srr_run="b7e0c1d2"),
    )
    assert list(dx_rel_pairs(read_samplesheet(path))) == ["2044"]


def test_blank_srr_run_rejected(tmp_path: Path) -> None:
    """An empty stem would look up _1.fastq.gz and report it missing; say so directly."""
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run=" "),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR2"),
    )
    with pytest.raises(SamplesheetError, match="srr_run is empty"):
        read_samplesheet(path)


def test_missing_required_column_rejected(tmp_path: Path) -> None:
    header = HEADER.replace("\tsrr_run", "")
    path = tmp_path / "samples.tsv"
    path.write_text(
        header + "\nP_001_Dx\tP_001\tDx\tBM\tI\tFALSE\tHiSeq\t102\tPolyA\n"
    )
    with pytest.raises(SamplesheetError, match="missing required column.*srr_run"):
        read_samplesheet(path)


def test_sra_columns_are_optional(tmp_path: Path) -> None:
    """A GDC-built sheet has no cohort, blast_depleted, instrument, avg_spot_len or
    library_selection; the five required columns are enough."""
    path = tmp_path / "samples.tsv"
    path.write_text(
        "sample_id\tpatient\ttimepoint\ttissue\tsrr_run\n"
        "2044_Dx\t2044\tDx\tBM\tuuid-a\n"
        "2044_Rel\t2044\tRel\tPB\tuuid-b\n"
    )
    df = read_samplesheet(path)
    assert len(df) == 2 and "avg_spot_len" not in df.columns


# --- categorical checks ----------------------------------------------------------------


def test_invalid_timepoint_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Rel2", "P_001", "Rel2", srr_run="SRR2"),
    )
    with pytest.raises(SamplesheetError, match="timepoint has invalid value"):
        read_samplesheet(path)


def test_invalid_tissue_rejected(tmp_path: Path) -> None:
    """Free-text body_site must not leak through; the sheet carries codes."""
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", tissue="Bone Marrow", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR2"),
    )
    with pytest.raises(SamplesheetError, match="tissue has invalid value"):
        read_samplesheet(path)


def test_pb_apheresis_is_a_valid_tissue(tmp_path: Path) -> None:
    """Tissue is not a BM/PB binary."""
    path = write_sheet(
        tmp_path,
        row("P_130_Dx", "P_130", "Dx", tissue="PB_apheresis", srr_run="SRR1"),
        row("P_130_Rel", "P_130", "Rel", tissue="PB", srr_run="SRR2"),
    )
    assert len(read_samplesheet(path)) == 2


def test_cohort_is_free_text(tmp_path: Path) -> None:
    """Any label, or none."""
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", cohort="wave1", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", cohort="", srr_run="SRR2"),
    )
    df = read_samplesheet(path)
    assert df["cohort"].iloc[0] == "wave1" and df["cohort"].iloc[1] is pd.NA


def test_blank_tissue_allowed(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("A_Dx", "A", "Dx", tissue="", srr_run="u1"),
        row("A_Rel", "A", "Rel", tissue="", srr_run="u2"),
    )
    assert read_samplesheet(path)["tissue"].isna().all()


# --- pairing ---------------------------------------------------------------------------


def test_missing_relapse_rejected(tmp_path: Path) -> None:
    path = write_sheet(tmp_path, row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"))
    with pytest.raises(SamplesheetError, match="P_001: incomplete pair"):
        read_samplesheet(path)


def test_duplicate_dx_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Dx2", "P_001", "Dx", srr_run="SRR2"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR3"),
    )
    with pytest.raises(SamplesheetError, match="P_001: incomplete pair"):
        read_samplesheet(path)


def test_nbm_control_is_not_an_incomplete_pair(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR2"),
        row("NBM_01", "NBM_01", "NBM", cohort="", blast_depleted="", srr_run="SRR3"),
    )
    df = read_samplesheet(path)
    assert list(dx_rel_pairs(df)) == ["P_001"]  # NBM excluded from the paired design


def test_nbm_mixed_with_tumour_timepoints_rejected(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", srr_run="SRR1"),
        row("P_001_Rel", "P_001", "Rel", srr_run="SRR2"),
        row("P_001_N", "P_001", "NBM", srr_run="SRR3"),
    )
    for design in ("paired", "unpaired", "single"):
        with pytest.raises(SamplesheetError, match=r"control sample \(NBM\) mixed with tumour"):
            read_samplesheet(path, design=design)


def test_normal_is_a_control_under_its_own_patient(tmp_path: Path) -> None:
    """GDC blood-derived normals: aligned, never grouped, never on a tumour patient."""
    path = write_sheet(
        tmp_path,
        row("2044_Dx", "2044", "Dx", srr_run="u1"),
        row("2044_Rel", "2044", "Rel", srr_run="u2"),
        row("2044_N_Normal", "2044_N", "Normal", tissue="PB", srr_run="u3"),
    )
    df = read_samplesheet(path)
    assert dx_rel_pairs(df) == {"2044": {"Dx": "2044_Dx", "Rel": "2044_Rel"}}
    bad = write_sheet(
        tmp_path,
        row("2044_Dx", "2044", "Dx", srr_run="u1"),
        row("2044_Normal", "2044", "Normal", srr_run="u3"),
    )
    with pytest.raises(SamplesheetError, match=r"control sample \(Normal\) mixed"):
        read_samplesheet(bad, design="unpaired")


def test_dx_rel_pairs_maps_timepoints_to_sample_ids(valid_sheet: Path) -> None:
    pairs = dx_rel_pairs(read_samplesheet(valid_sheet))
    assert pairs == {
        "P_001": {"Dx": "P_001_Dx", "Rel": "P_001_Rel"},
        "P_102": {"Dx": "P_102_Dx", "Rel": "P_102_Rel"},
    }


# --- design ----------------------------------------------------------------------------


def test_unpaired_allows_missing_and_repeated_timepoints(tmp_path: Path) -> None:
    """Dx-only, Rel-only and multi-Rel patients are all legal under unpaired."""
    path = write_sheet(
        tmp_path,
        row("2044_Dx", "2044", "Dx", srr_run="u1"),
        row("2044_Rel_1", "2044", "Rel", srr_run="u2"),
        row("2044_Rel_2", "2044", "Rel", srr_run="u3"),
        row("2055_Dx", "2055", "Dx", srr_run="u4"),
        row("2077_Rel", "2077", "Rel", srr_run="u5"),
    )
    with pytest.raises(SamplesheetError, match="incomplete pair"):
        read_samplesheet(path)  # the default design is paired
    assert len(read_samplesheet(path, design="unpaired")) == 5


def test_unpaired_needs_both_timepoints(tmp_path: Path) -> None:
    path = write_sheet(tmp_path, row("2044_Dx", "2044", "Dx", srr_run="u1"))
    with pytest.raises(SamplesheetError, match="no Rel samples"):
        read_samplesheet(path, design="unpaired")


def test_unknown_timepoint_is_aligned_but_never_grouped(tmp_path: Path) -> None:
    """GDC 'Not Applicable'/'Unknown' tumours: in the sheet for QC and STAR, not a pair member."""
    path = write_sheet(
        tmp_path,
        row("A_Dx", "A", "Dx", srr_run="u1"),
        row("A_Rel", "A", "Rel", srr_run="u2"),
        row("A_Unknown", "A", "Unknown", srr_run="u3"),
        row("B_Unknown", "B", "Unknown", srr_run="u4"),
    )
    df = read_samplesheet(path, design="unpaired")
    assert len(df) == 4
    assert dx_rel_pairs(df) == {"A": {"Dx": "A_Dx", "Rel": "A_Rel"}}
    with pytest.raises(SamplesheetError, match="patient B: incomplete pair"):
        read_samplesheet(path)  # paired: B has no Dx/Rel at all


def test_residual_and_remission_are_aligned_but_never_grouped(tmp_path: Path) -> None:
    """Residual-disease and remission specimens are neither Dx nor Rel."""
    path = write_sheet(
        tmp_path,
        row("A_Dx", "A", "Dx", srr_run="u1"),
        row("A_Res", "A", "Residual", srr_run="u2"),
        row("A_Rem", "A", "Remission", srr_run="u3"),
        row("A_Rel", "A", "Rel", srr_run="u4"),
        row("B_Other", "B", "NonDisease", srr_run="u5"),
    )
    df = read_samplesheet(path, design="unpaired")
    assert len(df) == 5
    assert dx_rel_pairs(df) == {"A": {"Dx": "A_Dx", "Rel": "A_Rel"}}


def test_single_accepts_dx_only(tmp_path: Path) -> None:
    """All diagnosis, one group."""
    path = write_sheet(
        tmp_path,
        row("A_Dx", "A", "Dx", srr_run="u1"),
        row("B_Dx", "B", "Dx", srr_run="u2"),
    )
    assert len(read_samplesheet(path, design="single")) == 2


def test_unknown_design_rejected(valid_sheet: Path) -> None:
    with pytest.raises(SamplesheetError, match="design must be one of"):
        read_samplesheet(valid_sheet, design="crossover")


# --- error reporting -------------------------------------------------------------------


def test_all_problems_reported_in_one_raise(tmp_path: Path) -> None:
    """Three distinct faults, one exception listing all of them."""
    path = write_sheet(
        tmp_path,
        row("P_001_Dx", "P_001", "Dx", tissue="Marrow", srr_run="SRR1"),
        row("P_001_Dx", "P_001", "Rel", srr_run="SRR2"),
        row("P_002_Dx", "P_002", "Dx", srr_run="SRR3"),
    )
    with pytest.raises(SamplesheetError) as excinfo:
        read_samplesheet(path)

    message = str(excinfo.value)
    assert "duplicate sample_id" in message
    assert "tissue has invalid value" in message
    assert "P_002: incomplete pair" in message
    assert "3 problem(s)" in message


def test_single_with_named_timepoints_accepts_controls_only(tmp_path: Path) -> None:
    path = write_sheet(
        tmp_path,
        row("NBM_01", "NBM_01", "NBM", srr_run="u1"),
        row("NBM_02", "NBM_02", "NBM", srr_run="u2"),
    )
    with pytest.raises(SamplesheetError, match="no Dx/Rel samples"):
        read_samplesheet(path, design="single")
    assert len(read_samplesheet(path, design="single", timepoints=["NBM"])) == 2


@pytest.mark.parametrize("bad", ["NBM", [], ["Dx", "Relapse"]])
def test_called_timepoints_rejects_bad_values(bad) -> None:
    with pytest.raises(SamplesheetError, match="rmats_timepoints"):
        called_timepoints(bad)


def test_called_timepoints_values() -> None:
    assert called_timepoints(None) == ("Dx", "Rel")
    assert called_timepoints("all") == TIMEPOINTS
    assert called_timepoints(["NBM", "Dx"]) == ("Dx", "NBM")
