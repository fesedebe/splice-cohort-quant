"""rMATS group files and the position-to-sample sidecar.

The load-what-you-wrote test is the point: the sidecar is the only record of which
IncLevel position is which sample, and a layout the reader cannot parse would surface only
after every downstream table had silently shifted by one sample.
"""

from __future__ import annotations

import pandas as pd
import pytest

from splice_cohort_quant.events import load_group_order
from splice_cohort_quant.rmats import (
    RmatsError,
    bam_paths,
    group_order,
    group_report,
    libtype,
    paired_group_order,
    write_bam_list,
    write_group_order,
)

PATIENTS = [f"P_{i:03d}" for i in range(1, 4)]


def sheet(patients=PATIENTS, *, with_nbm=True) -> pd.DataFrame:
    """Minimal samplesheet with only the columns this module reads."""
    rows = []
    for i, patient in enumerate(patients):
        for timepoint in ("Dx", "Rel"):
            rows.append(
                {
                    "sample_id": f"{patient}_{timepoint}",
                    "patient": patient,
                    "timepoint": timepoint,
                    "srr_run": f"SRR{1000 + 2 * i + (timepoint == 'Rel')}",
                }
            )
    if with_nbm:
        rows.append(
            {
                "sample_id": "NBM_01",
                "patient": "NBM_01",
                "timepoint": "NBM",
                "srr_run": "SRR9001",
            }
        )
    return pd.DataFrame(rows)


class TestLibtype:
    def test_unstranded_is_respelled_for_rmats(self):
        assert libtype("unstranded") == "fr-unstranded"

    @pytest.mark.parametrize("value", ["fr-firststrand", "fr-secondstrand"])
    def test_stranded_values_pass_through(self, value):
        assert libtype(value) == value

    def test_unknown_value_raises(self):
        with pytest.raises(RmatsError, match="not one of"):
            libtype("reverse")


class TestPairedGroupOrder:
    def test_groups_are_positionally_paired_by_patient(self):
        order = paired_group_order(sheet())
        assert order["b1"] == ["P_001_Dx", "P_002_Dx", "P_003_Dx"]
        assert order["b2"] == ["P_001_Rel", "P_002_Rel", "P_003_Rel"]

    def test_nbm_is_excluded(self):
        order = paired_group_order(sheet(with_nbm=True))
        assert "NBM_01" not in order["b1"] + order["b2"]

    def test_patient_order_does_not_follow_row_order(self):
        shuffled = sheet().iloc[::-1].reset_index(drop=True)
        assert paired_group_order(shuffled) == paired_group_order(sheet())

    def test_half_a_pair_raises(self):
        df = sheet()
        df = df[df["sample_id"] != "P_002_Rel"]
        with pytest.raises(RmatsError, match="P_002 has no Rel"):
            paired_group_order(df)

    def test_no_tumour_samples_raises(self):
        df = sheet(patients=[], with_nbm=True)
        with pytest.raises(RmatsError, match="no Dx/Rel samples"):
            paired_group_order(df)


def unpaired_sheet() -> pd.DataFrame:
    """A Dx-only patient, a Rel-only one, one with two relapses, a control."""
    rows = [
        ("2044_Dx", "2044", "Dx", "u1"),
        ("2044_Rel_1", "2044", "Rel", "u2"),
        ("2044_Rel_2", "2044", "Rel", "u3"),
        ("2055_Dx", "2055", "Dx", "u4"),
        ("2077_Rel", "2077", "Rel", "u5"),
        ("NBM_01", "NBM_01", "NBM", "u6"),
    ]
    return pd.DataFrame(rows, columns=["sample_id", "patient", "timepoint", "srr_run"])


class TestGroupOrder:
    def test_paired_delegates(self):
        assert group_order(sheet(), "paired") == paired_group_order(sheet())

    def test_unpaired_groups_by_timepoint_with_unequal_sizes(self):
        assert group_order(unpaired_sheet(), "unpaired") == {
            "b1": ["2044_Dx", "2055_Dx"],
            "b2": ["2044_Rel_1", "2044_Rel_2", "2077_Rel"],
        }

    def test_unpaired_order_does_not_follow_row_order(self):
        shuffled = unpaired_sheet().iloc[::-1].reset_index(drop=True)
        assert group_order(shuffled, "unpaired") == group_order(unpaired_sheet(), "unpaired")

    def test_unpaired_needs_both_groups(self):
        df = unpaired_sheet()
        with pytest.raises(RmatsError, match="no Rel samples"):
            group_order(df[df["timepoint"] != "Rel"], "unpaired")

    def test_single_puts_every_tumour_sample_in_b1(self):
        order = group_order(unpaired_sheet(), "single")
        assert order["b2"] == []
        assert order["b1"] == ["2044_Dx", "2044_Rel_1", "2044_Rel_2", "2055_Dx", "2077_Rel"]

    def test_controls_and_unknown_are_excluded_from_every_design(self):
        df = pd.concat([unpaired_sheet(), pd.DataFrame(
            [("2044_N_Normal", "2044_N", "Normal", "u7"), ("2100_Unknown", "2100", "Unknown", "u8")],
            columns=["sample_id", "patient", "timepoint", "srr_run"],
        )], ignore_index=True)
        for design in ("unpaired", "single"):
            order = group_order(df, design)
            grouped = order["b1"] + order["b2"]
            assert not {"NBM_01", "2044_N_Normal", "2100_Unknown"} & set(grouped)

    def test_unknown_design_raises(self):
        with pytest.raises(RmatsError, match="design must be one of"):
            group_order(sheet(), "crossover")

    def test_report_counts_patients_with_several_samples(self):
        df = unpaired_sheet()
        report = group_report(df, group_order(df, "unpaired"))
        assert "b1\t2 samples from 2 patients\n" in report
        assert "b2\t3 samples from 2 patients; 1 patient(s) with >1 sample: 2044 (2)" in report

    def test_report_single_has_an_empty_b2(self):
        df = unpaired_sheet()
        assert "b2\t0 samples" in group_report(df, group_order(df, "single"))


class TestBamPaths:
    def test_paths_are_named_by_srr_not_sample_id(self):
        df = sheet()
        assert bam_paths(df, ["P_002_Dx"], "results/align") == [
            "results/align/SRR1002.bam"
        ]

    def test_order_is_preserved(self):
        df = sheet()
        ids = ["P_003_Rel", "P_001_Dx"]
        assert bam_paths(df, ids, "x") == ["x/SRR1005.bam", "x/SRR1000.bam"]

    def test_unknown_sample_raises(self):
        with pytest.raises(RmatsError, match="not in samplesheet"):
            bam_paths(sheet(), ["P_099_Dx"], "x")

    def test_duplicate_sample_id_raises(self):
        df = pd.concat([sheet(), sheet().head(1)], ignore_index=True)
        with pytest.raises(RmatsError, match="duplicate sample_id"):
            bam_paths(df, ["P_001_Dx"], "x")


class TestWriteBamList:
    def test_rmats_reads_one_comma_separated_line(self, tmp_path):
        path = tmp_path / "b1.txt"
        write_bam_list(["a/1.bam", "a/2.bam"], path)
        assert path.read_text() == "a/1.bam,a/2.bam\n"

    def test_empty_list_raises(self, tmp_path):
        with pytest.raises(RmatsError, match="empty BAM list"):
            write_bam_list([], tmp_path / "b1.txt")


class TestWriteGroupOrder:
    def test_round_trips_through_the_reader(self, tmp_path):
        order = paired_group_order(sheet())
        path = tmp_path / "group_order.tsv"
        write_group_order(order, path)
        assert load_group_order(path) == order

    def test_positions_are_zero_based_and_gapless(self, tmp_path):
        path = tmp_path / "group_order.tsv"
        write_group_order(paired_group_order(sheet()), path)
        rows = [
            line.split("\t")
            for line in path.read_text().splitlines()
            if line and not line.startswith(("#", "group"))
        ]
        assert [r[1] for r in rows if r[0] == "b1"] == ["0", "1", "2"]

    def test_missing_b1_raises(self, tmp_path):
        with pytest.raises(RmatsError, match="no b1 samples"):
            write_group_order({"b2": ["P_001_Rel"]}, tmp_path / "o.tsv")

    def test_b2_may_be_empty(self, tmp_path):
        """design single: one group, and the reader gives b2 back as []."""
        path = tmp_path / "o.tsv"
        write_group_order({"b1": ["A_Dx", "B_Dx"], "b2": []}, path)
        assert load_group_order(path) == {"b1": ["A_Dx", "B_Dx"], "b2": []}


def test_group_files_and_sidecar_describe_the_same_order(tmp_path):
    """The failure this guards against is the BAM lists and the sidecar disagreeing."""
    df = sheet()
    order = paired_group_order(df)
    write_bam_list(bam_paths(df, order["b1"], "results/align"), tmp_path / "b1.txt")
    write_group_order(order, tmp_path / "group_order.tsv")

    bams = (tmp_path / "b1.txt").read_text().strip().split(",")
    sidecar = load_group_order(tmp_path / "group_order.tsv")["b1"]
    srr = df.set_index("sample_id")["srr_run"]
    assert bams == [f"results/align/{srr[s]}.bam" for s in sidecar]


class TestCalledTimepoints:
    def test_single_calls_the_named_timepoints_only(self):
        assert group_order(unpaired_sheet(), "single", ["NBM"]) == {"b1": ["NBM_01"], "b2": []}

    def test_single_all_calls_every_row(self):
        order = group_order(unpaired_sheet(), "single", "all")
        assert sorted(order["b1"]) == sorted(unpaired_sheet()["sample_id"])

    def test_single_default_is_dx_rel(self):
        assert group_order(unpaired_sheet(), "single", None) == group_order(unpaired_sheet(), "single")

    def test_timepoints_refused_outside_single(self):
        for design in ("paired", "unpaired"):
            with pytest.raises(RmatsError, match="design single only"):
                group_order(unpaired_sheet(), design, ["NBM"])

    def test_no_rows_of_the_named_timepoints_raises(self):
        with pytest.raises(RmatsError, match="no Normal samples"):
            group_order(unpaired_sheet(), "single", ["Normal"])
