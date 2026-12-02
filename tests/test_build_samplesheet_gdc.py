"""tools/build_samplesheet_gdc.py: a GDC listing (+ the lab's files) -> a sheet the
validator and rMATS accept."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import openpyxl
import pytest

from splice_cohort_quant.rmats import group_order
from splice_cohort_quant.samplesheet import SamplesheetError, read_samplesheet

_spec = importlib.util.spec_from_file_location(
    "gdc", Path(__file__).parents[1] / "tools" / "build_samplesheet_gdc.py"
)
gdc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gdc)

SUFFIX = ".rna_seq.genomic.gdc_realn.bam"
HEADER = "file_id\tfile_name\tcase_submitter_id\tsample_submitter_id\tsample_type\tspecimen_type\ttumor_descriptor"

#: (stem, case, sample id, GDC sample type, GDC specimen type, GDC descriptor), as the GDC
#: API reports them. GDC's "Recurrence" is deliberately a mix.
ROWS = (
    ("u-2044-a", "2044", "S1A", "Primary Blood Derived Cancer - Bone Marrow", "Bone Marrow NOS", "Primary"),
    ("u-2044-b", "2044", "S1B", "Recurrent Blood Derived Cancer - Peripheral Blood", "Peripheral Blood NOS", "Recurrence"),
    ("u-2044-c", "2044", "S1C", "Recurrent Blood Derived Cancer - Bone Marrow", "Bone Marrow NOS", "Recurrence"),
    ("u-2055-a", "2055", "S2A", "Primary Blood Derived Cancer - Peripheral Blood", "Peripheral Blood NOS", "Primary"),
    ("u-2055-b", "2055", "S2B", "Recurrent Blood Derived Cancer - Bone Marrow", "Bone Marrow NOS", "Recurrence"),
    ("u-2100-a", "2100", "S3A", "Blood Derived Cancer - Peripheral Blood", "Peripheral Blood NOS", "Unknown"),
    ("u-2110-a", "2110", "S4A", "Recurrent Blood Derived Cancer - Peripheral Blood", "Peripheral Blood NOS", "Recurrence"),
    ("u-2353-n", "2353", "S9N", "Blood Derived Normal", "Peripheral Blood NOS", "Not Applicable"),
    ("u-2096-1", "2096", "S9P1", "Control Analyte", "Unknown", "Not Applicable"),
    ("u-2096-2", "2096", "S9P2", "Control Analyte", "Unknown", "Not Applicable"),
)

#: the lab's clinical rows: sample id -> (subject, stage, specimen, days, denovo, transformed, specific dx)
CLINICAL = {
    "S1A": ("2044", "Initial Diagnosis", "Bone Marrow Aspirate", "0", "TRUE", "FALSE", "subtype A"),
    "S1B": ("2044", "Residual", "Peripheral Blood", "120", "TRUE", "FALSE", "subtype A"),
    "S1C": ("2044", "Relapse", "Bone Marrow Aspirate", "400", "TRUE", "FALSE", "subtype A"),
    "S2A": ("2055", "Initial Diagnosis", "Leukapheresis", "3", "FALSE", "TRUE", "subtype B"),
    "S2B": ("2055", "Initial Diagnosis", "Bone Marrow Aspirate", "3", "FALSE", "TRUE", "subtype B"),  # GDC: Recurrence
    "S3A": ("2100", "Unknown", "Peripheral Blood", "9", "unknown", "unknown", "subtype C"),
    "S4A": ("2110", "", "Peripheral Blood", "12", "FALSE", "FALSE", "other disease"),  # blank stage: not the study disease
}
#: the lab's sample map: sample id -> (rna_control, patientId, included)
SAMPLE_MAP = {
    **{s: ("No", c, "yes") for s, (c, *_) in CLINICAL.items()},
    "S9N": ("Healthy Individual BM MNC", "4354", "yes"),
    "S9P1": ("Healthy pooled CD34+", "0", "yes"),
    "S9P2": ("Healthy pooled CD34+", "0", "yes"),
}


def listing(tmp_path: Path, *rows) -> Path:
    lines = [HEADER] + [
        f"id{i}\t{stem}{SUFFIX}\t{case}\t{sid}\t{stype}\t{spec}\t{desc}"
        for i, (stem, case, sid, stype, spec, desc) in enumerate(rows)
    ]
    path = tmp_path / "gdc.tsv"
    path.write_text("\n".join(lines) + "\n")
    return path


def workbook(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(header)
    for r in rows:
        ws.append(r)
    wb.save(path)
    return path


def lab_files(tmp_path: Path) -> tuple[Path, Path]:
    clin = workbook(
        tmp_path / "clinical.xlsx",
        ["dbgap_subject_id", "dbgap_rnaseq_sample", "diseaseStageAtSpecimenCollection",
         "specimenType", "timeOfSampleCollectionRelativeToInclusion", "isDenovo", "isTransformed",
         "specificDxAtAcquisition"],
        [[subj, sid, *rest] for sid, (subj, *rest) in CLINICAL.items()]
        + [["2999", "", "Initial Diagnosis", "Peripheral Blood", "1", "TRUE", "FALSE", "subtype C"]],  # DNA-only row
    )
    smap = workbook(
        tmp_path / "sample_map.xlsx",
        ["patientId", "dbgap_rnaseq_sample", "rna_control", "rna_include_in_analysis"],
        [[pid, sid, ctrl, inc] for sid, (ctrl, pid, inc) in SAMPLE_MAP.items()],
    )
    return clin, smap


def build(tmp_path: Path, rows=ROWS, lab=True, **kw):
    kw.setdefault("tissue_col", "sample_type")
    kw.setdefault("specimen_col", "specimen_type")
    if lab:
        kw["clinical"], kw["sample_map"] = lab_files(tmp_path)
    return gdc.build(
        listing(tmp_path, *rows),
        file_col="file_name", patient_col="case_submitter_id", sample_col="sample_submitter_id", **kw,
    )


# --- every file is a row; the lab's files win ---------------------------------------------


def test_every_file_is_a_row(tmp_path: Path) -> None:
    """QC and alignment cover the whole study; the timepoint says what each row is."""
    assert len(build(tmp_path)) == len(ROWS)


def test_timepoint_comes_from_the_lab_stage_not_gdc(tmp_path: Path) -> None:
    by = {m["sample_id"]: m["timepoint"] for m in build(tmp_path)}
    assert by == {
        "S1A": "Dx", "S1B": "Residual", "S1C": "Rel",
        "S2A": "Dx", "S2B": "Dx",          # GDC called S2B "Recurrence"
        "S3A": "Unknown",
        "S4A": "NonDisease",                # blank lab stage = not the study disease
        "S9N": "Normal", "S9P1": "Normal", "S9P2": "Normal",
    }


def test_tissue_comes_from_the_lab_specimen_type(tmp_path: Path) -> None:
    by = {m["sample_id"]: m["tissue"] for m in build(tmp_path)}
    assert (by["S1A"], by["S1B"], by["S2A"]) == ("BM", "PB", "PB_apheresis")
    assert by["S9N"] == "BM"      # "Healthy Individual BM MNC", not GDC's "Peripheral Blood NOS"
    assert by["S9P1"] == ""       # pooled CD34+: source unstated


def test_normals_take_their_patient_from_the_lab_not_the_gdc_case(tmp_path: Path) -> None:
    """GDC filed donor S9N under case 2353, a patient-looking id; the lab says donor 4354."""
    by = {m["sample_id"]: m["patient"] for m in build(tmp_path)}
    assert by["S9N"] == "4354_N"
    assert by["S9P1"] == by["S9P2"] == "pool_N"


def test_lab_columns_are_carried_and_gdc_columns_kept_for_audit(tmp_path: Path) -> None:
    by = {m["sample_id"]: m for m in build(tmp_path)}
    row = by["S2B"]
    assert (row["disease_stage"], row["gdc_tumor_descriptor"]) == ("Initial Diagnosis", "Recurrence")
    assert (row["days_from_inclusion"], row["in_lab_analysis"]) == ("3", "yes")
    assert (row["is_denovo"], row["is_transformed"]) == ("FALSE", "TRUE")
    assert row["specific_dx"] == "subtype B"
    assert by["S4A"]["specific_dx"] == "other disease"


def test_join_failures_are_errors(tmp_path: Path) -> None:
    extra = ROWS + (("u-x", "2777", "S7A", "Primary Blood Derived Cancer - Bone Marrow", "Bone Marrow NOS", "Primary"),)
    with pytest.raises(ValueError, match="S7A: not in the sample map"):
        build(tmp_path, rows=extra)
    wrong_case = tuple(r if r[2] != "S1A" else (r[0], "2045", *r[2:]) for r in ROWS)
    with pytest.raises(ValueError, match="GDC case '2045' != clinical dbgap_subject_id '2044'"):
        build(tmp_path, rows=wrong_case)


def test_lab_files_need_the_sample_column_and_each_other(tmp_path: Path) -> None:
    clin, smap = lab_files(tmp_path)
    with pytest.raises(ValueError, match="go together"):
        gdc.build(listing(tmp_path, *ROWS), file_col="file_name", patient_col="case_submitter_id",
                  sample_col="sample_submitter_id", clinical=clin)
    with pytest.raises(ValueError, match="--sample-col is the join key"):
        gdc.build(listing(tmp_path, *ROWS), file_col="file_name", patient_col="case_submitter_id",
                  clinical=clin, sample_map=smap)


def test_unrecognised_stage_is_an_error_not_a_guess(tmp_path: Path) -> None:
    clin, smap = lab_files(tmp_path)
    wb = openpyxl.load_workbook(clin)
    ws = wb.active
    ws["C2"] = "Metastatic"
    wb.save(clin)
    with pytest.raises(ValueError, match="unrecognised diseaseStageAtSpecimenCollection 'Metastatic'"):
        gdc.build(listing(tmp_path, *ROWS), file_col="file_name", patient_col="case_submitter_id",
                  sample_col="sample_submitter_id", clinical=clin, sample_map=smap)


# --- the GDC-only fallback (no lab file) -----------------------------------------------


def test_gdc_fallback_uses_descriptor_and_sample_type(tmp_path: Path) -> None:
    rows = tuple(r for r in ROWS if r[3] != "Control Analyte")
    by = {m["sample_id"]: (m["timepoint"], m["patient"]) for m in build(tmp_path, rows=rows, lab=False)}
    assert by["S1A"] == ("Dx", "2044") and by["S1B"] == ("Rel", "2044")
    assert by["S3A"] == ("Unknown", "2100")
    assert by["S9N"] == ("Normal", "2353_N")


def test_gdc_fallback_refuses_a_control_analyte_it_cannot_place(tmp_path: Path) -> None:
    """Nothing is dropped silently: without the lab's file a control analyte is an error."""
    with pytest.raises(ValueError, match="control analyte cannot be placed without the lab's annotation"):
        build(tmp_path, lab=False)


def test_gdc_fallback_derives_sample_ids_without_a_sample_column(tmp_path: Path) -> None:
    main = gdc.build(listing(tmp_path, *ROWS[:3]), file_col="file_name", patient_col="case_submitter_id")
    assert [m["sample_id"] for m in main] == ["2044_Dx", "2044_Rel_1", "2044_Rel_2"]


def test_stem_is_the_file_name_minus_the_bam_suffix(tmp_path: Path) -> None:
    assert all(not m["srr_run"].endswith(".bam") for m in build(tmp_path))
    with pytest.raises(ValueError, match="does not end with"):
        build(tmp_path, bam_suffix=".other.bam")


def test_missing_column_names_the_header(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not in the GDC listing: submitter_id") as excinfo:
        gdc.build(listing(tmp_path, *ROWS), file_col="file_name", patient_col="submitter_id")
    assert "header: file_id, file_name" in str(excinfo.value)


# --- end to end ---------------------------------------------------------------------------


def test_output_validates_under_unpaired_and_groups_only_dx_rel(tmp_path: Path) -> None:
    out = tmp_path / "samples.test.tsv"
    gdc.write_tsv(out, gdc.MAIN_HEADER.format(dataset="test", lab=""), gdc.MAIN_COLUMNS, build(tmp_path))
    with pytest.raises(SamplesheetError, match="2055: incomplete pair"):
        read_samplesheet(out)  # 2055 has two Dx, 2100 and 2110 no Dx/Rel: not a paired sheet
    df = read_samplesheet(out, design="unpaired")
    assert len(df) == len(ROWS)  # Residual, Unknown, NonDisease and Normal rows are all aligned
    assert group_order(df, "unpaired") == {"b1": ["S1A", "S2A", "S2B"], "b2": ["S1C"]}
    single = group_order(df, "single")
    assert single["b1"] == ["S1A", "S1C", "S2A", "S2B"] and single["b2"] == []


def test_cli_writes_the_sheet(tmp_path: Path, capsys) -> None:
    clin, smap = lab_files(tmp_path)
    gdc.main([
        "--sheet", str(listing(tmp_path, *ROWS)), "--dataset", "t",
        "--patient-col", "case_submitter_id", "--sample-col", "sample_submitter_id",
        "--clinical", str(clin), "--sample-map", str(smap), "--out-dir", str(tmp_path),
    ])
    assert (tmp_path / "samples.t.tsv").is_file()
    assert not (tmp_path / "samples.t.excluded.tsv").exists()
    err = capsys.readouterr().err
    assert "10 rows, 6 patients: Dx 3, Rel 1, Residual 1, Remission 0, Unknown 1, NonDisease 1, Normal 3; 1 patients with both Dx and Rel" in err
    assert "joined to clinical.xlsx and sample_map.xlsx" in (tmp_path / "samples.t.tsv").read_text()
