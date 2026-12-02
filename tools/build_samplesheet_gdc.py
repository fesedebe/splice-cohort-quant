#!/usr/bin/env python3
"""Build a samplesheet from a GDC file listing, optionally joined to a lab's own annotation.

    uv run python tools/build_samplesheet_gdc.py --sheet <gdc.tsv> --dataset <name> \\
        --patient-col case_submitter_id --sample-col sample_submitter_id \\
        [--clinical <clinical.xlsx> --sample-map <sample_map.xlsx>]

Writes samples.<dataset>.tsv. Every file in the listing becomes a row; the timepoint says
what each row is and nothing is excluded. GDC column names are flags because exports differ;
a missing column fails with the header it saw.

GDC re-codes a submitter's annotation into its own vocabulary, which has no residual-disease
or remission category, so when the lab's clinical and sample-map workbooks are given they
win: timepoint from the disease stage at collection, tissue from the specimen type, controls
from the control column, joined on the RNA-seq sample ID; a blank stage means the diagnosis
is not the study disease and becomes ``NonDisease``. GDC's descriptor and specimen type are
carried for audit. Without the workbooks GDC's columns are the only source: Primary -> Dx,
Recurrence -> Rel, Not Applicable/Unknown -> Unknown, a normal sample type -> Normal.
Anything unrecognised, including a control analyte with no workbook to place it, is an error.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

#: GDC tumour descriptor (lower-cased) -> timepoint; the fallback when no lab file is given
TIMEPOINT_CODES = {
    "primary": "Dx",
    "recurrence": "Rel",
    "recurrent": "Rel",
    "not applicable": "Unknown",
    "unknown": "Unknown",
}
#: lab disease stage at collection (lower-cased) -> timepoint; blank = not the study disease
STAGE_CODES = {
    "initial diagnosis": "Dx",
    "relapse": "Rel",
    "residual": "Residual",
    "remission": "Remission",
    "unknown": "Unknown",
    "": "NonDisease",
}
#: GDC sample-type substrings (lower-cased)
NORMAL_SAMPLE_TYPES = ("normal",)
CONTROL_ANALYTE_SAMPLE_TYPES = ("control analyte",)
#: substrings (lower-cased) -> tissue code, over whatever descriptions are available
TISSUE_CODES = (
    ("leukapheresis", "PB_apheresis"),
    ("bone marrow", "BM"),
    ("bm mnc", "BM"),
    ("peripheral blood", "PB"),
)

BAM_SUFFIX = ".rna_seq.genomic.gdc_realn.bam"
NORMAL_PATIENT_SUFFIX = "_N"
#: A pooled control has patientId 0 in the sample map: one pool, many runs, one patient here.
POOL_PATIENT = "pool" + NORMAL_PATIENT_SUFFIX

#: Column names inside the lab's workbooks.
CLINICAL_KEY = "dbgap_rnaseq_sample"
CLINICAL_SUBJECT = "dbgap_subject_id"
CLINICAL_STAGE = "diseaseStageAtSpecimenCollection"
CLINICAL_SPECIMEN = "specimenType"
CLINICAL_DAYS = "timeOfSampleCollectionRelativeToInclusion"
CLINICAL_DENOVO = "isDenovo"
CLINICAL_TRANSFORMED = "isTransformed"
CLINICAL_SPECIFIC_DX = "specificDxAtAcquisition"
MAP_KEY = "dbgap_rnaseq_sample"
MAP_CONTROL = "rna_control"
MAP_PATIENT = "patientId"
MAP_INCLUDED = "rna_include_in_analysis"
#: rna_control values meaning "not a control"
MAP_NOT_CONTROL = ("", "no")

MAIN_COLUMNS = [
    "sample_id",
    "patient",
    "timepoint",
    "tissue",
    "srr_run",
    "gdc_file_name",
    "gdc_case",
    "disease_stage",
    "specimen_type",
    "rna_control",
    "days_from_inclusion",
    "is_denovo",
    "is_transformed",
    "specific_dx",
    "in_lab_analysis",
    "gdc_sample_type",
    "gdc_tumor_descriptor",
]

MAIN_HEADER = """\
# samples.{dataset}.tsv --- built from a GDC file listing{lab} by tools/build_samplesheet_gdc.py.
#
# Every file in the listing is a row. QC and alignment run on all of them; rMATS groups only
# the Dx/Rel rows, so Residual, Remission, Unknown, NonDisease and Normal rows are aligned
# and never called.
#
#   sample_id      the GDC sample ID (the lab's RNA-seq sample ID when joined)
#   patient        tumour: the GDC case (= the lab's subject ID, checked); normal: the lab's
#                  donor ID + _N, or pool_N for a pooled control
#   timepoint      Dx | Rel | Residual | Remission | Unknown | NonDisease | Normal, from the
#                  lab's disease stage when given (blank = not the study disease), else from
#                  GDC's descriptor
#   tissue         BM | PB | PB_apheresis | empty, from the lab's specimen type (or control
#                  description) when given, else from GDC's
#   srr_run        the FASTQ stem on disk: GDC file name minus the BAM suffix
#   gdc_file_name, gdc_case                                   verbatim
#   disease_stage, specimen_type, rna_control, days_from_inclusion,
#   is_denovo, is_transformed, specific_dx, in_lab_analysis   verbatim from the lab's workbooks
#   gdc_sample_type, gdc_tumor_descriptor                     verbatim, for audit
#
# Read length and strandedness are measured by the pipeline, not taken from metadata.
"""


def _need(row_keys: list[str], *cols: str) -> None:
    missing = [c for c in cols if c and c not in row_keys]
    if missing:
        raise ValueError(
            f"column(s) not in the GDC listing: {', '.join(missing)}\n"
            f"  header: {', '.join(row_keys)}"
        )


def read_xlsx(path: Path, key: str) -> dict[str, dict[str, str]]:
    """First sheet of a workbook as ``{key value: row}``; rows with a blank key dropped."""
    import openpyxl  # only the lab's workbooks need it

    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb[wb.sheetnames[0]]
    rows = ws.iter_rows(values_only=True)
    header = [str(h).strip() for h in next(rows)]
    if key not in header:
        raise ValueError(f"{path}: no {key!r} column; header: {', '.join(header)}")
    out: dict[str, dict[str, str]] = {}
    for values in rows:
        row = {h: ("" if v is None else str(v).strip()) for h, v in zip(header, values)}
        k = row[key]
        if not k:
            continue
        if k in out:
            raise ValueError(f"{path}: duplicate {key} {k!r}")
        out[k] = row
    return out


def classify_gdc(tumor_descriptor: str, sample_type: str) -> str:
    """GDC-only path: timepoint from the descriptor, or Normal from the sample type."""
    low = sample_type.lower()
    if sample_type and any(k in low for k in CONTROL_ANALYTE_SAMPLE_TYPES):
        raise ValueError(
            f"sample type {sample_type!r}: a control analyte cannot be placed without the "
            f"lab's annotation (--clinical/--sample-map)"
        )
    if sample_type and any(k in low for k in NORMAL_SAMPLE_TYPES):
        return "Normal"
    key = tumor_descriptor.strip().lower()
    if key in TIMEPOINT_CODES:
        return TIMEPOINT_CODES[key]
    raise ValueError(f"unrecognised tumour descriptor {tumor_descriptor!r}")


def classify_stage(stage: str) -> str:
    key = stage.strip().lower()
    if key in STAGE_CODES:
        return STAGE_CODES[key]
    raise ValueError(f"unrecognised {CLINICAL_STAGE} {stage!r}")


def tissue_code(*descriptions: str) -> str:
    """First tissue match over the descriptions given, in order; empty if none."""
    for text in descriptions:
        low = text.lower()
        for needle, code in TISSUE_CODES:
            if needle in low:
                return code
    return ""


def _patient_key(patient: str) -> tuple:
    case = patient.removesuffix(NORMAL_PATIENT_SUFFIX)
    return ((0, int(case)) if case.isdigit() else (1, case), patient.endswith(NORMAL_PATIENT_SUFFIX))


def build(
    listing: Path,
    *,
    file_col: str,
    patient_col: str,
    timepoint_col: str = "tumor_descriptor",
    tissue_col: str | None = None,
    specimen_col: str | None = None,
    sample_col: str | None = None,
    clinical: Path | None = None,
    sample_map: Path | None = None,
    bam_suffix: str = BAM_SUFFIX,
) -> list[dict]:
    if (clinical is None) != (sample_map is None):
        raise ValueError("--clinical and --sample-map go together")
    if clinical is not None and not sample_col:
        raise ValueError("--sample-col is the join key to the lab's files and is required with them")

    with listing.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        keys = [k.strip() for k in (reader.fieldnames or [])]
        _need(keys, file_col, patient_col, timepoint_col, tissue_col or "", specimen_col or "", sample_col or "")
        rows = [{k.strip(): (v or "").strip() for k, v in r.items()} for r in reader]
    if not rows:
        raise ValueError(f"{listing}: no data rows")

    clin = read_xlsx(clinical, CLINICAL_KEY) if clinical else None
    smap = read_xlsx(sample_map, MAP_KEY) if sample_map else None

    main: list[dict] = []
    for r in rows:
        fname = r[file_col]
        if not fname.endswith(bam_suffix):
            raise ValueError(f"{fname!r} does not end with {bam_suffix!r}")
        case = r[patient_col]
        if not case:
            raise ValueError(f"{fname}: empty {patient_col}")
        sample = r[sample_col] if sample_col else ""
        gdc_sample_type = r[tissue_col] if tissue_col else ""
        gdc_specimen = r[specimen_col] if specimen_col else ""
        descriptor = r[timepoint_col]
        lab = {"disease_stage": "", "specimen_type": "", "rna_control": "",
               "days_from_inclusion": "", "is_denovo": "", "is_transformed": "",
               "specific_dx": "", "in_lab_analysis": ""}

        if smap is not None:
            m = smap.get(sample)
            if m is None:
                raise ValueError(f"{sample}: not in the sample map ({sample_map})")
            control = m[MAP_CONTROL]
            lab["rna_control"] = control
            lab["in_lab_analysis"] = m[MAP_INCLUDED]
            if control.lower() not in MAP_NOT_CONTROL:
                timepoint = "Normal"
                donor = m[MAP_PATIENT]
                patient = POOL_PATIENT if donor in ("", "0") else donor + NORMAL_PATIENT_SUFFIX
                tissue = tissue_code(control)
            else:
                c = clin.get(sample)
                if c is None:
                    raise ValueError(f"{sample}: not a control and not in the clinical file ({clinical})")
                if c[CLINICAL_SUBJECT] != case:
                    raise ValueError(
                        f"{sample}: GDC case {case!r} != clinical {CLINICAL_SUBJECT} "
                        f"{c[CLINICAL_SUBJECT]!r} --- wrong join"
                    )
                timepoint = classify_stage(c[CLINICAL_STAGE])
                patient = case
                tissue = tissue_code(c[CLINICAL_SPECIMEN])
                lab["disease_stage"] = c[CLINICAL_STAGE]
                lab["specimen_type"] = c[CLINICAL_SPECIMEN]
                lab["days_from_inclusion"] = c[CLINICAL_DAYS]
                lab["is_denovo"] = c.get(CLINICAL_DENOVO, "")
                lab["is_transformed"] = c.get(CLINICAL_TRANSFORMED, "")
                lab["specific_dx"] = c.get(CLINICAL_SPECIFIC_DX, "")
        else:
            timepoint = classify_gdc(descriptor, gdc_sample_type)
            patient = case + NORMAL_PATIENT_SUFFIX if timepoint == "Normal" else case
            tissue = tissue_code(gdc_sample_type, gdc_specimen)

        main.append({
            "sample_id": sample,
            "patient": patient,
            "timepoint": timepoint,
            "tissue": tissue,
            "srr_run": fname.removesuffix(bam_suffix),
            "gdc_file_name": fname,
            "gdc_case": case,
            **lab,
            "gdc_sample_type": gdc_sample_type,
            "gdc_tumor_descriptor": descriptor,
        })

    if not sample_col:
        _derive_sample_ids(main)

    for col in ("srr_run", "sample_id"):
        dupes = sorted(v for v, n in Counter(m[col] for m in main).items() if n > 1)
        if dupes:
            raise ValueError(f"duplicate {col}: {', '.join(dupes[:5])}")

    tp_rank = {"Dx": 0, "Rel": 1, "Residual": 2, "Remission": 3, "Unknown": 4, "NonDisease": 5, "Normal": 6}
    main.sort(key=lambda m: (_patient_key(m["patient"]), tp_rank[m["timepoint"]], m["sample_id"]))
    return main


def _derive_sample_ids(main: list[dict]) -> None:
    """``<patient>_<timepoint>``, suffixed ``_k`` only where a patient has several files
    at one timepoint, in file-stem order, so the ids are stable across regenerations."""
    groups: dict[tuple[str, str], list[dict]] = {}
    for m in main:
        groups.setdefault((m["patient"], m["timepoint"]), []).append(m)
    for (patient, timepoint), members in groups.items():
        members.sort(key=lambda m: m["srr_run"])
        if len(members) == 1:
            members[0]["sample_id"] = f"{patient}_{timepoint}"
            continue
        for k, m in enumerate(members, start=1):
            m["sample_id"] = f"{patient}_{timepoint}_{k}"


def write_tsv(path: Path, header: str, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        fh.write(header)
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sheet", type=Path, required=True, help="GDC file listing (TSV)")
    p.add_argument("--dataset", required=True, help="name: writes samples.<dataset>.tsv")
    p.add_argument("--patient-col", required=True, help="GDC case column")
    p.add_argument("--sample-col", help="GDC sample-ID column; the join key to the lab's files")
    p.add_argument("--timepoint-col", default="tumor_descriptor", help="GDC descriptor column")
    p.add_argument("--file-col", default="file_name")
    p.add_argument("--tissue-col", help="GDC sample-type column (optional)")
    p.add_argument("--specimen-col", help="GDC specimen-type column, tissue fallback (optional)")
    p.add_argument("--clinical", type=Path, help="the lab's clinical workbook")
    p.add_argument("--sample-map", type=Path, help="the lab's sample-map workbook")
    p.add_argument("--bam-suffix", default=BAM_SUFFIX)
    p.add_argument("--out-dir", type=Path, default=Path("config"))
    args = p.parse_args(argv)

    rows = build(
        args.sheet,
        file_col=args.file_col,
        patient_col=args.patient_col,
        timepoint_col=args.timepoint_col,
        tissue_col=args.tissue_col,
        specimen_col=args.specimen_col,
        sample_col=args.sample_col,
        clinical=args.clinical,
        sample_map=args.sample_map,
        bam_suffix=args.bam_suffix,
    )

    lab = f", joined to {args.clinical.name} and {args.sample_map.name}" if args.clinical else ""
    out = args.out_dir / f"samples.{args.dataset}.tsv"
    write_tsv(out, MAIN_HEADER.format(dataset=args.dataset, lab=lab), MAIN_COLUMNS, rows)

    by_patient: dict[str, set[str]] = {}
    for m in rows:
        by_patient.setdefault(m["patient"], set()).add(m["timepoint"])
    n_both = sum(1 for tps in by_patient.values() if {"Dx", "Rel"} <= tps)
    tp = Counter(m["timepoint"] for m in rows)
    print(
        f"{out}  {len(rows)} rows, {len(by_patient)} patients: "
        + ", ".join(f"{k} {tp[k]}" for k in ("Dx", "Rel", "Residual", "Remission", "Unknown", "NonDisease", "Normal"))
        + f"; {n_both} patients with both Dx and Rel",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
