"""Load and validate the per-sample metadata sheet.

Unknown values are errors, not guesses; an unknown read length stays ``pd.NA``; the rows must
satisfy the run's ``design``. ``srr_run`` is the FASTQ/BAM stem on disk.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

__all__ = [
    "CONTROL_TIMEPOINTS",
    "DESIGNS",
    "OPTIONAL_COLUMNS",
    "REQUIRED_COLUMNS",
    "TIMEPOINTS",
    "TISSUES",
    "called_timepoints",
    "TUMOUR_TIMEPOINTS",
    "SamplesheetError",
    "dx_rel_pairs",
    "load_samplesheet",
    "read_len_per_mate",
    "read_samplesheet",
    "validate_samplesheet",
]

#: paired: one Dx and one Rel per patient, compared within subject. unpaired: all Dx vs all
#: Rel. single: one group, no contrast.
DESIGNS = ("paired", "unpaired", "single")

#: Every row is QC'd and aligned; rMATS groups the Dx/Rel rows unless design single names
#: others. Residual, Remission and Unknown are tumour-patient specimens, neither Dx nor Rel;
#: NonDisease is a specimen whose diagnosis is not the study disease. NBM (normal bone
#: marrow) and Normal are control subjects, kept apart as different material.
TIMEPOINTS = ("Dx", "Rel", "Residual", "Remission", "Unknown", "NonDisease", "NBM", "Normal")
TUMOUR_TIMEPOINTS = ("Dx", "Rel")
CONTROL_TIMEPOINTS = ("NBM", "Normal")



def called_timepoints(value: str | list[str] | tuple[str, ...] | None = None) -> tuple[str, ...]:
    """The timepoints design ``single`` calls: ``None`` is Dx/Rel, ``"all"`` every row."""
    if value is None:
        return TUMOUR_TIMEPOINTS
    if value == "all":
        return TIMEPOINTS
    if isinstance(value, str) or not value:
        raise SamplesheetError(
            f"rmats_timepoints must be null, 'all' or a non-empty list, got {value!r}"
        )
    unknown = sorted(set(value) - set(TIMEPOINTS))
    if unknown:
        raise SamplesheetError(
            f"rmats_timepoints: unknown timepoint(s) {', '.join(unknown)}; "
            f"allowed: {', '.join(TIMEPOINTS)}"
        )
    return tuple(tp for tp in TIMEPOINTS if tp in value)


#: Apheresis product is its own category, not PB.
TISSUES = ("BM", "PB", "PB_apheresis")

REQUIRED_COLUMNS = ("sample_id", "patient", "timepoint", "tissue", "srr_run")

#: Validated when present, never required: SRA run-table fields a GDC listing lacks.
OPTIONAL_COLUMNS = (
    "cohort",
    "blast_depleted",
    "instrument",
    "avg_spot_len",
    "library_selection",
    "sra_sample_name",
)

_BOOL_STRINGS = {"TRUE": True, "FALSE": False, "true": True, "false": False}


class SamplesheetError(ValueError):
    """Raised with every problem found, not just the first."""


def load_samplesheet(path: str | Path) -> pd.DataFrame:
    """Read a samplesheet TSV without validating it: ``#`` lines skipped, empty cells ``pd.NA``,
    ``avg_spot_len`` nullable ``Int64``, ``blast_depleted`` nullable ``boolean``."""
    df = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        dtype="string",
        keep_default_na=False,
        na_values=[""],
    )
    df.columns = [c.strip() for c in df.columns]

    if "avg_spot_len" in df.columns:
        df["avg_spot_len"] = pd.to_numeric(df["avg_spot_len"], errors="coerce").astype(
            "Int64"
        )
    if "blast_depleted" in df.columns:
        df["blast_depleted"] = df["blast_depleted"].map(_BOOL_STRINGS).astype("boolean")
    return df


def validate_samplesheet(
    df: pd.DataFrame, design: str = "paired", timepoints: str | list[str] | None = None
) -> None:
    """Raise :class:`SamplesheetError` with every violation; ``design`` sets the per-patient rule."""
    if design not in DESIGNS:
        raise SamplesheetError(
            f"design must be one of {', '.join(DESIGNS)}, got {design!r}"
        )

    problems: list[str] = []

    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise SamplesheetError(
            f"samplesheet is missing required column(s): {', '.join(missing)}"
        )

    if df.empty:
        raise SamplesheetError("samplesheet has no data rows")

    problems += _check_identifiers(df)
    problems += _check_categoricals(df)
    problems += _check_avg_spot_len(df)
    problems += _check_design(df, design, timepoints)

    if problems:
        raise SamplesheetError(
            f"samplesheet failed validation ({len(problems)} problem(s)):\n  - "
            + "\n  - ".join(problems)
        )


def _check_identifiers(df: pd.DataFrame) -> list[str]:
    problems: list[str] = []

    for col in ("sample_id", "patient", "srr_run"):
        blank = df[col].isna() | (df[col].fillna("").str.strip() == "")
        if blank.any():
            rows = _rownums(blank)
            problems.append(f"{col} is empty on row(s) {rows}")

    for col in ("sample_id", "srr_run"):
        dupes = sorted(df.loc[df[col].duplicated(keep=False) & df[col].notna(), col].unique())
        if dupes:
            problems.append(f"duplicate {col}: {', '.join(map(str, dupes))}")

    return problems


def _check_categoricals(df: pd.DataFrame) -> list[str]:
    problems: list[str] = []

    # cohort is free text and not checked.
    for col, allowed, nullable in (
        ("timepoint", TIMEPOINTS, False),
        ("tissue", TISSUES, True),
    ):
        values = df[col]
        bad_mask = ~values.isin(allowed)
        if nullable:
            bad_mask &= values.notna()
        if bad_mask.any():
            bad = sorted({repr(v) for v in values[bad_mask]})
            problems.append(
                f"{col} has invalid value(s) {', '.join(bad)}; "
                f"allowed: {', '.join(allowed)}"
                + (" or empty" if nullable else "")
            )

    # Unparseable and blank are indistinguishable at this point; report as such.
    if "blast_depleted" in df.columns and df["blast_depleted"].dtype != "boolean":
        problems.append(
            "blast_depleted must be TRUE, FALSE or empty; "
            f"got unparseable values in {df['blast_depleted'].dtype} column"
        )

    return problems


def _check_avg_spot_len(df: pd.DataFrame) -> list[str]:
    """NA is legal and never imputed; a present value must be a positive integer."""
    if "avg_spot_len" not in df.columns:
        return []
    values = df["avg_spot_len"]
    if values.dtype != "Int64":
        return ["avg_spot_len must be an integer or empty"]
    bad = values.notna() & (values <= 0)
    if bad.any():
        return [f"avg_spot_len must be positive where present; bad row(s) {_rownums(bad)}"]
    return []


def _check_design(
    df: pd.DataFrame, design: str, timepoints: str | list[str] | None = None
) -> list[str]:
    """Control patients carry only control rows; tumour patients satisfy ``design``."""
    problems: list[str] = []
    called = called_timepoints(timepoints) if design == "single" else TUMOUR_TIMEPOINTS

    for patient, group in df.groupby("patient", sort=True):
        timepoints = sorted(group["timepoint"].dropna())
        controls = [tp for tp in timepoints if tp in CONTROL_TIMEPOINTS]
        if controls:
            if len(controls) != len(timepoints):
                problems.append(
                    f"patient {patient}: control sample ({', '.join(sorted(set(controls)))}) "
                    f"mixed with tumour timepoints ({', '.join(timepoints)})"
                )
            continue
        if design == "paired":
            counts = {tp: timepoints.count(tp) for tp in TUMOUR_TIMEPOINTS}
            if counts != {"Dx": 1, "Rel": 1}:
                got = ", ".join(timepoints) if timepoints else "nothing"
                problems.append(
                    f"patient {patient}: incomplete pair --- expected one Dx and one Rel, "
                    f"got {got}"
                )

    if design == "unpaired":
        for tp in TUMOUR_TIMEPOINTS:
            if not (df["timepoint"] == tp).any():
                problems.append(f"design unpaired: no {tp} samples --- nothing to contrast")
    elif design == "single":
        if not df["timepoint"].isin(called).any():
            problems.append(f"design single: no {'/'.join(called)} samples")

    return problems


def read_samplesheet(
    path: str | Path, design: str = "paired", timepoints: str | list[str] | None = None
) -> pd.DataFrame:
    """Load a samplesheet and validate it against ``design``.  The normal entry point."""
    df = load_samplesheet(path)
    validate_samplesheet(df, design, timepoints)
    return df


def dx_rel_pairs(df: pd.DataFrame) -> dict[str, dict[str, str]]:
    """Map each tumour patient to ``{"Dx": sample_id, "Rel": sample_id}``; control rows excluded."""
    tumour = df[df["timepoint"].isin(TUMOUR_TIMEPOINTS)]
    pairs: dict[str, dict[str, str]] = {}
    for patient, group in tumour.groupby("patient", sort=True):
        pairs[str(patient)] = {
            str(row["timepoint"]): str(row["sample_id"]) for _, row in group.iterrows()
        }
    return pairs


def read_len_per_mate(df: pd.DataFrame) -> pd.Series:
    """Per-mate read length from SRA ``avg_spot_len`` (the total over both mates); unknown stays
    ``pd.NA``. Metadata only: the pipeline measures read length from the FASTQs."""
    if "avg_spot_len" not in df.columns:
        raise SamplesheetError("samplesheet has no avg_spot_len column")
    return (df["avg_spot_len"] // 2).astype("Int64")


def _rownums(mask: pd.Series) -> str:
    """1-based data-row numbers for a boolean mask, for human-readable error messages."""
    return ", ".join(str(i + 1) for i in mask.reset_index(drop=True)[lambda s: s].index)
