"""``--b1``/``--b2`` group files and the position-to-sample sidecar for rMATS.

The sidecar is the only record of which ``IncLevel`` position is which sample; rMATS does
not emit it. BAM lists and sidecar come from one :func:`group_order` call so they cannot drift.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .samplesheet import DESIGNS, TUMOUR_TIMEPOINTS, called_timepoints, dx_rel_pairs
from .strandedness import LIBTYPES

__all__ = [
    "GROUPS",
    "RmatsError",
    "bam_paths",
    "group_order",
    "group_report",
    "libtype",
    "paired_group_order",
    "write_bam_list",
    "write_group_order",
]

GROUPS = ("b1", "b2")

_ORDER_HEADER = """\
# Written from the samplesheet alongside rMATS --task post. IncLevel and IJC/SJC columns are
# comma-separated per-sample values in --b1 / --b2 order; this position -> sample_id mapping
# exists nowhere in the rMATS output. b2 has no rows under design single.
"""


class RmatsError(ValueError):
    """Raised when the samplesheet cannot produce a usable rMATS group layout."""


def libtype(strandedness: str) -> str:
    """Config ``strandedness`` -> rMATS ``--libType``; rMATS spells ``unstranded`` ``fr-unstranded``."""
    if strandedness == "unstranded":
        return "fr-unstranded"
    if strandedness in LIBTYPES:
        return strandedness
    raise RmatsError(
        f"strandedness {strandedness!r} is not one of {', '.join(LIBTYPES)}"
    )


def paired_group_order(df: pd.DataFrame) -> dict[str, list[str]]:
    """Dx ids in b1 and Rel ids in b2, one entry per patient, ``b1[i]`` and ``b2[i]`` the same patient."""
    pairs = dx_rel_pairs(df)
    if not pairs:
        raise RmatsError("samplesheet has no Dx/Rel samples")

    order: dict[str, list[str]] = {"b1": [], "b2": []}
    for patient in sorted(pairs):
        timepoints = pairs[patient]
        missing = [t for t in ("Dx", "Rel") if t not in timepoints]
        if missing:
            raise RmatsError(f"patient {patient} has no {' and no '.join(missing)} sample")
        order["b1"].append(timepoints["Dx"])
        order["b2"].append(timepoints["Rel"])
    return order


def group_order(
    df: pd.DataFrame, design: str, timepoints: str | list[str] | None = None
) -> dict[str, list[str]]:
    """rMATS groups for ``design``: paired pairs by patient; unpaired puts every Dx in b1 and
    every Rel in b2; single puts every sample of ``timepoints`` (default Dx/Rel) in b1, no b2."""
    if design not in DESIGNS:
        raise RmatsError(f"design must be one of {', '.join(DESIGNS)}, got {design!r}")
    if timepoints is not None and design != "single":
        raise RmatsError(f"rmats_timepoints applies to design single only, not {design!r}")
    if design == "paired":
        return paired_group_order(df)

    called = called_timepoints(timepoints) if design == "single" else TUMOUR_TIMEPOINTS
    tumour = df[df["timepoint"].isin(called)]
    if tumour.empty:
        raise RmatsError(f"samplesheet has no {'/'.join(called)} samples")
    tumour = tumour.sort_values(["patient", "sample_id"])

    def ids(timepoint: str) -> list[str]:
        return tumour.loc[tumour["timepoint"] == timepoint, "sample_id"].astype(str).tolist()

    if design == "unpaired":
        order = {"b1": ids("Dx"), "b2": ids("Rel")}
        empty = [tp for g, tp in zip(GROUPS, TUMOUR_TIMEPOINTS) if not order[g]]
        if empty:
            raise RmatsError(
                f"design unpaired: no {' and no '.join(empty)} samples --- nothing to contrast"
            )
        return order
    return {"b1": tumour["sample_id"].astype(str).tolist(), "b2": []}


def group_report(df: pd.DataFrame, order: dict[str, list[str]]) -> str:
    """Per group: sample and patient counts, and patients contributing more than one sample."""
    patient_of = df.set_index("sample_id")["patient"].astype(str)
    lines = []
    for group in GROUPS:
        ids = order.get(group) or []
        if not ids:
            lines.append(f"{group}\t0 samples")
            continue
        counts = patient_of.loc[ids].value_counts()
        multi = counts[counts > 1]
        line = f"{group}\t{len(ids)} samples from {len(counts)} patients"
        if len(multi):
            line += f"; {len(multi)} patient(s) with >1 sample: " + ", ".join(
                f"{p} ({n})" for p, n in multi.items()
            )
        lines.append(line)
    return "\n".join(lines) + "\n"


def bam_paths(df: pd.DataFrame, sample_ids: list[str], align_dir: str | Path) -> list[str]:
    """BAM path per ``sample_id``, in the order given. rMATS matches prep to post on the
    full BAM path, so prep and post must see byte-identical strings."""
    srr = df.set_index("sample_id")["srr_run"]
    duplicated = sorted(set(srr.index[srr.index.duplicated()]))
    if duplicated:
        raise RmatsError(f"duplicate sample_id in samplesheet: {', '.join(duplicated)}")

    missing = [s for s in sample_ids if s not in srr.index]
    if missing:
        raise RmatsError(f"sample_id not in samplesheet: {', '.join(missing)}")

    return [str(Path(align_dir) / f"{srr[s]}.bam") for s in sample_ids]


def write_bam_list(paths: list[str], path: str | Path) -> None:
    """Write a ``--b1``/``--b2`` file. rMATS reads it as one comma-separated line."""
    if not paths:
        raise RmatsError(f"{path}: refusing to write an empty BAM list")
    Path(path).write_text(",".join(paths) + "\n")


def write_group_order(order: dict[str, list[str]], path: str | Path) -> None:
    """Write the sidecar :func:`splice_cohort_quant.events.load_group_order` reads; b2 may be empty."""
    if not order.get("b1"):
        raise RmatsError("group order has no b1 samples")

    lines = [_ORDER_HEADER, "group\tposition\tsample_id\n"]
    for group in GROUPS:
        for position, sample_id in enumerate(order.get(group) or []):
            lines.append(f"{group}\t{position}\t{sample_id}\n")
    Path(path).write_text("".join(lines))
