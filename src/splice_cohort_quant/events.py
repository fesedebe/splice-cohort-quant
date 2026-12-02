"""rMATS post tables: event identity, the position-to-sample sidecar, per-sample lists."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

__all__ = [
    "COUNT_COLUMNS",
    "EVENT_COORD_COLUMNS",
    "EVENT_TYPES",
    "GROUPS",
    "EventTableError",
    "event_key",
    "load_group_order",
    "load_rmats_table",
    "parse_count_list",
    "parse_psi_list",
]

#: Per-sample junction counts behind each PSI column, comma-separated in --b1/--b2 order.
COUNT_COLUMNS = {
    "IncLevel1": ("IJC_SAMPLE_1", "SJC_SAMPLE_1"),
    "IncLevel2": ("IJC_SAMPLE_2", "SJC_SAMPLE_2"),
}

EVENT_TYPES = ("SE", "A5SS", "A3SS", "MXE", "RI")
GROUPS = ("b1", "b2")

#: Event identity. rMATS's ``ID`` is a per-run integer, so coordinates are the key.
EVENT_COORD_COLUMNS: dict[str, tuple[str, ...]] = {
    "SE": (
        "chr", "strand",
        "exonStart_0base", "exonEnd",
        "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
    ),
    "A5SS": (
        "chr", "strand",
        "longExonStart_0base", "longExonEnd",
        "shortES", "shortEE", "flankingES", "flankingEE",
    ),
    "A3SS": (
        "chr", "strand",
        "longExonStart_0base", "longExonEnd",
        "shortES", "shortEE", "flankingES", "flankingEE",
    ),
    "MXE": (
        "chr", "strand",
        "1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd",
        "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
    ),
    "RI": (
        "chr", "strand",
        "riExonStart_0base", "riExonEnd",
        "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
    ),
}

_NA_FIELDS = ("NA", "", "nan", "NaN", "None")


class EventTableError(ValueError):
    """Malformed rMATS output or group-order sidecar."""


def load_rmats_table(path: str | Path, event_type: str) -> pd.DataFrame:
    """Read one ``<EVENT>.MATS.{JC,JCEC}.txt`` and add ``event_type`` and ``event_key``."""
    event_type = _check_event_type(event_type)
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)

    missing = [c for c in EVENT_COORD_COLUMNS[event_type] if c not in df.columns]
    if missing:
        raise EventTableError(
            f"{path}: not a {event_type} rMATS table --- missing coordinate columns: "
            f"{', '.join(missing)}"
        )
    for col in ("IncLevel1", "IncLevel2"):
        if col not in df.columns:
            raise EventTableError(f"{path}: missing required column {col}")

    df = df.copy()
    df["event_type"] = event_type
    df["event_key"] = event_key(df, event_type)

    dupes = df["event_key"][df["event_key"].duplicated()].tolist()
    if dupes:
        raise EventTableError(
            f"{path}: duplicate event coordinates --- {len(dupes)} repeated key(s), "
            f"first: {dupes[0]}"
        )
    return df


def event_key(df: pd.DataFrame, event_type: str) -> pd.Series:
    """Coordinate-based event identity, e.g. ``SE|chr1|+|1000|1100|800|900|1200|1300``."""
    event_type = _check_event_type(event_type)
    parts = [pd.Series(event_type, index=df.index)]
    parts += [df[c].astype(str) for c in EVENT_COORD_COLUMNS[event_type]]
    return pd.Series(["|".join(vals) for vals in zip(*parts)], index=df.index)


def load_group_order(path: str | Path) -> dict[str, list[str]]:
    """Read the sidecar mapping ``--b1``/``--b2`` positions to ``sample_id``; ``b2`` is empty under
    design ``single``."""
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    for col in ("group", "position", "sample_id"):
        if col not in df.columns:
            raise EventTableError(f"{path}: group-order sidecar missing column {col}")

    order: dict[str, list[str]] = {}
    for group in GROUPS:
        rows = df[df["group"] == group].copy()
        if rows.empty:
            if group == "b1":
                raise EventTableError(f"{path}: no rows for group b1")
            order[group] = []
            continue
        rows["position"] = rows["position"].astype(int)
        rows = rows.sort_values("position")
        if rows["position"].tolist() != list(range(len(rows))):
            raise EventTableError(
                f"{path}: group {group} positions are not 0..{len(rows) - 1} without gaps "
                f"--- got {rows['position'].tolist()}"
            )
        order[group] = rows["sample_id"].tolist()

    dupes = sorted(set(order["b1"]) & set(order["b2"]))
    if dupes:
        raise EventTableError(f"{path}: sample(s) in both groups: {', '.join(dupes)}")
    return order


def parse_psi_list(value: str, n_expected: int, *, context: str = "") -> list[float | None]:
    """One comma-separated ``IncLevel`` cell to per-sample PSI; ``NA`` becomes ``None``."""
    fields = [f.strip() for f in str(value).split(",")]
    if len(fields) != n_expected:
        where = f" ({context})" if context else ""
        raise EventTableError(
            f"expected {n_expected} PSI values but found {len(fields)}{where} --- the "
            f"rMATS table and the group-order sidecar disagree"
        )
    out: list[float | None] = []
    for field in fields:
        if field in _NA_FIELDS:
            out.append(None)
        else:
            try:
                out.append(float(field))
            except ValueError as exc:  # noqa: PERF203
                raise EventTableError(
                    f"unparseable PSI value {field!r}{f' ({context})' if context else ''}"
                ) from exc
    return out


def parse_count_list(value: str, n_expected: int, *, context: str = "") -> list[int]:
    """One comma-separated ``IJC``/``SJC`` cell to per-sample counts (never NA)."""
    fields = [f.strip() for f in str(value).split(",")]
    if len(fields) != n_expected:
        where = f" ({context})" if context else ""
        raise EventTableError(
            f"expected {n_expected} counts but found {len(fields)}{where} --- the rMATS "
            f"table and the group-order sidecar disagree"
        )
    out: list[int] = []
    for field in fields:
        try:
            out.append(int(field))
        except ValueError as exc:  # noqa: PERF203
            raise EventTableError(
                f"unparseable junction count {field!r}{f' ({context})' if context else ''}"
            ) from exc
    return out


def _check_event_type(event_type: str) -> str:
    if event_type not in EVENT_TYPES:
        raise EventTableError(
            f"unknown event type {event_type!r} --- expected one of {', '.join(EVENT_TYPES)}"
        )
    return event_type
