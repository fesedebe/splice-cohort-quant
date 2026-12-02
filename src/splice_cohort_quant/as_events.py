"""Sample-level alternative-splicing calls from one rMATS post table, for any design.

A sample is quantifiable for an event at ``IJC + SJC`` >= the read floor; an event is AS when
enough samples are quantifiable and their mean PSI is away from 0 and 1. PSI is recomputed
from counts and effective form lengths, rMATS's own definition before rounding.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterator

import numpy as np
import pandas as pd

from .events import COUNT_COLUMNS, EventTableError

__all__ = ["STAT_COLUMNS", "as_summary", "as_table", "event_stats"]

STAT_COLUMNS = ("n_samples", "n_quantifiable", "frac_quantifiable", "mean_psi", "psi_range")
_CHUNK = 50_000


def _split_counts(chunk: pd.DataFrame, column: str, n: int) -> np.ndarray:
    parts = chunk[column].str.split(",", expand=True)
    if parts.shape[1] != n:
        raise EventTableError(
            f"expected {n} values in {column} but found {parts.shape[1]} --- the rMATS "
            f"table and the group-order sidecar disagree"
        )
    return parts.apply(pd.to_numeric).to_numpy(dtype=np.float64)


def _chunks(table: pd.DataFrame) -> Iterator[pd.DataFrame]:
    for start in range(0, len(table), _CHUNK):
        yield table.iloc[start:start + _CHUNK]


def _psi_and_depth(chunk: pd.DataFrame, order: dict[str, list[str]]) -> tuple[np.ndarray, np.ndarray]:
    inc, skp = [], []
    for column, group in (("IncLevel1", "b1"), ("IncLevel2", "b2")):
        n = len(order.get(group) or [])
        if n == 0:
            continue
        inc_col, skp_col = COUNT_COLUMNS[column]
        inc.append(_split_counts(chunk, inc_col, n))
        skp.append(_split_counts(chunk, skp_col, n))
    inc_m, skp_m = np.hstack(inc), np.hstack(skp)
    inc_len = pd.to_numeric(chunk["IncFormLen"]).to_numpy(dtype=np.float64)[:, None]
    skp_len = pd.to_numeric(chunk["SkipFormLen"]).to_numpy(dtype=np.float64)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        inc_n, skp_n = inc_m / inc_len, skp_m / skp_len
        psi = inc_n / (inc_n + skp_n)
    return psi, inc_m + skp_m


def _stats(psi: np.ndarray, depth: np.ndarray, min_reads: int) -> dict[str, np.ndarray]:
    ok = depth >= min_reads
    kept = np.where(ok, psi, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(kept, axis=1)
        rng = np.nanmax(kept, axis=1) - np.nanmin(kept, axis=1)
    n_q = ok.sum(axis=1)
    return {
        "n_samples": np.full(len(n_q), psi.shape[1]),
        "n_quantifiable": n_q,
        "frac_quantifiable": n_q / psi.shape[1],
        "mean_psi": mean,
        "psi_range": rng,
    }


def event_stats(
    table: pd.DataFrame,
    order: dict[str, list[str]],
    *,
    min_reads: int,
    groups: dict[str, list[str]] | None = None,
) -> pd.DataFrame:
    """Per event: quantifiable-sample count and fraction, mean PSI and PSI range over the
    quantifiable samples, for all samples and for each named group of samples."""
    if int(min_reads) < 1:
        raise EventTableError(f"min_reads must be >= 1, got {min_reads}")
    samples = list(order["b1"]) + list(order.get("b2") or [])
    index_of = {s: i for i, s in enumerate(samples)}
    group_cols: dict[str, list[int]] = {}
    for name, ids in (groups or {}).items():
        missing = [s for s in ids if s not in index_of]
        if missing:
            raise EventTableError(f"group {name!r}: sample(s) not in the sidecar: {', '.join(missing)}")
        if not ids:
            raise EventTableError(f"group {name!r} has no samples")
        group_cols[name] = [index_of[s] for s in ids]

    pieces = []
    for chunk in _chunks(table):
        psi, depth = _psi_and_depth(chunk, order)
        cols = _stats(psi, depth, min_reads)
        for name, idx in group_cols.items():
            sub = _stats(psi[:, idx], depth[:, idx], min_reads)
            for key in ("n_quantifiable", "frac_quantifiable", "mean_psi", "psi_range"):
                cols[f"{key}_{name}"] = sub[key]
        pieces.append(pd.DataFrame(cols, index=chunk["event_key"].to_numpy()))
    out = pd.concat(pieces)
    out.index.name = "event_key"
    for col in ("geneSymbol", "event_type"):
        if col in table.columns:
            out.insert(0, col, table[col].to_numpy())
    return out


def as_table(
    table: pd.DataFrame,
    order: dict[str, list[str]],
    *,
    min_reads: int,
    min_sample_frac: float,
    min_psi: float,
    max_psi: float,
    groups: dict[str, list[str]] | None = None,
) -> pd.DataFrame:
    """:func:`event_stats` plus ``is_quantifiable`` and ``is_as`` flags, overall and per group."""
    if not 0.0 < min_sample_frac <= 1.0:
        raise EventTableError(f"min_sample_frac must be in (0, 1], got {min_sample_frac}")
    if not 0.0 <= min_psi < max_psi <= 1.0:
        raise EventTableError(f"need 0 <= min_psi < max_psi <= 1, got {min_psi}, {max_psi}")

    out = event_stats(table, order, min_reads=min_reads, groups=groups)
    for suffix in ("", *(f"_{g}" for g in (groups or {}))):
        quant = out[f"frac_quantifiable{suffix}"] >= min_sample_frac
        mean = out[f"mean_psi{suffix}"]
        out[f"is_quantifiable{suffix}"] = quant.to_numpy()
        out[f"is_as{suffix}"] = (quant & (mean >= min_psi) & (mean <= max_psi)).fillna(False).to_numpy()
    return out


def as_summary(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per event type plus ``Total``: events, quantifiable, alternatively spliced."""
    rows = {}
    for name, df in tables.items():
        for col in ("is_quantifiable", "is_as"):
            if col not in df.columns:
                raise EventTableError(f"{name}: no {col} column --- not an as_events table")
        rows[name] = {
            "events": len(df),
            "quantifiable": int(df["is_quantifiable"].astype(bool).sum()),
            "alternatively_spliced": int(df["is_as"].astype(bool).sum()),
        }
    out = pd.DataFrame(rows).T
    out.loc["Total"] = out.sum()
    out["pct_alternatively_spliced"] = (100 * out["alternatively_spliced"] / out["events"]).round(2)
    out.index.name = "event_type"
    return out
