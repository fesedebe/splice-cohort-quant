"""Sample-level AS calls: PSI from counts, floors per sample, flags per event and per group."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from splice_cohort_quant.as_events import as_summary, as_table, event_stats
from splice_cohort_quant.events import EventTableError

ORDER = {"b1": ["A", "B"], "b2": ["C", "D"]}


def table(rows: list[tuple[list[int], list[int]]], inc_len: int = 100, skip_len: int = 50) -> pd.DataFrame:
    """One event per (inclusion counts, skipping counts) over samples A, B, C, D."""
    return pd.DataFrame(
        {
            "event_key": [f"SE|e{i}" for i in range(len(rows))],
            "geneSymbol": ["G"] * len(rows),
            "event_type": ["SE"] * len(rows),
            "IJC_SAMPLE_1": [",".join(map(str, inc[:2])) for inc, _ in rows],
            "SJC_SAMPLE_1": [",".join(map(str, skp[:2])) for _, skp in rows],
            "IJC_SAMPLE_2": [",".join(map(str, inc[2:])) for inc, _ in rows],
            "SJC_SAMPLE_2": [",".join(map(str, skp[2:])) for _, skp in rows],
            "IncFormLen": [str(inc_len)] * len(rows),
            "SkipFormLen": [str(skip_len)] * len(rows),
        }
    )


def test_psi_is_recomputed_from_counts_and_form_lengths() -> None:
    # inc 20 / len 100 = 0.2 ; skip 10 / len 50 = 0.2  -> PSI 0.5 in every sample
    t = table([([20, 20, 20, 20], [10, 10, 10, 10])])
    out = event_stats(t, ORDER, min_reads=10)
    assert out.loc["SE|e0", "mean_psi"] == pytest.approx(0.5)
    assert out.loc["SE|e0", "psi_range"] == pytest.approx(0.0)
    assert out.loc["SE|e0", ["n_samples", "n_quantifiable"]].tolist() == [4, 4]


def test_floor_is_per_sample_and_mean_is_over_quantifiable_samples_only() -> None:
    # A: 30/0 -> PSI 1.0 (quantifiable); B: 4/4 -> 8 reads, below floor; C, D: 0/30 -> PSI 0.0
    t = table([([30, 4, 0, 0], [0, 4, 30, 30])])
    out = event_stats(t, ORDER, min_reads=10)
    assert out.loc["SE|e0", "n_quantifiable"] == 3
    assert out.loc["SE|e0", "frac_quantifiable"] == pytest.approx(0.75)
    assert out.loc["SE|e0", "mean_psi"] == pytest.approx(1 / 3)
    assert out.loc["SE|e0", "psi_range"] == pytest.approx(1.0)


def test_zero_coverage_everywhere_is_nan_not_zero() -> None:
    out = event_stats(table([([0, 0, 0, 0], [0, 0, 0, 0])]), ORDER, min_reads=10)
    assert out.loc["SE|e0", "n_quantifiable"] == 0
    assert np.isnan(out.loc["SE|e0", "mean_psi"])


def test_as_flags() -> None:
    rows = [
        ([20, 20, 20, 20], [10, 10, 10, 10]),   # PSI 0.5 everywhere: AS
        ([30, 30, 30, 30], [0, 0, 0, 0]),       # PSI 1.0 everywhere: constitutive
        ([20, 20, 2, 2], [10, 10, 2, 2]),       # quantifiable in 2 of 4 only
    ]
    out = as_table(table(rows), ORDER, min_reads=10, min_sample_frac=0.5, min_psi=0.05, max_psi=0.95)
    assert out["is_quantifiable"].tolist() == [True, True, True]
    assert out["is_as"].tolist() == [True, False, True]
    strict = as_table(table(rows), ORDER, min_reads=10, min_sample_frac=0.75, min_psi=0.05, max_psi=0.95)
    assert strict["is_as"].tolist() == [True, False, False]


def test_groups_add_per_group_columns() -> None:
    # PSI 1.0 in A, B and 0.0 in C, D: AS overall (mean 0.5), constitutive within each group.
    t = table([([30, 30, 0, 0], [0, 0, 30, 30])])
    out = as_table(
        t, ORDER, min_reads=10, min_sample_frac=0.5, min_psi=0.05, max_psi=0.95,
        groups={"BM": ["A", "B"], "PB": ["C", "D"]},
    )
    assert bool(out.loc["SE|e0", "is_as"]) is True
    assert bool(out.loc["SE|e0", "is_as_BM"]) is False and bool(out.loc["SE|e0", "is_as_PB"]) is False
    assert out.loc["SE|e0", "mean_psi_BM"] == pytest.approx(1.0)
    assert out.loc["SE|e0", "mean_psi_PB"] == pytest.approx(0.0)


def test_group_with_unknown_sample_is_an_error() -> None:
    with pytest.raises(EventTableError, match="not in the sidecar: Z"):
        event_stats(table([([1, 1, 1, 1], [1, 1, 1, 1])]), ORDER, min_reads=10, groups={"x": ["A", "Z"]})


def test_sidecar_and_table_disagreeing_is_an_error() -> None:
    with pytest.raises(EventTableError, match="expected 3 values"):
        event_stats(table([([1, 1, 1, 1], [1, 1, 1, 1])]), {"b1": ["A", "B", "X"], "b2": ["C", "D"]}, min_reads=10)


def test_thresholds_are_validated() -> None:
    t = table([([1, 1, 1, 1], [1, 1, 1, 1])])
    with pytest.raises(EventTableError, match="min_reads"):
        event_stats(t, ORDER, min_reads=0)
    with pytest.raises(EventTableError, match="min_sample_frac"):
        as_table(t, ORDER, min_reads=10, min_sample_frac=0, min_psi=0.05, max_psi=0.95)
    with pytest.raises(EventTableError, match="min_psi < max_psi"):
        as_table(t, ORDER, min_reads=10, min_sample_frac=0.5, min_psi=0.9, max_psi=0.1)


def test_single_group_sidecar_with_empty_b2() -> None:
    t = table([([20, 20, 20, 20], [10, 10, 10, 10])])
    t = t.assign(IJC_SAMPLE_1=t["IJC_SAMPLE_1"] + "," + t["IJC_SAMPLE_2"], SJC_SAMPLE_1=t["SJC_SAMPLE_1"] + "," + t["SJC_SAMPLE_2"])
    out = event_stats(t, {"b1": ["A", "B", "C", "D"], "b2": []}, min_reads=10)
    assert out.loc["SE|e0", "n_samples"] == 4


def test_summary_counts_and_total() -> None:
    se = as_table(table([([20, 20, 20, 20], [10, 10, 10, 10]), ([30, 30, 30, 30], [0, 0, 0, 0])]), ORDER,
                  min_reads=10, min_sample_frac=0.5, min_psi=0.05, max_psi=0.95)
    ri = as_table(table([([2, 2, 2, 2], [2, 2, 2, 2])]), ORDER, min_reads=10, min_sample_frac=0.5, min_psi=0.05, max_psi=0.95)
    s = as_summary({"SE": se, "RI": ri})
    assert s.loc["SE", ["events", "quantifiable", "alternatively_spliced"]].tolist() == [2, 2, 1]
    assert s.loc["RI", ["events", "quantifiable", "alternatively_spliced"]].tolist() == [1, 0, 0]
    assert s.loc["Total", "alternatively_spliced"] == 1
    assert s.loc["Total", "pct_alternatively_spliced"] == pytest.approx(33.33, abs=0.01)


def test_on_the_rmats_shaped_fixture() -> None:
    """BBB has zero reads in one Dx sample: 11 of 12 quantifiable, mean over those 11."""
    from pathlib import Path

    from splice_cohort_quant.events import load_group_order, load_rmats_table

    fixtures = Path(__file__).parent / "fixtures"
    t = load_rmats_table(fixtures / "SE.MATS.JC.toy.txt", "SE")
    o = load_group_order(fixtures / "rmats_group_order.toy.tsv")
    out = event_stats(t, o, min_reads=10)
    bbb = out[out["geneSymbol"] == "BBB"].iloc[0]
    assert bbb["n_samples"] == 12 and bbb["n_quantifiable"] == 11
    assert bbb["mean_psi"] == pytest.approx((5 * 0.5 + 6 * 0.6) / 11)
    eee = out[out["geneSymbol"] == "EEE"].iloc[0]
    assert eee["n_quantifiable"] == 6  # every Dx sample has no reads
