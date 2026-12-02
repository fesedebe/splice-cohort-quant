"""rMATS post tables: loading, coordinate keys, the group-order sidecar, per-sample parsing.

``SE.MATS.JC.toy.txt`` is hand-written in real ``--task post`` shape (6 events, 6 patients
in each group), so these tests double as the contract with rMATS's column names and its
comma-separated per-sample layout.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from splice_cohort_quant.events import (
    EventTableError,
    event_key,
    load_group_order,
    load_rmats_table,
    parse_count_list,
    parse_psi_list,
)

FIXTURES = Path(__file__).parent / "fixtures"
TOY_TABLE = FIXTURES / "SE.MATS.JC.toy.txt"
TOY_ORDER = FIXTURES / "rmats_group_order.toy.tsv"

PATIENTS = [f"P_{i:03d}" for i in range(1, 7)]


@pytest.fixture
def table() -> pd.DataFrame:
    return load_rmats_table(TOY_TABLE, "SE")


@pytest.fixture
def order() -> dict[str, list[str]]:
    return load_group_order(TOY_ORDER)


def key(n: int) -> str:
    coords = {
        1: ("chr1", "+", 1000), 2: ("chr1", "-", 2000), 3: ("chr2", "+", 3000),
        4: ("chr2", "-", 4000), 5: ("chr3", "+", 5000), 6: ("chr3", "-", 6000),
    }
    chrom, strand, start = coords[n]
    return (
        f"SE|{chrom}|{strand}|{start}|{start + 100}|{start - 200}|{start - 100}"
        f"|{start + 200}|{start + 300}"
    )


def test_loads_all_events(table: pd.DataFrame) -> None:
    assert len(table) == 6
    assert list(table["geneSymbol"]) == ["AAA", "BBB", "CCC", "DDD", "EEE", "FFF"]


def test_event_key_is_coordinate_based_not_rmats_id(table: pd.DataFrame) -> None:
    assert list(table["event_key"]) == [key(n) for n in range(1, 7)]
    assert "ID" not in table["event_key"].iloc[0]


def test_duplicate_id_column_does_not_break_loading(table: pd.DataFrame) -> None:
    # rMATS emits two columns named ID; pandas renames the second to ID.1.
    assert "ID" in table.columns and "ID.1" in table.columns


def test_wrong_event_type_is_rejected() -> None:
    with pytest.raises(EventTableError, match="missing coordinate columns"):
        load_rmats_table(TOY_TABLE, "MXE")


def test_unknown_event_type_is_rejected() -> None:
    with pytest.raises(EventTableError, match="unknown event type"):
        load_rmats_table(TOY_TABLE, "SkippedExon")


def test_duplicate_coordinates_are_rejected(tmp_path: Path) -> None:
    lines = TOY_TABLE.read_text().splitlines()
    dup = tmp_path / "SE.MATS.JC.txt"
    dup.write_text("\n".join(lines + [lines[1]]) + "\n")
    with pytest.raises(EventTableError, match="duplicate event coordinates"):
        load_rmats_table(dup, "SE")


def test_event_key_differs_by_strand() -> None:
    df = pd.DataFrame(
        {
            "chr": ["chr1", "chr1"], "strand": ["+", "-"],
            "exonStart_0base": ["100", "100"], "exonEnd": ["200", "200"],
            "upstreamES": ["1", "1"], "upstreamEE": ["2", "2"],
            "downstreamES": ["3", "3"], "downstreamEE": ["4", "4"],
        }
    )
    keys = event_key(df, "SE")
    assert keys.iloc[0] != keys.iloc[1]


def test_group_order_round_trip(order: dict[str, list[str]]) -> None:
    assert order["b1"] == [f"{p}_Dx" for p in PATIENTS]
    assert order["b2"] == [f"{p}_Rel" for p in PATIENTS]


def test_group_order_rejects_gapped_positions(tmp_path: Path) -> None:
    p = tmp_path / "order.tsv"
    p.write_text(
        "group\tposition\tsample_id\nb1\t0\tA_Dx\nb1\t2\tB_Dx\nb2\t0\tA_Rel\nb2\t1\tB_Rel\n"
    )
    with pytest.raises(EventTableError, match="not 0..1 without gaps"):
        load_group_order(p)


def test_group_order_allows_unequal_groups_and_an_empty_b2(tmp_path: Path) -> None:
    p = tmp_path / "order.tsv"
    p.write_text("group\tposition\tsample_id\nb1\t0\tA_Dx\nb1\t1\tB_Dx\nb2\t0\tA_Rel\n")
    assert load_group_order(p) == {"b1": ["A_Dx", "B_Dx"], "b2": ["A_Rel"]}
    p.write_text("group\tposition\tsample_id\nb1\t0\tA_Dx\n")
    assert load_group_order(p) == {"b1": ["A_Dx"], "b2": []}


def test_group_order_requires_b1(tmp_path: Path) -> None:
    p = tmp_path / "order.tsv"
    p.write_text("group\tposition\tsample_id\nb2\t0\tA_Rel\n")
    with pytest.raises(EventTableError, match="no rows for group b1"):
        load_group_order(p)


def test_group_order_rejects_a_sample_in_both_groups(tmp_path: Path) -> None:
    p = tmp_path / "order.tsv"
    p.write_text("group\tposition\tsample_id\nb1\t0\tA\nb2\t0\tA\n")
    with pytest.raises(EventTableError, match="in both groups: A"):
        load_group_order(p)


def test_na_parses_to_none_not_zero() -> None:
    assert parse_psi_list("0.5,NA,0.25", 3) == [0.5, None, 0.25]


def test_psi_list_length_mismatch_is_an_error() -> None:
    # A short list would silently shift every downstream sample by one position.
    with pytest.raises(EventTableError, match="expected 6 PSI values but found 3"):
        parse_psi_list("0.1,0.2,0.3", 6)


def test_parse_count_list_returns_ints() -> None:
    assert parse_count_list("10,0,30", 3) == [10, 0, 30]


def test_parse_count_list_rejects_length_mismatch() -> None:
    with pytest.raises(EventTableError, match="expected 4 counts"):
        parse_count_list("1,2,3", 4)


def test_parse_count_list_rejects_non_integer() -> None:
    with pytest.raises(EventTableError, match="unparseable junction count"):
        parse_count_list("1,NA,3", 3)
