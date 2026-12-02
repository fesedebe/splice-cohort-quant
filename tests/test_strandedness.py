from pathlib import Path

import pytest

from splice_cohort_quant.strandedness import (
    StrandednessError,
    assert_strandedness,
    classify,
    parse_infer_experiment,
    summarise,
)

REPORT = """This is PairEnd Data
Fraction of reads failed to determine: {failed}
Fraction of reads explained by "1++,1--,2+-,2-+": {second}
Fraction of reads explained by "1+-,1-+,2++,2--": {first}
"""


def write(path: Path, failed: str, second: str, first: str) -> Path:
    path.write_text(REPORT.format(failed=failed, second=second, first=first))
    return path


def test_parse_returns_three_fractions(tmp_path: Path) -> None:
    p = write(tmp_path / "r.txt", "0.0512", "0.4823", "0.4665")
    assert parse_infer_experiment(p) == (0.0512, 0.4823, 0.4665)


def test_parse_rejects_single_end(tmp_path: Path) -> None:
    p = tmp_path / "se.txt"
    p.write_text(
        'This is SingleEnd Data\n'
        'Fraction of reads failed to determine: 0.02\n'
        'Fraction of reads explained by "++,--": 0.49\n'
    )
    with pytest.raises(StrandednessError, match="paired-end"):
        parse_infer_experiment(p)


def test_parse_requires_failed_line(tmp_path: Path) -> None:
    p = tmp_path / "nofail.txt"
    p.write_text(
        'Fraction of reads explained by "1++,1--,2+-,2-+": 0.48\n'
        'Fraction of reads explained by "1+-,1-+,2++,2--": 0.47\n'
    )
    with pytest.raises(StrandednessError, match="failed to determine"):
        parse_infer_experiment(p)


def test_even_split_is_unstranded() -> None:
    assert classify(0.4823, 0.4665) == "unstranded"


def test_second_convention_dominant() -> None:
    assert classify(0.93, 0.04) == "fr-secondstrand"


def test_first_convention_dominant() -> None:
    assert classify(0.03, 0.91) == "fr-firststrand"


def test_ambiguous_zone_stays_unstranded() -> None:
    # 70/30 is lopsided but below threshold. Conservative: a wrong strand call inverts
    # which isoform a read supports, an unstranded call only costs sensitivity.
    assert classify(0.70, 0.30) == "unstranded"


def test_threshold_is_tunable() -> None:
    assert classify(0.70, 0.30, threshold=0.65) == "fr-secondstrand"


def test_classify_rejects_all_zero() -> None:
    with pytest.raises(StrandednessError):
        classify(0.0, 0.0)


def test_summarise_shape_and_dominance(tmp_path: Path) -> None:
    paths = {
        "SRR2": write(tmp_path / "b.txt", "0.02", "0.93", "0.05"),
        "SRR1": write(tmp_path / "a.txt", "0.05", "0.48", "0.47"),
    }
    df = summarise(paths)
    assert list(df.columns) == [
        "srr_run", "failed", "second", "first", "dominance", "libtype",
    ]
    assert list(df.srr_run) == ["SRR1", "SRR2"]  # sorted, not insertion order
    assert list(df.libtype) == ["unstranded", "fr-secondstrand"]
    assert df.dominance.iloc[0] == pytest.approx(0.48 / 0.95, abs=1e-4)


# --- the gate ---------------------------------------------------------------------------


def _calls(tmp_path: Path) -> "pd.DataFrame":
    return summarise({
        "SRR1": write(tmp_path / "a.txt", "0.05", "0.48", "0.47"),
        "SRR2": write(tmp_path / "b.txt", "0.04", "0.49", "0.47"),
        "SRR3": write(tmp_path / "c.txt", "0.02", "0.93", "0.05"),
    })


def test_assert_passes_when_every_sample_agrees(tmp_path: Path) -> None:
    df = _calls(tmp_path)
    report = assert_strandedness(df[df.srr_run != "SRR3"], "unstranded")
    assert "PASS" in report and "configured        unstranded" in report


def test_assert_fails_on_one_disagreeing_sample(tmp_path: Path) -> None:
    """rMATS takes one --libType, so one outlier is a problem whichever side is right."""
    with pytest.raises(StrandednessError, match=r"1 of 3 sample\(s\) disagree") as e:
        assert_strandedness(_calls(tmp_path), "unstranded")
    assert "SRR3\tfr-secondstrand" in str(e.value)
    assert "config/runs/<RUN>.yaml" in str(e.value)


def test_assert_names_every_sample_when_the_config_is_wrong(tmp_path: Path) -> None:
    with pytest.raises(StrandednessError, match=r"2 of 3 sample\(s\) disagree"):
        assert_strandedness(_calls(tmp_path), "fr-secondstrand")


def test_assert_non_strict_reports_instead_of_raising(tmp_path: Path) -> None:
    report = assert_strandedness(_calls(tmp_path), "unstranded", strict=False)
    assert "FAIL (qc_strict false, continuing)" in report and "SRR3" in report


def test_assert_rejects_unknown_expected_value(tmp_path: Path) -> None:
    with pytest.raises(StrandednessError, match="not one of"):
        assert_strandedness(_calls(tmp_path), "reverse")
