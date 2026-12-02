"""Poly(A) assertion gate from RSeQC ``read_distribution.py`` output.

Poly(A) selection depletes unspliced pre-mRNA, so a poly(A) library predicts an intron-poor
read distribution; a high intronic fraction changes what every PSI measures, hence a gate.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

__all__ = [
    "EXONIC_GROUPS",
    "PolyAError",
    "ReadDistribution",
    "assert_polya",
    "intronic_fraction",
    "parse_read_distribution",
    "summarise",
]

#: The three groups that make up exonic signal, spelled as RSeQC spells them.
EXONIC_GROUPS = ("CDS_Exons", "5'UTR_Exons", "3'UTR_Exons")

_INTRON_GROUP = "Introns"
_TOTAL_RE = re.compile(r"^Total (Reads|Tags|Assigned Tags)\s+(\d+)\s*$", re.MULTILINE)
#: Group rows are label + three numeric columns; Tags/Kb is a float, the rest integers.
_ROW_RE = re.compile(r"^(\S+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s*$", re.MULTILINE)


class PolyAError(ValueError):
    """Raised when RSeQC output cannot be parsed, or the poly(A) assertion fails."""


@dataclass(frozen=True)
class ReadDistribution:
    """One sample's read distribution, with the tag counts the fraction rests on."""

    srr_run: str
    total_reads: int
    assigned_tags: int
    exonic_tags: int
    intronic_tags: int

    @property
    def intronic_fraction(self) -> float:
        """Intronic share of genic tags. Denominator is exonic + intronic, not ``Total Assigned
        Tags``: RSeQC's TSS/TES flank groups are nested and would be double-counted."""
        genic = self.exonic_tags + self.intronic_tags
        return self.intronic_tags / genic if genic else 0.0


def parse_read_distribution(path: str | Path, srr_run: str = "") -> ReadDistribution:
    """Parse one ``read_distribution.py`` report."""
    text = Path(path).read_text()

    totals = {label: int(value) for label, value in _TOTAL_RE.findall(text)}
    if "Assigned Tags" not in totals:
        raise PolyAError(f"{path}: no 'Total Assigned Tags' line")

    rows = {label: int(tags) for label, _bases, tags, _per_kb in _ROW_RE.findall(text)}
    missing = [g for g in (*EXONIC_GROUPS, _INTRON_GROUP) if g not in rows]
    if missing:
        raise PolyAError(f"{path}: missing group row(s): {', '.join(missing)}")

    return ReadDistribution(
        srr_run=srr_run or Path(path).name.split(".")[0],
        total_reads=totals.get("Reads", 0),
        assigned_tags=totals["Assigned Tags"],
        exonic_tags=sum(rows[g] for g in EXONIC_GROUPS),
        intronic_tags=rows[_INTRON_GROUP],
    )


def intronic_fraction(path: str | Path) -> float:
    """Intronic share of genic tags for one report."""
    return parse_read_distribution(path).intronic_fraction


def summarise(paths: dict[str, str | Path]) -> pd.DataFrame:
    """One row per run, in samplesheet-joinable shape. Keyed by ``srr_run``."""
    dists = [parse_read_distribution(path, run) for run, path in sorted(paths.items())]
    return pd.DataFrame(
        [
            {
                "srr_run": d.srr_run,
                "total_reads": d.total_reads,
                "assigned_tags": d.assigned_tags,
                "exonic_tags": d.exonic_tags,
                "intronic_tags": d.intronic_tags,
                "intronic_frac": round(d.intronic_fraction, 4),
            }
            for d in dists
        ],
        columns=[
            "srr_run",
            "total_reads",
            "assigned_tags",
            "exonic_tags",
            "intronic_tags",
            "intronic_frac",
        ],
    )


def assert_polya(
    df: pd.DataFrame,
    *,
    max_intronic_frac: float,
    expect_polya: bool = True,
    strict: bool = True,
) -> str:
    """Check the cohort against the poly(A) expectation; return the report. Raises
    :class:`PolyAError` over ``max_intronic_frac`` when ``strict``; ``expect_polya=False`` only describes."""
    if df.empty:
        raise PolyAError("no read_distribution reports to summarise")

    frac = df["intronic_frac"]
    lines = [
        f"samples           {len(df)}",
        f"intronic_frac     min {frac.min():.4f}  median {frac.median():.4f}  "
        f"max {frac.max():.4f}",
    ]

    if not expect_polya:
        lines.append("expect_polyA is false --- no assertion applied")
        return "\n".join(lines)

    over = df.loc[frac > max_intronic_frac, ["srr_run", "intronic_frac"]]
    lines.append(f"threshold         {max_intronic_frac}")
    lines.append(f"over threshold    {len(over)}")

    if over.empty:
        lines.append("PASS --- poly(A) depletion of intronic signal is consistent")
        return "\n".join(lines)

    worst = over.sort_values("intronic_frac", ascending=False).head(10)
    listing = "\n".join(
        f"  {r.srr_run}\t{r.intronic_frac:.4f}" for r in worst.itertuples()
    )
    verdict = (
        f"{len(over)} of {len(df)} sample(s) exceed max_intronic_frac="
        f"{max_intronic_frac}:\n{listing}"
    )
    if strict:
        raise PolyAError(
            f"{verdict}\n\nThe libraries are not behaving as poly(A)-enriched --- check the "
            f"run before overriding. Set qc_strict: false to downgrade this to a warning."
        )
    lines.append(f"FAIL (qc_strict false, continuing)\n{verdict}")
    return "\n".join(lines)
