"""Classify library strandedness from RSeQC ``infer_experiment.py`` output.

rMATS takes it as ``--libType`` and a wrong value biases every PSI silently. The dominant
convention decides: 1++,1--,2+-,2-+ -> fr-secondstrand; 1+-,1-+,2++,2-- -> fr-firststrand;
neither -> unstranded.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

__all__ = [
    "LIBTYPES",
    "StrandednessError",
    "StrandCall",
    "assert_strandedness",
    "classify",
    "parse_infer_experiment",
    "summarise",
]

LIBTYPES = ("unstranded", "fr-firststrand", "fr-secondstrand")

#: RSeQC's own labels for the two conventions, verbatim.
_SECOND = "1++,1--,2+-,2-+"
_FIRST = "1+-,1-+,2++,2--"

_FAILED_RE = re.compile(r"Fraction of reads failed to determine:\s*([\d.]+)")
_FRAC_RE = re.compile(r'Fraction of reads explained by "([^"]+)":\s*([\d.]+)')


class StrandednessError(ValueError):
    """Raised when RSeQC output cannot be parsed or classified."""


@dataclass(frozen=True)
class StrandCall:
    """One sample's call, with the evidence it rests on."""

    srr_run: str
    failed: float
    second: float
    first: float
    libtype: str

    @property
    def dominance(self) -> float:
        """Share of the determined reads going to the winning convention, 0.5-1.0."""
        total = self.second + self.first
        return max(self.second, self.first) / total if total else 0.0


def parse_infer_experiment(path: str | Path) -> tuple[float, float, float]:
    """Return ``(failed, second, first)`` fractions from one RSeQC report. A single-end report is
    rejected rather than guessed at, since the workflow is paired-end."""
    text = Path(path).read_text()
    fracs = {label: float(value) for label, value in _FRAC_RE.findall(text)}
    if _SECOND not in fracs or _FIRST not in fracs:
        raise StrandednessError(
            f"{path}: expected both paired-end conventions, found {sorted(fracs) or 'none'}"
        )
    failed = _FAILED_RE.search(text)
    if failed is None:
        raise StrandednessError(f"{path}: no 'failed to determine' line")
    return float(failed.group(1)), fracs[_SECOND], fracs[_FIRST]


def classify(second: float, first: float, *, threshold: float = 0.8) -> str:
    """Map the two fractions to an rMATS ``--libType``. ``threshold`` is the share of determined
    reads one convention must win; anything between stays ``unstranded``, the conservative call."""
    total = second + first
    if total <= 0:
        raise StrandednessError("both convention fractions are zero")
    if second / total >= threshold:
        return "fr-secondstrand"
    if first / total >= threshold:
        return "fr-firststrand"
    return "unstranded"


def summarise(paths: dict[str, str | Path], *, threshold: float = 0.8) -> pd.DataFrame:
    """One row per run, in samplesheet-joinable shape. Keyed by ``srr_run``."""
    calls = []
    for run, path in sorted(paths.items()):
        failed, second, first = parse_infer_experiment(path)
        calls.append(
            StrandCall(run, failed, second, first, classify(second, first, threshold=threshold))
        )
    return pd.DataFrame(
        [
            {
                "srr_run": c.srr_run,
                "failed": c.failed,
                "second": c.second,
                "first": c.first,
                "dominance": round(c.dominance, 4),
                "libtype": c.libtype,
            }
            for c in calls
        ],
        columns=["srr_run", "failed", "second", "first", "dominance", "libtype"],
    )


def assert_strandedness(df: pd.DataFrame, expected: str, *, strict: bool = True) -> str:
    """Check every sample's call against the configured ``strandedness``; return the report.
    Raises :class:`StrandednessError` on any disagreement when ``strict``."""
    if expected not in LIBTYPES:
        raise StrandednessError(
            f"strandedness {expected!r} is not one of {', '.join(LIBTYPES)}"
        )
    if df.empty:
        raise StrandednessError("no infer_experiment reports to summarise")

    counts = df["libtype"].value_counts()
    lines = [
        f"samples           {len(df)}",
        f"configured        {expected}",
        "calls             " + ", ".join(f"{k} {v}" for k, v in counts.items()),
        f"lowest dominance  {df['dominance'].min():.3f}",
    ]

    bad = df.loc[df["libtype"] != expected, ["srr_run", "libtype", "dominance"]]
    if bad.empty:
        lines.append("PASS --- every sample agrees with the configured strandedness")
        return "\n".join(lines)

    worst = bad.sort_values("dominance", ascending=False).head(10)
    listing = "\n".join(
        f"  {r.srr_run}\t{r.libtype}\t{r.dominance:.3f}" for r in worst.itertuples()
    )
    verdict = f"{len(bad)} of {len(df)} sample(s) disagree with strandedness={expected}:\n{listing}"
    if strict:
        raise StrandednessError(
            f"{verdict}\n\nrMATS --libType would be wrong for them. Set strandedness in "
            f"config/runs/<RUN>.yaml to the measured value, or qc_strict: false to continue."
        )
    lines.append(f"FAIL (qc_strict false, continuing)\n{verdict}")
    return "\n".join(lines)
