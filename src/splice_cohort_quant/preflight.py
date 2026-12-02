"""Pre-flight checks on FASTQ files before alignment.

Tiers 1 and 2 read the head of each file; tier 3 decompresses every byte. Files are
``<srr_run>_1.fastq.gz`` / ``_2.fastq.gz``, looked up from the samplesheet, never parsed.
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

__all__ = [
    "MATE_SUFFIXES",
    "FastqStat",
    "Inventory",
    "PreflightError",
    "detect_encoding",
    "head_records",
    "inventory",
    "pair_head_check",
    "profile_fastq",
    "scan_full",
    "select_runs",
    "tier2_report",
]

MATE_SUFFIXES = ("_1", "_2")

#: Phred+33 spans '!'(33)..'I'(73) for modern Illumina; Phred+64 spans '@'(64)..'h'(104).
#: Any character below 64 rules out +64. Characters above 73 with none below 64 indicate +64.
_P33_MIN, _P64_MIN = 33, 64

#: Classifies files the sheet did not claim; expected runs are looked up, not matched.
_FASTQ_RE = re.compile(r"^(?P<run>.+?)(?P<mate>_[12])?\.fastq\.gz$")


class PreflightError(ValueError):
    """Raised when the FASTQ directory or a file is structurally unusable."""


@dataclass
class Inventory:
    """Tier 1: what is on disk, reconciled against the samplesheet."""

    paired: dict[str, dict[str, Path]] = field(default_factory=dict)
    missing_runs: list[str] = field(default_factory=list)
    incomplete: dict[str, list[str]] = field(default_factory=dict)
    unpaired_extra: list[Path] = field(default_factory=list)
    unknown_runs: dict[str, list[Path]] = field(default_factory=dict)
    unparsed: list[Path] = field(default_factory=list)

    @property
    def n_complete(self) -> int:
        return len(self.paired)

    @property
    def ok(self) -> bool:
        return not (self.missing_runs or self.incomplete or self.unparsed)

    def __str__(self) -> str:
        lines = [f"complete pairs      : {self.n_complete}"]
        if self.missing_runs:
            lines.append(f"MISSING from disk   : {len(self.missing_runs)} — {', '.join(self.missing_runs[:5])}")
        if self.incomplete:
            lines.append(f"INCOMPLETE pairs    : {len(self.incomplete)} — {', '.join(list(self.incomplete)[:5])}")
        if self.unpaired_extra:
            lines.append(f"unpaired --split-3  : {len(self.unpaired_extra)} (decide: use or drop)")
        if self.unknown_runs:
            lines.append(f"not in samplesheet  : {len(self.unknown_runs)} run(s) — check samples.excluded.tsv")
        if self.unparsed:
            lines.append(f"UNRECOGNISED names  : {len(self.unparsed)}")
        return "\n".join(lines)


@dataclass(frozen=True)
class FastqStat:
    """Tier 2: what the head of one file says."""

    path: Path
    n_sampled: int
    min_len: int
    max_len: int
    modal_len: int
    variable_length: bool
    encoding: str
    first_id: str

    def __str__(self) -> str:
        length = f"{self.modal_len}" if not self.variable_length else f"{self.min_len}-{self.max_len} (variable)"
        return f"{self.path.name}  len={length}  {self.encoding}  n={self.n_sampled}"


def inventory(fastq_dir: str | Path, samplesheet: pd.DataFrame) -> Inventory:
    """Reconcile a flat FASTQ directory against the sheet's ``srr_run`` column. Reports rather
    than raises: missing runs, half-pairs, leftovers and unclaimed files need a human decision."""
    fastq_dir = Path(fastq_dir)
    if not fastq_dir.is_dir():
        raise PreflightError(f"{fastq_dir} is not a directory")
    if "srr_run" not in samplesheet.columns:
        raise PreflightError("samplesheet has no srr_run column")

    expected = set(samplesheet["srr_run"].astype(str))
    inv = Inventory()
    claimed: set[Path] = set()

    for run in sorted(expected):
        mates = {m: fastq_dir / f"{run}{m}.fastq.gz" for m in MATE_SUFFIXES}
        present = {m: p for m, p in mates.items() if p.is_file()}
        claimed.update(present.values())
        if not present:
            inv.missing_runs.append(run)
        elif set(present) != set(MATE_SUFFIXES):
            inv.incomplete[run] = sorted(present)
        else:
            inv.paired[run] = present

    for path in sorted(fastq_dir.glob("*.fastq.gz")):
        if path in claimed:
            continue
        m = _FASTQ_RE.match(path.name)
        if not m:
            inv.unparsed.append(path)
            continue
        run, mate = m.group("run"), m.group("mate")
        if run in expected and mate is None:
            inv.unpaired_extra.append(path)
        else:
            inv.unknown_runs.setdefault(run, []).append(path)
    return inv


def head_records(path: str | Path, n: int = 10_000) -> list[tuple[str, str, str]]:
    """First ``n`` records as (id, seq, qual). Reads only what it needs."""
    out: list[tuple[str, str, str]] = []
    with gzip.open(path, "rt") as fh:
        while len(out) < n:
            rid = fh.readline()
            if not rid:
                break
            seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
            if not qual:
                raise PreflightError(f"{path}: truncated record at #{len(out) + 1}")
            if not rid.startswith("@") or not plus.startswith("+"):
                raise PreflightError(f"{path}: malformed FASTQ at record #{len(out) + 1}")
            out.append((rid[1:].strip(), seq.strip(), qual.strip()))
    if not out:
        raise PreflightError(f"{path}: no records")
    return out


def detect_encoding(quals: list[str]) -> str:
    """``phred+33`` / ``phred+64`` / ``ambiguous``. A character below chr(64) rules out +64;
    without one the range is consistent with +64 and is not assumed +33."""
    codes = {ord(c) for q in quals for c in q}
    if not codes:
        raise PreflightError("no quality characters to inspect")
    lo, hi = min(codes), max(codes)
    if lo < _P33_MIN:
        raise PreflightError(f"quality char below Phred+33 range (ord {lo})")
    if lo < _P64_MIN:
        return "phred+33"
    return "phred+64" if hi > 73 else "ambiguous"


def profile_fastq(path: str | Path, n: int = 10_000) -> FastqStat:
    """Tier 2 profile of one file: read length distribution, encoding, first read ID."""
    recs = head_records(path, n)
    lengths = [len(seq) for _, seq, _ in recs]
    modal = max(set(lengths), key=lengths.count)
    return FastqStat(
        path=Path(path),
        n_sampled=len(recs),
        min_len=min(lengths),
        max_len=max(lengths),
        modal_len=modal,
        variable_length=min(lengths) != max(lengths),
        encoding=detect_encoding([q for _, _, q in recs]),
        first_id=recs[0][0],
    )


def _base_id(read_id: str) -> str:
    """Read ID minus any /1 /2 suffix and anything after the first space."""
    return re.sub(r"/[12]$", "", read_id.split()[0])


def pair_head_check(r1: str | Path, r2: str | Path, n: int = 10_000) -> list[str]:
    """Tier 2 pairing check on the head of both mates. Returns problems, empty if fine."""
    a, b = head_records(r1, n), head_records(r2, n)
    problems: list[str] = []
    if len(a) != len(b):
        problems.append(f"head record counts differ: {len(a)} vs {len(b)}")
    for i, (ra, rb) in enumerate(zip(a, b)):
        if _base_id(ra[0]) != _base_id(rb[0]):
            problems.append(f"read IDs diverge at record #{i + 1}: {ra[0]!r} vs {rb[0]!r}")
            break
    return problems


def tier2_report(inv: Inventory, n: int = 10_000) -> pd.DataFrame:
    """Profile every complete pair. One row per run."""
    rows = []
    for run, mates in inv.paired.items():
        s1, s2 = profile_fastq(mates["_1"], n), profile_fastq(mates["_2"], n)
        rows.append(
            {
                "srr_run": run,
                "read_len_1": s1.modal_len,
                "read_len_2": s2.modal_len,
                "variable_length": s1.variable_length or s2.variable_length,
                "encoding": s1.encoding if s1.encoding == s2.encoding else f"{s1.encoding}/{s2.encoding}",
                "pair_problems": "; ".join(pair_head_check(mates["_1"], mates["_2"], n)) or "",
            }
        )
    return pd.DataFrame(rows, columns=[
        "srr_run", "read_len_1", "read_len_2", "variable_length", "encoding", "pair_problems",
    ])


def scan_full(path: str | Path) -> tuple[int, str | None]:
    """Tier 3: full decompress; returns (record_count, error or None). Catches truncated gzip
    and line counts that are not a multiple of 4, which survive tiers 1 and 2."""
    lines = 0
    try:
        with gzip.open(path, "rt") as fh:
            for _ in fh:
                lines += 1
    except (EOFError, OSError, gzip.BadGzipFile) as exc:
        return lines // 4, f"gzip error after {lines} lines: {exc}"
    if lines % 4:
        return lines // 4, f"line count {lines} is not a multiple of 4"
    return lines // 4, None


def select_runs(
    inv: Inventory,
    samplesheet: pd.DataFrame,
    n: int | None = None,
    *,
    only: list[str] | None = None,
) -> list[str]:
    """Pick ``n`` runs round-robin over the ``cohort`` column (all if ``n`` is None); ``only``
    names runs explicitly and ignores ``n``."""
    available = list(inv.paired)
    if only:
        missing = [r for r in only if r not in available]
        if missing:
            raise PreflightError(f"requested run(s) not among complete pairs: {', '.join(missing)}")
        return list(only)
    if n is None or n >= len(available):
        return sorted(available)

    if n < 1:
        raise PreflightError(f"n must be >= 1, got {n}")

    cohort = (
        samplesheet.set_index("srr_run")["cohort"].astype(str).to_dict()
        if "cohort" in samplesheet.columns
        else {}
    )
    groups: dict[str, list[str]] = {}
    for run in sorted(available):
        groups.setdefault(cohort.get(run, ""), []).append(run)

    # Blank cohort last, so a small test run reaches every labelled group first.
    picked: list[str] = []
    keys = sorted(groups, key=lambda k: (k == "", k))
    while len(picked) < n:
        progressed = False
        for k in keys:
            if groups[k]:
                picked.append(groups[k].pop(0))
                progressed = True
                if len(picked) == n:
                    break
        if not progressed:
            break
    return picked
