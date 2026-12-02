#!/usr/bin/env python3
"""Pre-flight on a FASTQ directory: inventory against the samplesheet, read length, encoding.

    uv run python tools/run_preflight.py --fastq-dir <dir> --samplesheet <tsv> [--design paired] [--tier3]

Tiers 1-2 read each file's head; tier 3 decompresses every byte. Writes results/preflight/.
The modal mate-1 read length is `rmats_read_length`.
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from splice_cohort_quant.preflight import inventory, scan_full, tier2_report  # noqa: E402
from splice_cohort_quant.samplesheet import DESIGNS, read_samplesheet  # noqa: E402


def _scan(item: tuple[str, str, str]) -> dict:
    run, mate, path = item
    n, err = scan_full(path)
    return {"srr_run": run, "mate": mate, "n_records": n, "error": err or ""}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fastq-dir", required=True, type=Path)
    ap.add_argument("--samplesheet", required=True, type=Path)
    ap.add_argument("--design", choices=DESIGNS, default="paired")
    ap.add_argument("--out-dir", default="results/preflight", type=Path)
    ap.add_argument("--head", type=int, default=10_000, help="records to sample per file")
    ap.add_argument("--tier3", action="store_true", help="full decompress (slow)")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args(argv)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    sheet = read_samplesheet(args.samplesheet, design=args.design)

    print("== tier 1: inventory ==")
    inv = inventory(args.fastq_dir, sheet)
    print(inv)
    if not inv.paired:
        print("\nNo complete pairs found. Stopping.", file=sys.stderr)
        return 1

    print(f"\n== tier 2: profiling {len(inv.paired)} pairs (head {args.head:,}) ==")
    t2 = tier2_report(inv, n=args.head)
    t2.to_csv(args.out_dir / "tier2_profile.tsv", sep="\t", index=False)

    print("\nread length (mate 1):")
    print(t2["read_len_1"].value_counts().sort_index().to_string())
    print("\nencoding:")
    print(t2["encoding"].value_counts().to_string())
    if t2["variable_length"].any():
        print(f"\nvariable-length reads in {int(t2['variable_length'].sum())} run(s)")
    bad = t2[t2["pair_problems"] != ""]
    if len(bad):
        print(f"\nPAIRING PROBLEMS in {len(bad)} run(s) — see tier2_profile.tsv")

    if args.tier3:
        items = [(r, m, str(p)) for r, mates in inv.paired.items() for m, p in sorted(mates.items())]
        print(f"\n== tier 3: full scan of {len(items)} files, {args.jobs} jobs ==")
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            rows = list(ex.map(_scan, items))
        t3 = pd.DataFrame(rows)
        t3.to_csv(args.out_dir / "tier3_scan.tsv", sep="\t", index=False)

        errs = t3[t3["error"] != ""]
        print(f"files with errors: {len(errs)}")
        counts = t3.pivot(index="srr_run", columns="mate", values="n_records")
        mismatch = counts[counts["_1"] != counts["_2"]] if {"_1", "_2"} <= set(counts.columns) else counts.iloc[:0]
        print(f"mate count mismatches: {len(mismatch)}")

    print(f"\nwrote {args.out_dir}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
