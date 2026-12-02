#!/usr/bin/env python3
"""Alternatively-spliced event counts over a sweep of sample fractions, from a run's post tables.

    uv run python tools/as_sweep.py --results results/<RUN>_<REF> [--fracs 0.05 0.1 0.25 0.5 0.75]

For choosing `as_min_sample_frac`; same arithmetic as the pipeline's as/ tables.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd

from splice_cohort_quant.as_events import event_stats
from splice_cohort_quant.events import EVENT_TYPES, load_group_order, load_rmats_table


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--results", type=Path, required=True, help="results/<RUN>_<REF>")
    p.add_argument("--counting", default="JC", choices=("JC", "JCEC"))
    p.add_argument("--types", nargs="+", default=list(EVENT_TYPES), choices=EVENT_TYPES)
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-psi", type=float, default=0.05)
    p.add_argument("--max-psi", type=float, default=0.95)
    p.add_argument("--fracs", type=float, nargs="+", default=[0.05, 0.10, 0.25, 0.50, 0.75])
    args = p.parse_args(argv)

    order = load_group_order(args.results / "call" / "group_order.tsv")
    n_samples = len(order["b1"]) + len(order.get("b2") or [])
    counts = {f"{f:.0%}": dict.fromkeys(args.types, 0) for f in args.fracs}
    n_all = 0
    for t in args.types:
        table = load_rmats_table(args.results / "call" / "post" / f"{t}.MATS.{args.counting}.txt", t)
        stats = event_stats(table, order, min_reads=args.min_reads)
        alt = (stats["mean_psi"] >= args.min_psi) & (stats["mean_psi"] <= args.max_psi)
        n_all += len(stats)
        for f in args.fracs:
            counts[f"{f:.0%}"][t] = int(((stats["frac_quantifiable"] >= f) & alt).sum())

    tab = pd.DataFrame(counts).T[args.types]
    tab["Total"] = tab.sum(axis=1)
    tab["pct_of_all"] = (100 * tab["Total"] / n_all).round(1)
    tab.insert(0, "samples_needed", [math.ceil(f * n_samples) for f in args.fracs])
    tab.index.name = "min_sample_frac"
    print(
        f"AS events: >= {args.min_reads} junction reads in >= fraction of {n_samples} samples, "
        f"mean PSI {args.min_psi}-{args.max_psi}; {n_all:,} events in total\n"
    )
    print(tab.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
