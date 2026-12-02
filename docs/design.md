# Design notes

Why the workflow is built the way it is.

## One samplesheet, one design key, every row aligned

The samplesheet is the single source of per-sample metadata and is validated on read: unknown values are errors, not guesses. `design` decides what rMATS compares. QC and alignment run on every row regardless; only rMATS grouping is design-dependent. Rows whose timepoint is not grouped (`Residual`, `Remission`, `Unknown`, `NonDisease`, controls) are still aligned so the junction pool and the QC gates see the whole study.

## Two-pass STAR, pooled across the cohort

Pass 1 discovers junctions per sample without writing a BAM. The pooled set (canonical, novel, at least three uniquely mapping reads in some sample, not mitochondrial) is shared by every sample's pass 2. Per-sample two-pass is deliberately not offered: it lets a junction be found in one sample and missed in another from depth alone, which manufactures PSI differences. `star_pass2_extra` exists because a large cohort's pooled junctions can exceed STAR's insertion limit. STAR writes an unsorted BAM and samtools sorts it, because STAR's sorter aborts rather than spilling when memory runs out.

## Gates, not reports

Two QC checks exit nonzero rather than writing a table nobody reads. The strandedness gate compares every sample's RSeQC call to the configured `strandedness` before any rMATS prep runs, since a wrong `--libType` biases every PSI silently. The poly(A) gate asserts the intronic fraction stays under `qc_max_intronic_frac`. `qc_strict: false` downgrades both to a logged FAIL.

## rMATS: prep per sample, post once, counting only

`--task prep` per BAM is the scatter, `--task post` the gather, so adding a sample means one prep and one post, and every event has consistent coordinates across the cohort. An integrity check (`--task inte`) runs before post. Post runs `--statoff`: it defines the event universe and counts junction reads per sample. The pipeline writes `group_order.tsv`, the only record of which comma-separated PSI position is which sample; rMATS does not emit it. Under `--statoff` rMATS also skips its own count filter, so every event it could define gets a row, including events with no reads anywhere. `call/event_set/` freezes the event definitions so another sample set can be quantified on the same events with `rmats_fixed_event_set`. Post needs only the prep files, not the BAMs, which is what makes `keep_bams: false` safe: with it, prep waits on a per-sample strandedness check instead of the cohort-wide one, so each BAM can be used and deleted before the next is made, and job priorities order sort, index, QC and prep ahead of new alignments. The trade-off: a prep-time flag change then means re-aligning the grouped samples, pass 2 only, since the pass-1 junctions are kept.

## Dataset properties have no defaults

`strandedness` and `rmats_read_length` must be set per run. A new cohort must never inherit another's measurements, and both are measured, not read from metadata: RSeQC for strandedness, `tools/run_preflight.py` for read length. `star_sjdb_overhang` lives with the reference, since the index is built for it.

## Alternatively spliced, defined once

An event has no "alternatively spliced" status in rMATS's output; the convention in cohort studies is sample-based. A sample is quantifiable for an event at `IJC + SJC >= min_junction_reads`; an event is alternatively spliced when at least `as_min_sample_frac` of the grouped samples are quantifiable and the mean PSI over them lies within `[as_min_psi, as_max_psi]`. PSI is recomputed from the counts and the effective form lengths, which is rMATS's own definition before rounding. The defaults (10 reads, 50%, 0.05 to 0.95) follow the rMATS developers' cohort papers and MAJIQ's quantifiability default; `tools/as_sweep.py` shows how the count moves with the fraction.
