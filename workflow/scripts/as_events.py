"""One post table -> per-event AS calls at the configured thresholds. Logic: as_events.py."""

from splice_cohort_quant.as_events import as_table
from splice_cohort_quant.events import EventTableError, load_group_order, load_rmats_table
from splice_cohort_quant.samplesheet import read_samplesheet

p = snakemake.params  # noqa: F821
table = load_rmats_table(snakemake.input.table, snakemake.wildcards.event)  # noqa: F821
order = load_group_order(snakemake.input.order)  # noqa: F821

groups = None
if p.group_by:
    sheet = read_samplesheet(snakemake.input.sheet, design=p.design, timepoints=p.timepoints)  # noqa: F821
    if p.group_by not in sheet.columns:
        raise EventTableError(f"as_group_by {p.group_by!r} is not a samplesheet column")
    called = set(order["b1"]) | set(order.get("b2") or [])
    sub = sheet[sheet["sample_id"].astype(str).isin(called)]
    groups = {
        str(value): sub.loc[sub[p.group_by] == value, "sample_id"].astype(str).tolist()
        for value in sorted(sub[p.group_by].dropna().unique())
    }

out = as_table(
    table,
    order,
    min_reads=p.min_reads,
    min_sample_frac=p.min_sample_frac,
    min_psi=p.min_psi,
    max_psi=p.max_psi,
    groups=groups,
)
out.to_csv(snakemake.output[0], sep="\t")  # noqa: F821
with open(snakemake.log[0], "w") as fh:  # noqa: F821
    fh.write(
        f"{snakemake.wildcards.event}\t{len(out)} events, "  # noqa: F821
        f"{int(out['is_quantifiable'].sum())} quantifiable, {int(out['is_as'].sum())} alternatively spliced "
        f"(>= {p.min_reads} reads in >= {p.min_sample_frac:.0%} of samples, mean PSI {p.min_psi}-{p.max_psi})\n"
    )
