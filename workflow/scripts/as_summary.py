"""Per-type AS tables -> one summary table. Logic: as_events.py."""

import pandas as pd

from splice_cohort_quant.as_events import as_summary

tables = {
    event: pd.read_csv(path, sep="\t", index_col=0, usecols=["event_key", "is_quantifiable", "is_as"])
    for event, path in zip(snakemake.params.events, snakemake.input)  # noqa: F821
}
summary = as_summary(tables)
summary.to_csv(snakemake.output[0], sep="\t")  # noqa: F821
with open(snakemake.log[0], "w") as fh:  # noqa: F821
    fh.write(summary.to_string() + "\n")
