"""Gather RSeQC infer_experiment reports and assert the configured strandedness. Logic:
strandedness.py. Every call goes to the log first, since a failing gate's outputs are deleted."""

from splice_cohort_quant.strandedness import StrandednessError, assert_strandedness, summarise

reports = {run: path for run, path in zip(snakemake.params.runs, snakemake.input)}  # noqa: F821
df = summarise(reports)
df.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821

try:
    report = assert_strandedness(
        df,
        snakemake.params.expected,  # noqa: F821
        strict=snakemake.params.strict,  # noqa: F821
    )
except StrandednessError as exc:
    with open(snakemake.log[0], "w") as fh:  # noqa: F821
        fh.write(f"{exc}\n\nall samples:\n")
        fh.write(df.sort_values("dominance", ascending=False).to_string(index=False))
        fh.write("\n")
    raise

with open(snakemake.log[0], "w") as fh:  # noqa: F821
    fh.write(report + "\n")
