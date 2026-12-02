"""Gather RSeQC read_distribution reports and assert poly(A). Logic: polya.py. Per-sample
fractions go to the log first, since a failing gate's outputs are deleted."""

from splice_cohort_quant.polya import PolyAError, assert_polya, summarise

reports = {run: path for run, path in zip(snakemake.params.runs, snakemake.input)}  # noqa: F821
df = summarise(reports)
df.to_csv(snakemake.output.table, sep="\t", index=False)  # noqa: F821

try:
    report = assert_polya(
        df,
        max_intronic_frac=snakemake.params.max_intronic_frac,  # noqa: F821
        expect_polya=snakemake.params.expect_polya,  # noqa: F821
        strict=snakemake.params.strict,  # noqa: F821
    )
except PolyAError as exc:
    with open(snakemake.log[0], "w") as fh:  # noqa: F821
        fh.write(f"{exc}\n\nall samples:\n")
        fh.write(df.sort_values("intronic_frac", ascending=False).to_string(index=False))
        fh.write("\n")
    raise

with open(snakemake.log[0], "w") as fh:  # noqa: F821
    fh.write(report + "\n")
