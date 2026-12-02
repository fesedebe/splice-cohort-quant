# QC: FastQC/seqkit/MultiQC on the FASTQs; RSeQC strandedness and poly(A) gates on the BAMs.

from splice_cohort_quant.preflight import PreflightError, inventory
from splice_cohort_quant.rmats import group_order
from splice_cohort_quant.samplesheet import read_samplesheet

QC = f"{RESULTS}/qc"

_QC_SHEET = read_samplesheet(config["samplesheet"], design=DESIGN, timepoints=TIMEPOINTS_CALLED)
_inv = inventory(config["fastq_dir"], _QC_SHEET)
if not _inv.ok:
    raise PreflightError(f"inventory of {config['fastq_dir']} is not clean:\n{_inv}")
RUNS = sorted(_inv.paired)
if BAM_DIR:
    # Rows not called here were QC'd by the run that aligned them.
    _ids = {i for g in group_order(_QC_SHEET, DESIGN, TIMEPOINTS_CALLED).values() for i in g}
    _called = set(_QC_SHEET.loc[_QC_SHEET["sample_id"].astype(str).isin(_ids), "srr_run"].astype(str))
    RUNS = [r for r in RUNS if r in _called]


localrules:
    multiqc_names,


rule fastqc:
    input:
        r1=lambda w: _inv.paired[w.run]["_1"],
        r2=lambda w: _inv.paired[w.run]["_2"],
    output:
        zip1=f"{QC}/fastqc/{{run}}_1_fastqc.zip",
        zip2=f"{QC}/fastqc/{{run}}_2_fastqc.zip",
        html1=f"{QC}/fastqc/{{run}}_1_fastqc.html",
        html2=f"{QC}/fastqc/{{run}}_2_fastqc.html",
    params:
        outdir=f"{QC}/fastqc",
    log:
        f"{LOGS}/qc/fastqc/{{run}}.log",
    threads: 2  # one per file
    resources:
        mem_mb=8000,
        runtime=30,
    container:
        "docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    shell:
        "fastqc -o {params.outdir} -t {threads} --quiet {input.r1} {input.r2} &> {log}"


rule seqkit_stats:
    input:
        r1=lambda w: _inv.paired[w.run]["_1"],
        r2=lambda w: _inv.paired[w.run]["_2"],
    output:
        f"{QC}/seqkit/{{run}}.tsv",
    log:
        f"{LOGS}/qc/seqkit/{{run}}.log",
    resources:
        mem_mb=2000,
        runtime=15,
    container:
        "docker://quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0"
    shell:
        "seqkit stats -a -T {input.r1} {input.r2} > {output} 2> {log}"


# MultiQC displays sample_id; file names stay as on disk.
rule multiqc_names:
    input:
        config["samplesheet"],
    output:
        f"{QC}/sample_names.tsv",
    run:
        sample_id = read_samplesheet(input[0], design=DESIGN, timepoints=TIMEPOINTS_CALLED).set_index("srr_run")["sample_id"].to_dict()
        with open(output[0], "w") as fh:
            for run in RUNS:
                for mate in ("1", "2"):
                    fh.write(f"{run}_{mate}\t{sample_id[run]}_R{mate}\n")


rule rseqc_infer_experiment:
    input:
        bam=f"{ALIGN_DIR}/{{run}}.bam",
        bai=f"{ALIGN_DIR}/{{run}}.bam.bai",
        bed=config["annotation_bed12"],
    output:
        f"{QC}/rseqc/{{run}}.infer_experiment.txt",
    priority: 30
    log:
        f"{LOGS}/qc/rseqc/{{run}}.log",
    resources:
        mem_mb=8000,
        runtime=30,
    shell:
        "infer_experiment.py -i {input.bam} -r {input.bed} > {output} 2> {log}"


# Gate: every sample's RSeQC call must match config `strandedness`, or the run stops before
# any rMATS prep (a wrong --libType biases every PSI silently).
rule strandedness:
    input:
        expand(f"{QC}/rseqc/{{run}}.infer_experiment.txt", run=RUNS),
    output:
        f"{QC}/strandedness.tsv",
    params:
        runs=RUNS,
        expected=config["strandedness"],
        strict=config["qc_strict"],
    log:
        f"{LOGS}/qc/strandedness.log",
    script:
        "../scripts/strandedness_summary.py"


# Same gate per sample, used by prep under keep_bams: false so a prep waits only on its own BAM.
rule strandedness_sample:
    input:
        f"{QC}/rseqc/{{run}}.infer_experiment.txt",
    output:
        f"{QC}/rseqc/{{run}}.strandedness.tsv",
    params:
        runs=lambda w: [w.run],
        expected=config["strandedness"],
        strict=config["qc_strict"],
    log:
        f"{LOGS}/qc/strandedness/{{run}}.log",
    priority: 30
    script:
        "../scripts/strandedness_summary.py"


rule rseqc_read_distribution:
    input:
        bam=f"{ALIGN_DIR}/{{run}}.bam",
        bai=f"{ALIGN_DIR}/{{run}}.bam.bai",
        bed=config["annotation_bed12"],
    output:
        f"{QC}/rseqc/{{run}}.read_distribution.txt",
    priority: 30
    log:
        f"{LOGS}/qc/read_distribution/{{run}}.log",
    resources:
        mem_mb=8000,
        runtime=30,
    shell:
        "read_distribution.py -i {input.bam} -r {input.bed} > {output} 2> {log}"


# Gate: intronic fraction must stay under qc_max_intronic_frac when expect_polyA.
rule polya_gate:
    input:
        expand(f"{QC}/rseqc/{{run}}.read_distribution.txt", run=RUNS),
    output:
        table=f"{QC}/read_distribution.tsv",
    params:
        runs=RUNS,
        max_intronic_frac=config["qc_max_intronic_frac"],
        expect_polya=config["expect_polyA"],
        strict=config["qc_strict"],
    log:
        f"{LOGS}/qc/polya_gate.log",
    resources:
        mem_mb=4000,
        runtime=15,
    script:
        "../scripts/polya_gate.py"


rule multiqc:
    input:
        names=f"{QC}/sample_names.tsv",
        fastqc=expand(f"{QC}/fastqc/{{run}}_{{mate}}_fastqc.zip", run=RUNS, mate=(1, 2)),
        seqkit=expand(f"{QC}/seqkit/{{run}}.tsv", run=RUNS),
    output:
        f"{QC}/multiqc_report.html",
    params:
        indir=QC,
    log:
        f"{LOGS}/qc/multiqc.log",
    resources:
        mem_mb=4000,
        runtime=15,
    shell:
        "multiqc {params.indir} -o {params.indir}"
        " --replace-names {input.names} -f --quiet &> {log}"
