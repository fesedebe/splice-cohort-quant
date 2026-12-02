# STAR. star_two_pass "cohort": pass-1 junctions pooled across samples and shared by every
# pass 2, so depth alone cannot make a junction appear in one sample only. "none": one pass.

ALIGN = f"{RESULTS}/align"
TWO_PASS = config["star_two_pass"]

# Without this, results/align/{run}.bam also matches unsorted/<run> and samtools_sort recurses.
wildcard_constraints:
    run=r"[^/]+",

if TWO_PASS not in ("cohort", "none"):
    raise WorkflowError(f"star_two_pass must be 'cohort' or 'none', got {TWO_PASS!r}")

_STAR_EXTRA = config["star_extra"]
# Pass 2 only, so pass 1 and its outputs are unaffected; a large cohort's pooled junctions
# can exceed STAR's --limitSjdbInsertNsj.
_STAR_PASS2_EXTRA = " ".join(filter(None, [_STAR_EXTRA, config.get("star_pass2_extra")]))


def _bam(path):
    return path if KEEP_BAMS else temp(path)


rule star_index:
    input:
        fasta=config["genome_fasta"],
        gtf=config["gtf"],
    output:
        directory(config["star_index"]),
    params:
        overhang=config["star_sjdb_overhang"],
    log:
        f"{LOGS}/align/star_index.log",
    threads: 16
    resources:
        mem_mb=64000,
        runtime=180,
    container:
        "docker://quay.io/biocontainers/star:2.7.11b--h43eeafb_1"
    shell:
        "mkdir -p {output} && STAR --runMode genomeGenerate"
        " --runThreadN {threads}"
        " --genomeDir {output}"
        " --genomeFastaFiles {input.fasta}"
        " --sjdbGTFfile {input.gtf}"
        " --sjdbOverhang {params.overhang}"
        " --outFileNamePrefix {output}/ &> {log}"


rule star_pass1:
    input:
        index=config["star_index"],
        r1=lambda w: _inv.paired[w.run]["_1"],
        r2=lambda w: _inv.paired[w.run]["_2"],
    output:
        sj=f"{ALIGN}/pass1/{{run}}.SJ.out.tab",
    params:
        prefix=f"{ALIGN}/pass1/{{run}}.",
        extra=_STAR_EXTRA,
    log:
        f"{LOGS}/align/pass1/{{run}}.log",
    threads: 8
    resources:
        mem_mb=40000,
        runtime=120,
    container:
        "docker://quay.io/biocontainers/star:2.7.11b--h43eeafb_1"
    shell:
        "STAR --runThreadN {threads}"
        " --genomeDir {input.index}"
        " --readFilesIn {input.r1} {input.r2}"
        " --readFilesCommand zcat"
        " --outFileNamePrefix {params.prefix}"
        " --outSAMtype None"
        " {params.extra} &> {log}"


rule star_sj_pool:
    input:
        expand(f"{ALIGN}/pass1/{{run}}.SJ.out.tab", run=RUNS),
    output:
        f"{ALIGN}/pass1/pooled.SJ.tab",
    params:
        mito=config.get("mito_contig") or "",
    log:
        f"{LOGS}/align/star_sj_pool.log",
    shell:
        # Canonical (col 5), novel (col 6: annotated junctions are already in the index),
        # >= 3 uniquely mapping reads (col 7), not mitochondrial.
        "awk -F'\\t' -v mito='{params.mito}'"
        " '$5 > 0 && $6 == 0 && $7 > 2 && $1 != mito' {input}"
        " | cut -f1-4 | sort -u > {output} 2> {log}"


rule star_align:
    input:
        index=config["star_index"],
        r1=lambda w: _inv.paired[w.run]["_1"],
        r2=lambda w: _inv.paired[w.run]["_2"],
        sj=lambda w: [f"{ALIGN}/pass1/pooled.SJ.tab"] if TWO_PASS == "cohort" else [],
    output:
        # Unsorted: STAR's own sorter aborts instead of spilling when RAM runs out.
        bam=temp(f"{ALIGN}/unsorted/{{run}}.bam"),
        counts=f"{ALIGN}/{{run}}.ReadsPerGene.out.tab",
    params:
        prefix=f"{ALIGN}/unsorted/{{run}}.",
        extra=_STAR_PASS2_EXTRA,
        sjdb=lambda w, input: f"--sjdbFileChrStartEnd {input.sj}" if input.sj else "",
    log:
        f"{LOGS}/align/{{run}}.log",
    threads: 8
    resources:
        mem_mb=40000,
        runtime=120,
    container:
        "docker://quay.io/biocontainers/star:2.7.11b--h43eeafb_1"
    shell:
        "STAR --runThreadN {threads}"
        " --genomeDir {input.index}"
        " --readFilesIn {input.r1} {input.r2}"
        " --readFilesCommand zcat"
        " --outFileNamePrefix {params.prefix}"
        " --outSAMtype BAM Unsorted"
        " --quantMode GeneCounts"
        " {params.sjdb} {params.extra} &> {log}"
        " && mv {params.prefix}Aligned.out.bam {output.bam}"
        " && mv {params.prefix}ReadsPerGene.out.tab {output.counts}"


# Priorities 10/20/30/40 (sort, index, QC, prep) so with keep_bams: false a BAM is consumed
# and deleted before the next one is made.
rule samtools_sort:
    input:
        f"{ALIGN}/unsorted/{{run}}.bam",
    output:
        _bam(f"{ALIGN}/{{run}}.bam"),
    params:
        tmp=f"{ALIGN}/unsorted/{{run}}.sorttmp",
    log:
        f"{LOGS}/align/{{run}}.sort.log",
    priority: 10
    threads: 4
    resources:
        mem_mb=32000,  # -m is per thread and samtools overshoots it
        runtime=120,
    container:
        "docker://quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    shell:
        "samtools sort -@ {threads} -m 1G -T {params.tmp} -o {output} {input} &> {log}"


rule bam_index:
    input:
        f"{ALIGN}/{{run}}.bam",
    output:
        _bam(f"{ALIGN}/{{run}}.bam.bai"),
    log:
        f"{LOGS}/align/{{run}}.index.log",
    priority: 20
    threads: 4
    resources:
        mem_mb=4000,
        runtime=30,
    container:
        "docker://quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    shell:
        "samtools index -@ {threads} {input} &> {log}"
