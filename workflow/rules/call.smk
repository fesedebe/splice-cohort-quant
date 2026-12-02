# rMATS-turbo: prep per sample (scatter) -> integrity gate -> post once (gather, counting
# only) -> frozen event set. Groups come from `design` (rmats.group_order).

from pathlib import Path

from splice_cohort_quant.events import EVENT_TYPES
from splice_cohort_quant.rmats import (
    bam_paths,
    group_order,
    group_report,
    libtype,
    write_bam_list,
    write_group_order,
)

CALL = f"{RESULTS}/call"
PREP = f"{CALL}/prep"
POST = f"{CALL}/post"

_SHEET = read_samplesheet(config["samplesheet"], design=DESIGN, timepoints=TIMEPOINTS_CALLED)
_ORDER = group_order(_SHEET, DESIGN, TIMEPOINTS_CALLED)
_BAMS = {g: bam_paths(_SHEET, ids, ALIGN_DIR) for g, ids in _ORDER.items() if ids}

# Only grouped runs are prepped: --task inte fails on a prep whose BAM is not in --b1/--b2.
CALLED_RUNS = sorted(Path(b).stem for g in _BAMS for b in _BAMS[g])

_unaligned = [r for r in CALLED_RUNS if r not in RUNS]
if _unaligned:
    raise WorkflowError(
        f"{len(_unaligned)} grouped run(s) are in the samplesheet but not in the FASTQ "
        f"inventory: {', '.join(_unaligned)}"
    )

# Design single has no --b2; the flag is derived from the input so the two cannot disagree.
_B2 = [f"{CALL}/b2.txt"] if "b2" in _BAMS else []


def _b2_flag(wildcards, input):
    return f"--b2 {input.b2[0]}" if input.b2 else ""


_LIBTYPE = libtype(config["strandedness"])
_READ_TYPE = "paired" if config["paired_end"] else "single"
_EXE = config["rmats_exe"]


def _switches(*pairs):
    return [flag for key, flag in pairs if config[key]]


def _valued(*pairs):
    return [f"{flag} {config[key]}" for key, flag in pairs if config[key] is not None]


# Read by prep, post and inte alike: changing any of these re-runs every prep.
_FLAGS = " ".join(
    filter(
        None,
        [
            f"--libType {_LIBTYPE}",
            *_valued(
                ("rmats_read_length", "--readLength"),
                ("rmats_anchor_length", "--anchorLength"),
                ("rmats_mil", "--mil"),
                ("rmats_mel", "--mel"),
            ),
            *_switches(
                ("rmats_variable_read_length", "--variable-read-length"),
                ("rmats_novel_ss", "--novelSS"),
                ("rmats_allow_clipping", "--allow-clipping"),
            ),
            config["rmats_extra"],
        ],
    )
)

_POST_ONLY_FLAGS = " ".join(
    filter(
        None,
        [
            *_valued(("rmats_fixed_event_set", "--fixed-event-set")),
            *_switches(("rmats_statoff", "--statoff")),
        ],
    )
)


localrules:
    rmats_groups,
    event_set,


rule rmats_groups:
    input:
        config["samplesheet"],
    output:
        b1=f"{CALL}/b1.txt",
        b2=_B2,
        order=f"{CALL}/group_order.tsv",
        report=f"{CALL}/group_report.txt",
    run:
        write_bam_list(_BAMS["b1"], output.b1)
        if _B2:
            write_bam_list(_BAMS["b2"], output.b2[0])
        write_group_order(_ORDER, output.order)
        Path(output.report).write_text(group_report(_SHEET, _ORDER))


rule rmats_prep:
    input:
        bam=f"{ALIGN_DIR}/{{run}}.bam",
        bai=f"{ALIGN_DIR}/{{run}}.bam.bai",
        gtf=config["gtf"],
        strand=f"{QC}/strandedness.tsv" if KEEP_BAMS else f"{QC}/rseqc/{{run}}.strandedness.tsv",
    output:
        f"{PREP}/{{run}}.rmats",
    params:
        tmp=f"{CALL}/prep_tmp/{{run}}",
        od=f"{CALL}/prep_od/{{run}}",
        exe=_EXE,
        readtype=_READ_TYPE,
        flags=_FLAGS,
    log:
        f"{LOGS}/call/prep/{{run}}.log",
    priority: 40
    threads: 4
    resources:
        mem_mb=16000,
        runtime=360,
    envmodules:
        config["rmats_module"],
    container:
        "docker://xinglab/rmats:v4.3.0"
    shell:
        # Private --tmp rebuilt each time: prep names its output by timestamp, and a retry
        # would otherwise leave two candidates for the rename.
        "rm -rf {params.tmp} {params.od} && mkdir -p {params.tmp} {params.od}"
        " && echo {input.bam} > {params.tmp}/b1.txt"
        " && {params.exe} --b1 {params.tmp}/b1.txt --gtf {input.gtf} -t {params.readtype}"
        " {params.flags} --nthread {threads}"
        " --od {params.od} --tmp {params.tmp} --task prep &> {log}"
        " && mv {params.tmp}/*_0.rmats {output}"


# Gate: exits nonzero if any BAM lacks a prep, any prep lacks a BAM, or a BAM is prepped twice.
rule rmats_integrity:
    input:
        preps=expand(f"{PREP}/{{run}}.rmats", run=CALLED_RUNS),
        b1=f"{CALL}/b1.txt",
        b2=_B2,
        gtf=config["gtf"],
    output:
        f"{CALL}/integrity.txt",
    params:
        tmp=PREP,
        od=f"{CALL}/integrity_od",
        exe=_EXE,
        readtype=_READ_TYPE,
        flags=_FLAGS,
        b2=_b2_flag,
    log:
        f"{LOGS}/call/integrity.log",
    resources:
        mem_mb=4000,
        runtime=30,
    envmodules:
        config["rmats_module"],
    container:
        "docker://xinglab/rmats:v4.3.0"
    shell:
        "{params.exe} --b1 {input.b1} {params.b2} --gtf {input.gtf}"
        " -t {params.readtype} {params.flags}"
        " --od {params.od} --tmp {params.tmp} --task inte > {output} 2> {log}"


rule rmats_post:
    input:
        integrity=f"{CALL}/integrity.txt",
        preps=expand(f"{PREP}/{{run}}.rmats", run=CALLED_RUNS),
        b1=f"{CALL}/b1.txt",
        b2=_B2,
        order=f"{CALL}/group_order.tsv",
        gtf=config["gtf"],
    output:
        jc=expand(f"{POST}/{{event}}.MATS.JC.txt", event=EVENT_TYPES),
        jcec=expand(f"{POST}/{{event}}.MATS.JCEC.txt", event=EVENT_TYPES),
        summary=f"{POST}/summary.txt",
    params:
        tmp=PREP,
        od=POST,
        exe=_EXE,
        readtype=_READ_TYPE,
        flags=_FLAGS,
        post=_POST_ONLY_FLAGS,
        b2=_b2_flag,
    log:
        f"{LOGS}/call/post.log",
    threads: 8
    resources:
        mem_mb=120000,  # scales with samples x events; override with --set-resources
        runtime=1440,
    envmodules:
        config["rmats_module"],
    container:
        "docker://xinglab/rmats:v4.3.0"
    shell:
        "{params.exe} --b1 {input.b1} {params.b2} --gtf {input.gtf}"
        " -t {params.readtype} {params.flags} {params.post}"
        " --nthread {threads}"
        " --od {params.od} --tmp {params.tmp} --task post &> {log}"


# Frozen event definitions, for --fixed-event-set runs of other sample sets.
rule event_set:
    input:
        summary=f"{POST}/summary.txt",
    output:
        directory(f"{CALL}/event_set"),
    params:
        post=POST,
    shell:
        "mkdir -p {output} && cp {params.post}/fromGTF.*.txt {output}/"
