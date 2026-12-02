# Per-sample alternatively-spliced calls on the post tables: no pairing, any design.

AS = f"{RESULTS}/as"


rule as_events:
    input:
        table=f"{POST}/{{event}}.MATS.{config['rmats_counting']}.txt",
        order=f"{CALL}/group_order.tsv",
        sheet=config["samplesheet"],
    output:
        f"{AS}/{{event}}.as_events.tsv",
    params:
        min_reads=config["min_junction_reads"],
        min_sample_frac=config["as_min_sample_frac"],
        min_psi=config["as_min_psi"],
        max_psi=config["as_max_psi"],
        group_by=config.get("as_group_by"),
        design=DESIGN,
        timepoints=TIMEPOINTS_CALLED,
    log:
        f"{LOGS}/as/{{event}}.log",
    resources:
        mem_mb=16000,
        runtime=120,
    script:
        "../scripts/as_events.py"


rule as_summary:
    input:
        expand(f"{AS}/{{event}}.as_events.tsv", event=EVENT_TYPES),
    output:
        f"{AS}/summary.tsv",
    params:
        events=EVENT_TYPES,
    log:
        f"{LOGS}/as/summary.log",
    resources:
        mem_mb=8000,
        runtime=15,
    script:
        "../scripts/as_summary.py"
