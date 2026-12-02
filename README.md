# splice-cohort-quant

![tests](https://github.com/fesedebe/splice-cohort-quant/actions/workflows/tests.yml/badge.svg)

Snakemake workflow for alternative-splicing quantification in bulk RNA-seq cohorts: QC, STAR two-pass alignment, rMATS-turbo event detection with per-sample junction counts, and a sample-level table of alternatively spliced events. A cohort may be paired (two timepoints per patient), two-group, or a single group. The workflow stops at rMATS post, so any statistical model can be run on its output.

```mermaid
flowchart LR
    A[FASTQs + samplesheet] --> B[QC: FastQC, seqkit, MultiQC]
    A --> C[STAR two-pass]
    C --> D[RSeQC gates: strandedness, poly A]
    D --> E[rMATS-turbo prep per sample, post once]
    E --> F[event set + per-sample counts and PSI]
    F --> G[alternatively spliced events]
```

## Usage

Inputs: paired-end FASTQs, one `<srr_run>_1.fastq.gz` / `_2.fastq.gz` pair per samplesheet row, and a samplesheet TSV with `sample_id`, `patient`, `timepoint`, `tissue`, `srr_run` ([`config/README.md`](config/README.md)).

```bash
uv sync                                                             # Python layer
cp config/site.example.sh config/site.sh                            # your cluster: account, modules, bind path
bash tools/fetch_reference.sh                                       # once per reference, into data/ref/
mkdir -p config/refs && cp config/ref.example.yaml config/refs/<REF>.yaml    # point at the fetched files
uv run python tools/run_preflight.py --fastq-dir <dir> --samplesheet <tsv> --design <design>
mkdir -p config/runs && cp config/run.example.yaml config/runs/<RUN>.yaml    # your dataset
RUN=<RUN> REF=<REF> tools/submit.sh -n                              # dry run
RUN=<RUN> REF=<REF> tools/submit.sh                                 # run; results/<RUN>_<REF>/
```

Each step, what to fill in, and when each script is used: [`docs/usage.md`](docs/usage.md).

## Outputs, under `results/<RUN>_<REF>/`

| folder | contents |
|---|---|
| `qc/` | FastQC, seqkit, MultiQC; RSeQC strandedness and read-distribution tables; both gates |
| `align/` | sorted BAMs and indexes (unless `keep_bams: false`), STAR `ReadsPerGene`, pass-1 junctions |
| `call/` | rMATS `prep/`, `post/` (every event, per-sample counts and PSI), `group_order.tsv` (position to sample), `event_set/` (frozen event definitions for `rmats_fixed_event_set` runs) |
| `as/` | per event type: quantifiable and alternatively-spliced flags per event, plus `summary.tsv` |

Configuration: [`config/README.md`](config/README.md) and `workflow/schemas/config.schema.yaml`. Design decisions: [`docs/design.md`](docs/design.md).

## Software

Tools run in pinned containers (STAR 2.7.11b, samtools 1.21, rMATS-turbo 4.3.0, FastQC 0.12.1, seqkit 2.8.2) through Snakemake's apptainer deployment; RSeQC, MultiQC and the Python layer come from `uv.lock`.

## License

MIT. See `LICENSE`.
