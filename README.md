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

## Steps

1. **Install** the Python layer: `uv sync`.
2. **Describe the cluster**, once: `cp config/site.example.sh config/site.sh` and fill in account, modules, bind path and CPU cap. `tools/submit.sh` and `run.sbatch` read it.
3. **Fetch a reference**: `bash tools/fetch_reference.sh` (GENCODE; `SOURCE=ensembl` for Ensembl) writes the genome, GTF and BED12 to `data/ref/`. Then `mkdir -p config/refs && cp config/ref.example.yaml config/refs/<REF>.yaml` and point it at those files. The workflow builds the STAR index.
4. **Build the samplesheet**: one row per sequenced sample with `sample_id`, `patient`, `timepoint`, `tissue`, `srr_run` ([`config/README.md`](config/README.md)). From a GDC file listing, `tools/build_samplesheet_gdc.py` writes it.
5. **Measure the dataset**: `uv run python tools/run_preflight.py --fastq-dir <dir> --samplesheet <tsv> --design <design>` checks that every FASTQ pair is present and reports read length and quality encoding.
6. **Describe the dataset**: `mkdir -p config/runs && cp config/run.example.yaml config/runs/<RUN>.yaml`; set `fastq_dir`, `samplesheet`, `design`, `strandedness` (the QC gate asserts it) and the measured `rmats_read_length`.
7. **Dry run**: `RUN=<RUN> REF=<REF> tools/submit.sh -n`.
8. **Run**: `RUN=<RUN> REF=<REF> tools/submit.sh`; `RUN=<RUN> REF=<REF> bash tools/status.sh` shows progress. Results land in `results/<RUN>_<REF>/`.

Without Slurm, call Snakemake directly: `uv run snakemake -s workflow/Snakefile --configfile config/config.yaml config/refs/<REF>.yaml config/runs/<RUN>.yaml --cores <n> --software-deployment-method apptainer`. A toy dataset for dry runs is in `.test/`:

```bash
uv run snakemake -n -s workflow/Snakefile --configfile config/config.yaml .test/config.yaml
```

## Scripts

| script | when |
|---|---|
| `tools/fetch_reference.sh` | once per reference |
| `tools/build_samplesheet_gdc.py` | once per dataset from GDC, optionally joined to a lab's own annotation |
| `tools/run_preflight.py` | once per dataset, before the first run |
| `tools/submit.sh` | every run; wraps `run.sbatch` |
| `tools/status.sh` | during a run |
| `tools/as_sweep.py` | after a run, to see how the alternatively-spliced count moves with `as_min_sample_frac` |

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
