## Configuration

Three layers, stacked in this order, later winning:

- `config/config.yaml`: defaults for any dataset (alignment, rMATS flags, the alternatively-spliced rule, QC gates). No paths.
- `config/refs/<REF>.yaml`, from `config/ref.example.yaml`: one reference: `genome_fasta`, `gtf`, `annotation_bed12`, `star_index`, `star_sjdb_overhang`, `mito_contig`. The overhang lives here because the index is built for it; a dataset with longer reads needs a new reference layer, not a changed number.
- `config/runs/<RUN>.yaml`, from `config/run.example.yaml`: one dataset: `fastq_dir`, `samplesheet`, `design`, `strandedness`, `rmats_read_length`, and when needed `keep_bams`, `bam_dir`, `rmats_timepoints`, `rmats_fixed_event_set`. A reference key here is refused, since `results/<RUN>_<REF>/` is named after both layers.

`run.sbatch` stacks them from `RUN` and `REF`. Every key is described in `workflow/schemas/config.schema.yaml`. Cluster settings (account, partition, modules, bind path, CPU cap) go in `config/site.sh`, from `config/site.example.sh`, read by `tools/submit.sh` and `run.sbatch`. Per-rule resources are defaults; override them per run with Snakemake's `--set-resources`.

### Samplesheet

A TSV with one row per sequenced sample. Required columns:

| column | meaning |
|---|---|
| `sample_id` | unique sample name |
| `patient` | subject; under `design: paired` each tumour patient has exactly one `Dx` and one `Rel` |
| `timepoint` | `Dx`, `Rel`, `Residual`, `Remission`, `Unknown`, `NonDisease`, `NBM`, `Normal` |
| `tissue` | `BM`, `PB`, `PB_apheresis`, or empty |
| `srr_run` | the FASTQ stem on disk: `<srr_run>_1.fastq.gz` / `_2.fastq.gz` |

Every row is QC'd and aligned. rMATS groups only the `Dx`/`Rel` rows (paired, unpaired) or the `rmats_timepoints` rows (single); the other timepoints are aligned, never called. Controls (`NBM`, `Normal`) must not share a `patient` with tumour rows. Extra columns are carried through untouched; `as_group_by` can name one to get per-group alternatively-spliced columns.

### Designs

| `design` | rMATS groups | needs |
|---|---|---|
| `paired` | `--b1` Dx, `--b2` Rel, same patient at the same position | one Dx and one Rel per patient |
| `unpaired` | `--b1` all Dx, `--b2` all Rel | at least one of each |
| `single` | `--b1` the `rmats_timepoints` rows, no `--b2` | at least one such row |

rMATS post runs with `--statoff`: it defines events and counts reads per sample. Statistics are downstream work on `call/post/` and `call/group_order.tsv`.
