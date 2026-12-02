# Usage

Steps 1 to 3 are done once per cluster and reference, 4 to 8 once per dataset.

1. **Install** the Python layer: `uv sync`.
2. **Describe the cluster**, once: `cp config/site.example.sh config/site.sh` and fill in account, modules, bind path and CPU cap. `tools/submit.sh` and `run.sbatch` read it.
3. **Fetch a reference**: `bash tools/fetch_reference.sh` (GENCODE; `SOURCE=ensembl` for Ensembl) writes the genome, GTF and BED12 to `data/ref/`. Then `mkdir -p config/refs && cp config/ref.example.yaml config/refs/<REF>.yaml` and point it at those files. The workflow builds the STAR index.
4. **Build the samplesheet**: one row per sequenced sample with `sample_id`, `patient`, `timepoint`, `tissue`, `srr_run` ([`../config/README.md`](../config/README.md)). From a GDC file listing, `tools/build_samplesheet_gdc.py` writes it.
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
