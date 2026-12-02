# Copy to config/site.sh and fill in for your cluster. Sourced by tools/submit.sh and run.sbatch.
SITE_ACCOUNT=my_account                      # sbatch --account
SITE_PARTITION=                              # sbatch --partition; empty for the default
SITE_MODULES="conda apptainer star samtools" # module load ...; empty if tools are on PATH
SITE_CONDA_ENV=qc                            # env from workflow/envs/qc.yaml (fastqc, seqkit); empty to skip
SITE_BIND=/path/to/data                      # extra apptainer bind path (the filesystem holding fastq_dir); empty for none
SITE_CPUS=50                                 # CPUs the pipeline may hold at once, summed over job threads
SITE_JOBS=30                                 # concurrent Snakemake jobs
