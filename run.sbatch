#!/bin/bash
# Pipeline head job. Submit with:  RUN=<dataset> REF=<reference> tools/submit.sh [target ...]
#SBATCH --job-name=smk
#SBATCH --output=logs/smk_%j.out
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=7-00:00:00

set -euo pipefail
source config/site.sh

if [ -n "${SITE_MODULES:-}" ]; then module load $SITE_MODULES; fi
if [ -n "${SITE_CONDA_ENV:-}" ]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$SITE_CONDA_ENV"
fi
source .venv/bin/activate

names() { ls "config/$1"/*.yaml 2>/dev/null | xargs -n1 basename 2>/dev/null | sed 's/\.yaml$//' | tr '\n' ' '; }
if [ -z "${RUN:-}" ] || [ -z "${REF:-}" ]; then
    echo "set both:  RUN=<dataset> REF=<reference> tools/submit.sh" >&2
    echo "  datasets:    $(names runs)" >&2
    echo "  references:  $(names refs)" >&2
    exit 1
fi
for f in "config/refs/${REF}.yaml" "config/runs/${RUN}.yaml"; do
    [ -f "$f" ] || { echo "no such config layer: $f" >&2; exit 1; }
done
RESULTS_DIR="${RESULTS_DIR:-results/${RUN}_${REF}}"

# results_dir is named after RUN and REF, so a dataset layer must not override a reference key.
_clash=$( { grep -hoE '^(genome_fasta|gtf|annotation_bed12|star_index|star_sjdb_overhang|mito_contig|results_dir):' \
    "config/runs/${RUN}.yaml" 2>/dev/null || true; } | tr -d ':' | tr '\n' ' ')
if [ -n "$_clash" ]; then
    echo "config/runs/${RUN}.yaml sets reference key(s): ${_clash} --- move them to config/refs/" >&2
    exit 1
fi

apptainer_args=()
if [ -n "${SITE_BIND:-}" ]; then apptainer_args=(--apptainer-args "-B ${SITE_BIND}"); fi

# Targets go first: --configfile, --config and --default-resources are variadic.
snakemake "$@" -s workflow/Snakefile \
    --configfile config/config.yaml "config/refs/${REF}.yaml" "config/runs/${RUN}.yaml" \
    --config "results_dir=${RESULTS_DIR}" \
    --executor slurm --jobs "${SITE_JOBS:-30}" \
    --software-deployment-method apptainer "${apptainer_args[@]}" \
    --default-resources "slurm_account=${SITE_ACCOUNT}" "cpus_held=threads" \
    --resources "cpus_held=${SITE_CPUS:-50}"
