#!/usr/bin/env bash
# Submit the head job with the site's account and partition:
#   RUN=<dataset> REF=<reference> tools/submit.sh [target ...] [snakemake flags]
set -euo pipefail
cd "$(dirname "$0")/.."
[ -f config/site.sh ] || { echo "config/site.sh is missing: copy config/site.example.sh and fill it in" >&2; exit 1; }
source config/site.sh
mkdir -p logs
exec sbatch --account="${SITE_ACCOUNT}" ${SITE_PARTITION:+--partition="${SITE_PARTITION}"} run.sbatch "$@"
