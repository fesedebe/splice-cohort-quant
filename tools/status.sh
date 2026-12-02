#!/usr/bin/env bash
# Progress per stage, by counting outputs:  RUN=<dataset> REF=<reference> bash tools/status.sh
set -u
cd "$(dirname "$0")/.."
: "${RUN:?set RUN=<dataset>}" "${REF:?set REF=<reference>}"

n() { ls $1 2>/dev/null | wc -l | tr -d ' '; }
mark() { [ -e "$1" ] && echo done || echo "-"; }

cfg() {
    grep -h "^$1:" "config/runs/${RUN}.yaml" "config/refs/${REF}.yaml" config/config.yaml \
        2>/dev/null | head -1 | cut -d: -f2- \
        | sed 's/#.*//; s/^[[:space:]]*//; s/[[:space:]]*$//; s/^"\(.*\)"$/\1/' \
        | grep . || echo "$2"
}

FASTQ_DIR=$(cfg fastq_dir "")
R="${RESULTS_DIR:-results/${RUN}_${REF}}"
RUNS=$(n "$FASTQ_DIR/*_1.fastq.gz")
GROUPED="?"
if [ -s "$R/call/b1.txt" ]; then
    GROUPED=$(cat "$R/call/b1.txt" "$R/call/b2.txt" 2>/dev/null | tr ',' '\n' | grep -c .)
fi

echo "run          ${RUN} + ${REF} -> $R"
echo
echo "stage        progress"
echo "-----        --------"
echo "qc           $(mark "$R/qc/multiqc_report.html") multiqc, $(mark "$R/qc/strandedness.tsv") strandedness gate, $(mark "$R/qc/read_distribution.tsv") poly(A) gate"
echo "align        $(n "$R/align/*.bam") / $RUNS BAMs on disk, $(n "$R/align/*.ReadsPerGene.out.tab") / $RUNS aligned"
echo "prep         $(n "$R/call/prep/*.rmats") / $GROUPED samples"
echo "post         $(mark "$R/call/post/summary.txt")"
echo "event_set    $(mark "$R/call/event_set")"
echo "as           $(n "$R/as/*.as_events.tsv") / 5 tables, $(mark "$R/as/summary.tsv") summary"
echo
echo "head job:    $(squeue -u "${USER:-$(whoami)}" -h -n smk -o '%i %T %M' 2>/dev/null | head -1)"
echo "log:         $(ls -t logs/smk_*.out 2>/dev/null | head -1)"
