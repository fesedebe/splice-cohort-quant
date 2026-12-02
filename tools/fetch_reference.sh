#!/usr/bin/env bash
# Fetch the hg38 reference and derive the RSeQC BED12.
#
#     bash tools/fetch_reference.sh                    # GENCODE (default)
#     SOURCE=ensembl bash tools/fetch_reference.sh     # Ensembl
#
# env: SOURCE, GENCODE_RELEASE, ENSEMBL_RELEASE, REF_DIR, CHROM
#
# Idempotent. Whole genome by default. Set CHROM for a one-chromosome test reference:
# chr19 under GENCODE, 19 under Ensembl, since Ensembl carries no "chr" prefix.
#
# FASTA and GTF always come from the SAME source, so the chromosome sets match by
# construction. Mixing a UCSC FASTA with a GENCODE GTF is how you get "chr19" against "19":
# STAR builds fine, aligns fine, and reports zero junctions. The verification at the end is
# the point of this script.

set -euo pipefail

SOURCE="${SOURCE:-gencode}"
GENCODE_RELEASE="${GENCODE_RELEASE:-49}"
ENSEMBL_RELEASE="${ENSEMBL_RELEASE:-115}"
REF_DIR="${REF_DIR:-data/ref}"
CHROM="${CHROM:-all}"

# Paths must match whatever config/config.yaml (or the run overlay) points at.
case "$SOURCE" in
  gencode)
    # Top level of the release, NOT GRCh37_mapping/ --- those are the lift37 backmaps.
    BASE="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE_RELEASE}"
    FASTA_URL="${BASE}/GRCh38.primary_assembly.genome.fa.gz"
    GTF_URL="${BASE}/gencode.v${GENCODE_RELEASE}.annotation.gtf.gz"
    FASTA_STEM="GRCh38.primary_assembly.genome"
    GTF_STEM="gencode.v${GENCODE_RELEASE}.annotation"
    ;;
  ensembl)
    BASE="https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}"
    FASTA_URL="${BASE}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
    GTF_URL="${BASE}/gtf/homo_sapiens/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf.gz"
    FASTA_STEM="Homo_sapiens.GRCh38.dna.primary_assembly"
    GTF_STEM="Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}"
    ;;
  *)
    printf '\nERROR: SOURCE must be gencode or ensembl, got %s\n' "$SOURCE" >&2; exit 1
    ;;
esac

if [[ "$CHROM" == "all" ]]; then
  FASTA_OUT="${REF_DIR}/${FASTA_STEM}.fa"
  GTF_OUT="${REF_DIR}/${GTF_STEM}.gtf"
else
  FASTA_OUT="${REF_DIR}/${FASTA_STEM}.${CHROM}.fa"
  GTF_OUT="${REF_DIR}/${GTF_STEM}.${CHROM}.gtf"
fi
BED_OUT="${GTF_OUT%.gtf}.bed12"

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf '\nERROR: %s\n' "$*" >&2; exit 1; }

have() { [[ -s "$1" ]]; }

fetch() {
  local url="$1" dest="$2"
  if have "$dest"; then
    printf '    have %s (skipping download)\n' "$dest"
    return
  fi
  printf '    downloading %s\n' "$url"
  if command -v curl >/dev/null 2>&1; then
    curl -fSL --retry 3 -o "${dest}.part" "$url" || die "download failed: $url"
  elif command -v wget >/dev/null 2>&1; then
    wget -q --tries=3 -O "${dest}.part" "$url" || die "download failed: $url"
  else
    die "neither curl nor wget is available"
  fi
  # .part then rename, so an interrupted run cannot leave a truncated file that the
  # next run "skips".
  mv "${dest}.part" "$dest"
}

# Keep only records whose sequence name is $CHROM. Header lines pass through.
subset_fasta() { awk -v c="$CHROM" '/^>/ {k = ($0 ~ "^>"c"([[:space:]]|$)")} k'; }

mkdir -p "$REF_DIR"

if [[ "$SOURCE" == "gencode" ]]; then REL="GENCODE v${GENCODE_RELEASE}"; else REL="Ensembl ${ENSEMBL_RELEASE}"; fi
say "Reference: GRCh38 ${CHROM}, ${REL} -> ${REF_DIR}/"

# --- genome FASTA ---------------------------------------------------------------------
say "1/4  Genome FASTA"
if have "$FASTA_OUT"; then
  printf '    have %s (skipping)\n' "$FASTA_OUT"
else
  FA_GZ="${REF_DIR}/$(basename "$FASTA_URL")"
  fetch "$FASTA_URL" "$FA_GZ"
  printf '    decompressing -> %s\n' "$FASTA_OUT"
  if [[ "$CHROM" == "all" ]]; then
    gunzip -c "$FA_GZ" > "${FASTA_OUT}.part"
  else
    gunzip -c "$FA_GZ" | subset_fasta > "${FASTA_OUT}.part"
  fi
  mv "${FASTA_OUT}.part" "$FASTA_OUT"
fi

# --- annotation GTF -------------------------------------------------------------------
say "2/4  Annotation GTF"
if have "$GTF_OUT"; then
  printf '    have %s (skipping)\n' "$GTF_OUT"
else
  GTF_GZ="${REF_DIR}/$(basename "$GTF_URL")"
  fetch "$GTF_URL" "$GTF_GZ"
  if [[ "$CHROM" == "all" ]]; then
    printf '    decompressing -> %s\n' "$GTF_OUT"
    gunzip -c "$GTF_GZ" > "${GTF_OUT}.part"
  else
    printf '    subsetting to %s -> %s\n' "$CHROM" "$GTF_OUT"
    gunzip -c "$GTF_GZ" | awk -v c="$CHROM" '/^#/ || $1 == c' > "${GTF_OUT}.part"
  fi
  mv "${GTF_OUT}.part" "$GTF_OUT"
fi

# --- BED12 for RSeQC ------------------------------------------------------------------
# infer_experiment.py (strandedness) and read_distribution.py (intronic fraction) both
# require BED12 and neither accepts a GTF. Derived from the same GTF as above so QC and rMATS
# cannot disagree about the annotation.
say "3/4  BED12 (RSeQC)"
if have "$BED_OUT"; then
  printf '    have %s (skipping)\n' "$BED_OUT"
elif command -v gtfToGenePred >/dev/null 2>&1 && command -v genePredToBed >/dev/null 2>&1; then
  gtfToGenePred -genePredExt "$GTF_OUT" "${BED_OUT}.gp"
  genePredToBed "${BED_OUT}.gp" "${BED_OUT}.part"
  rm -f "${BED_OUT}.gp"
  mv "${BED_OUT}.part" "$BED_OUT"
  printf '    wrote %s\n' "$BED_OUT"
else
  printf '    SKIPPED --- gtfToGenePred/genePredToBed not on PATH (UCSC utilities).\n'
  printf '    RSeQC needs %s; install them and re-run.\n' "$BED_OUT"
fi

# --- verification ---------------------------------------------------------------------
say "4/4  Verifying"

# `|| true` is required: with `set -o pipefail` a non-matching grep aborts the script
# before die() runs, giving exit 1 with no message. Do not "clean up".
fasta_seqs=$( { grep '^>' "$FASTA_OUT" || true; } | sed 's/^>//; s/[[:space:]].*//' | sort -u)
[[ -n "$fasta_seqs" ]] || die "$FASTA_OUT has no FASTA header --- download is corrupt or truncated"
printf '    FASTA sequences     : %s\n' "$(printf '%s\n' "$fasta_seqs" | grep -c .)"

gtf_seqs=$(awk '!/^#/ {print $1}' "$GTF_OUT" | sort -u)
printf '    GTF sequences       : %s\n' "$(printf '%s\n' "$gtf_seqs" | grep -c .)"

# Every annotated sequence must exist in the FASTA. Not equality: the assembly carries
# scaffolds GENCODE does not annotate.
orphans=$(comm -23 <(printf '%s\n' "$gtf_seqs") <(printf '%s\n' "$fasta_seqs"))
if [[ -n "$orphans" ]]; then
  die "GTF references sequences absent from the FASTA: $(printf '%s' "$orphans" | tr '\n' ' ')
       Every downstream tool will succeed and find nothing. Do not proceed."
fi

genes=$(awk -F'\t' '!/^#/ && $3 == "gene"' "$GTF_OUT" | wc -l | tr -d ' ')
[[ "$genes" -gt 0 ]] || die "GTF has no gene records --- download or subsetting failed"
printf '    genes annotated     : %s\n' "$genes"

bases=$( { grep -v '^>' "$FASTA_OUT" || true; } | tr -d '\n' | wc -c | tr -d ' ')
[[ "$bases" -gt 0 ]] || die "$FASTA_OUT contains no sequence --- download is corrupt or truncated"
printf '    sequence length     : %s bp\n' "$bases"

# chrM under GENCODE, MT under Ensembl.
MITO=$(printf '%s\n' "$fasta_seqs" | grep -ix -m1 -e 'chrM' -e 'MT' || true)
[[ -n "$MITO" ]] || printf '    WARNING: no chrM or MT contig found; set mito_contig empty\n'
printf '    mitochondrion       : %s\n' "${MITO:-<none>}"

have "$BED_OUT" || die "BED12 was not built: $BED_OUT
       RSeQC requires it. Install the UCSC utilities (gtfToGenePred, genePredToBed)
       and re-run --- the downloads above are kept and will not be refetched."

say "OK --- reference ready"
cat <<EOF
    ${FASTA_OUT}
    ${GTF_OUT}
    ${BED_OUT}

  These belong in config/refs/<REF>.yaml, with star_index:

    genome_fasta: "${FASTA_OUT}"
    gtf: "${GTF_OUT}"
    annotation_bed12: "${BED_OUT}"
    star_index: "${REF_DIR}/star_index_<REF>"
    mito_contig: "${MITO}"

  config/runs/<RUN>.yaml holds the dataset's keys and no reference path. results_dir is derived
  from RUN and REF by run.sbatch, so two references never share an output tree.

  Not built here:
    * star_index --- built by the workflow; whole genome needs ~32 GB RAM and about an hour; for a single
      chromosome pass --genomeSAindexNbases 11, since the default of 14 is sized for whole
      genomes and gives a poor index with only a warning, not an error.
EOF
