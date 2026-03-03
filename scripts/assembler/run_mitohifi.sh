#!/bin/bash

# ─── FIXED PATHS ──────────────────────────────────────────────────────────────
DATA_DIR="/data/6.PANEL_EXPERTS/wikoaw"
REF_FASTA="/data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/mitohifi/ref_baru/PP727017.1.fasta"
REF_GB="/data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/mitohifi/ref_baru/PP727017.1.gb"
SIF="/data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/mitohifi/mitohifi_master.sif"
WORKDIR="/data/6.PANEL_EXPERTS/wikoaw/Nauval/organelle_optimize/mitohifi"

# ─── SAMPLE DEFINITIONS ───────────────────────────────────────────────────────
declare -A SAMPLES=(
  # Raw FASTQ
  ["tbkk1"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/organelle_optimize/raw_fastq/tbkk1mttest_merged_extended_mq_1.fq"
  ["tbbl1"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/organelle_optimize/raw_fastq/tbbl1mttest_merged_extended_mq_1.fq"
  ["stb1"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/organelle_optimize/raw_fastq/stb1mttest_merged_extended_mq_1.fq"
  ["D1raw"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/organelle_optimize/raw_fastq/D1mttest_merged_extended_mq_1.fq"
  # Corrected FASTA
  ["C2"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/OrganelleCycler/resources/C2_rebasecalled_corrected.fasta"
  ["D1"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/OrganelleCycler/resources/D1_rebasecalled_corrected.fasta"
  ["D4"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/OrganelleCycler/resources/D4_rebasecalled_corrected.fasta"
  ["D5_2"]="/data/6.PANEL_EXPERTS/wikoaw/Nauval/OrganelleCycler/resources/D5_2_rebasecalled_corrected.fasta"
)

# ─── DEFAULTS ─────────────────────────────────────────────────────────────────
CPU=20
ORGANISM="plant"
GENETIC_CODE=1

# ─── USAGE ────────────────────────────────────────────────────────────────────
usage() {
  echo ""
  echo "Usage: $0 -s <sample_key> [options]"
  echo ""
  echo "Options:"
  echo "  -s  Sample key (required). Available keys:"
  for key in "${!SAMPLES[@]}"; do
    printf "        %-10s  %s\n" "$key" "${SAMPLES[$key]}"
  done | sort
  echo "  -c  CPU count              (default: $CPU)"
  echo "  -a  Organism type          (default: $ORGANISM)"
  echo "  -o  Genetic code           (default: $GENETIC_CODE)"
  echo "  -w  Workdir override       (default: $WORKDIR)"
  echo "  -d  Output subdir override (default: results_<sample_key>)"
  echo "  -h  Show this help"
  echo ""
  echo "Examples:"
  echo "  $0 -s D1"
  echo "  $0 -s tbkk1 -c 32"
  echo "  $0 -s C2 -a plant -o 1"
  echo ""
  exit 1
}

# ─── PARSE ARGS ───────────────────────────────────────────────────────────────
SAMPLE_KEY=""
OUTPUT_OVERRIDE=""
WORKDIR_OVERRIDE=""

while getopts "s:c:a:o:w:d:h" opt; do
  case $opt in
    s) SAMPLE_KEY="$OPTARG" ;;
    c) CPU="$OPTARG" ;;
    a) ORGANISM="$OPTARG" ;;
    o) GENETIC_CODE="$OPTARG" ;;
    w) WORKDIR_OVERRIDE="$OPTARG" ;;
    d) OUTPUT_OVERRIDE="$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

# ─── VALIDATE ─────────────────────────────────────────────────────────────────
if [[ -z "$SAMPLE_KEY" ]]; then
  echo "❌ Error: Sample key (-s) is required."
  usage
fi

if [[ -z "${SAMPLES[$SAMPLE_KEY]+_}" ]]; then
  echo "❌ Error: Unknown sample key '$SAMPLE_KEY'."
  echo "   Run '$0 -h' to see available keys."
  exit 1
fi

# ─── SET PATHS ────────────────────────────────────────────────────────────────
INPUT="${SAMPLES[$SAMPLE_KEY]}"
WORKDIR="${WORKDIR_OVERRIDE:-$WORKDIR}"
OUTPUT_SUBDIR="${OUTPUT_OVERRIDE:-results_${SAMPLE_KEY}}"
FULL_OUTDIR="${WORKDIR}/${OUTPUT_SUBDIR}"

mkdir -p "$FULL_OUTDIR"

# ─── SUMMARY ──────────────────────────────────────────────────────────────────
echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  MitoHifi Run"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  Sample    : $SAMPLE_KEY"
echo "  Input     : $INPUT"
echo "  Output    : $FULL_OUTDIR"
echo "  Ref FASTA : $REF_FASTA"
echo "  Ref GB    : $REF_GB"
echo "  Organism  : $ORGANISM"
echo "  Gen. code : $GENETIC_CODE"
echo "  CPU       : $CPU"
echo "  SIF       : $SIF"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo ""

# ─── RUN ──────────────────────────────────────────────────────────────────────
singularity exec \
  --cleanenv \
  --bind "$DATA_DIR:$DATA_DIR" \
  --pwd "$FULL_OUTDIR" \
  "$SIF" \
  mitohifi.py \
    -r "$INPUT" \
    -f "$REF_FASTA" \
    -g "$REF_GB" \
    -t "$CPU" \
    -o "$GENETIC_CODE" \
    -a "$ORGANISM" \
    --mitos

# chmod +x run_mitohifi.sh

# # Basic — pilih sample
# ./run_mitohifi.sh -s D1
# ./run_mitohifi.sh -s tbkk1

# # Dengan opsi tambahan
# ./run_mitohifi.sh -s C2 -c 32
# ./run_mitohifi.sh -s D4 -a plant -o 1
# ./run_mitohifi.sh -s D5_2 -d custom_output_subdir

# # Lihat semua pilihan
# ./run_mitohifi.sh -h