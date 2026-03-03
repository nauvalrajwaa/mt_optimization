#!/bin/bash

export PATH="$HOME/Nauval/tools/PMAT/bin:$PATH"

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
SEQTYPE="HiFi"   # HiFi or ONT
GENOME="500k"
CPU=20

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
  echo "  -t  Seq type: HiFi or ONT  (default: $SEQTYPE)"
  echo "  -g  Genome size            (default: $GENOME)"
  echo "  -c  CPU count              (default: $CPU)"
  echo "  -o  Output dir override    (default: results_<sample_key>)"
  echo "  -h  Show this help"
  echo ""
  echo "Examples:"
  echo "  $0 -s D1"
  echo "  $0 -s tbkk1 -t HiFi -c 32"
  echo "  $0 -s D4 -t ONT -o my_custom_output"
  echo ""
  exit 1
}

# ─── PARSE ARGS ───────────────────────────────────────────────────────────────
SAMPLE_KEY=""
OUTPUT_OVERRIDE=""

while getopts "s:t:g:c:o:h" opt; do
  case $opt in
    s) SAMPLE_KEY="$OPTARG" ;;
    t) SEQTYPE="$OPTARG" ;;
    g) GENOME="$OPTARG" ;;
    c) CPU="$OPTARG" ;;
    o) OUTPUT_OVERRIDE="$OPTARG" ;;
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

if [[ "$SEQTYPE" != "HiFi" && "$SEQTYPE" != "ONT" ]]; then
  echo "❌ Error: Seq type must be 'HiFi' or 'ONT'."
  exit 1
fi

# ─── SET INPUT / OUTPUT ───────────────────────────────────────────────────────
INPUT="${SAMPLES[$SAMPLE_KEY]}"
OUTPUT="${OUTPUT_OVERRIDE:-results_${SAMPLE_KEY}}"

# ─── SUMMARY ──────────────────────────────────────────────────────────────────
echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  PMAT autoMito Run"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  Sample  : $SAMPLE_KEY"
echo "  Input   : $INPUT"
echo "  Output  : $OUTPUT"
echo "  SeqType : $SEQTYPE"
echo "  Genome  : $GENOME"
echo "  CPU     : $CPU"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo ""

# ─── RUN ──────────────────────────────────────────────────────────────────────
PMAT autoMito \
  -i "$INPUT" \
  -o "$OUTPUT" \
  -st "$SEQTYPE" \
  -g "$GENOME" \
  -tp mt \
  -cpu "$CPU"

# chmod +x run_pmat.sh

# # Pilih sample langsung dari command line
# ./run_pmat.sh -s D1
# ./run_pmat.sh -s tbkk1 -t HiFi -c 32
# ./run_pmat.sh -s D4 -t ONT
# ./run_pmat.sh -s C2 -o custom_output_dir

# # Lihat semua pilihan
# ./run_pmat.sh -h