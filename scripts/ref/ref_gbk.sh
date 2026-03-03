#!/bin/bash

# ==============================================================================
# SCRIPT FETCH & MERGE NCBI REFERENCES
# ==============================================================================

# --- TOGGLE ---
MERGE=true
FORMAT=fasta   # fasta atau gbk

# --- CONFIG ---
ACCESSION_IDS="PP816722.1 PP816723.1"   # pisahkan dengan spasi
OUTPUT_DIR="/Users/user/Downloads/02. PROJECTS/Internship_IGF/mt_opt/data/external/ref/so"
MERGED_FILE="$OUTPUT_DIR/ref_so_mito.fasta"
NCBI_URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

mkdir -p "$OUTPUT_DIR"

# --- USAGE ---
usage() {
  echo ""
  echo "Usage: $0 [options]"
  echo ""
  echo "Options:"
  echo "  -m  Merge mode: true or false  (default: $MERGE)"
  echo "      true  = download semua accession, gabung jadi 1 file"
  echo "      false = download masing-masing accession, file terpisah"
  echo "  -f  Format: fasta atau gbk     (default: $FORMAT)"
  echo "  -i  Accession IDs (spasi-separated, dalam tanda kutip)"
  echo "      (default: \"$ACCESSION_IDS\")"
  echo "  -d  Output directory           (default: $OUTPUT_DIR)"
  echo "  -o  Merged output filename     (default: ref_dz_mito.fasta)"
  echo "  -h  Show this help"
  echo ""
  echo "Examples:"
  echo "  $0                                         # merge mode (default)"
  echo "  $0 -m false                                # download terpisah"
  echo "  $0 -f gbk                                  # download format GenBank"
  echo "  $0 -m true -i \"OR839125.1 OR839126.1\"      # custom accessions, merge"
  echo "  $0 -m false -i \"OR839125.1 OR839126.1\"     # custom accessions, terpisah"
  echo ""
  exit 1
}

# --- PARSE ARGS ---
while getopts "m:f:i:d:o:h" opt; do
  case $opt in
    m) MERGE="$OPTARG" ;;
    f) FORMAT="$OPTARG" ;;
    i) ACCESSION_IDS="$OPTARG" ;;
    d) OUTPUT_DIR="$OPTARG"; MERGED_FILE="$OUTPUT_DIR/ref_dz_mito.fasta" ;;
    o) MERGED_FILE="$OUTPUT_DIR/$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

# --- VALIDATE MERGE FLAG ---
if [ "$MERGE" != "true" ] && [ "$MERGE" != "false" ]; then
  echo "Error: -m harus 'true' atau 'false'."
  exit 1
fi

# --- VALIDATE FORMAT & SET PARAMS ---
case "$FORMAT" in
  fasta) RETTYPE="fasta"; RETMODE="text"; EXT="fasta" ;;
  gbk)   RETTYPE="gb";    RETMODE="text"; EXT="gbk"   ;;
  *)
    echo "Error: -f harus 'fasta' atau 'gbk'."
    exit 1
    ;;
esac

# --- HELPER: download 1 accession ---
download_one() {
  local acc="$1"
  local outfile="$2"
  curl -s "${NCBI_URL}?db=nuccore&id=${acc}&rettype=${RETTYPE}&retmode=${RETMODE}" > "$outfile"
  if [ -s "$outfile" ]; then
    local n
    n=$(grep -c "^>" "$outfile")
    echo "  [OK] $acc -> $outfile ($n sekuens)"
    grep "^>" "$outfile" | sed 's/^/       /'
  else
    echo "  [GAGAL] $acc -> file kosong, dihapus."
    rm -f "$outfile"
    return 1
  fi
}

echo ""
echo "=== NCBI Reference Fetch ==="
echo "  Accessions : $ACCESSION_IDS"
echo "  Format     : $FORMAT"
echo "  Mode       : $([ "$MERGE" = "true" ] && echo "Gabung (1 file)" || echo "Terpisah (per accession)")"
echo "  Output dir : $OUTPUT_DIR"
echo "============================"
echo ""

mkdir -p "$OUTPUT_DIR"

# ==============================================================================
if [ "$MERGE" = "true" ]; then
# --- MODE: MERGE - download semua sekaligus jadi 1 file ---

  IDS_CSV=$(echo "$ACCESSION_IDS" | tr ' ' ',')
  echo "Mengunduh dan menggabungkan: $IDS_CSV"
  curl -s "${NCBI_URL}?db=nuccore&id=${IDS_CSV}&rettype=${RETTYPE}&retmode=${RETMODE}" > "$MERGED_FILE"

  if [ -s "$MERGED_FILE" ]; then
    NUM_SEQ=$(grep -c "^>" "$MERGED_FILE")
    echo ""
    echo "Berhasil! File: $MERGED_FILE"
    echo "Jumlah sekuens tergabung: $NUM_SEQ"
    echo ""
    echo "Daftar header:"
    grep "^>" "$MERGED_FILE" | sed 's/^/  /'
  else
    echo "Gagal mengunduh. Periksa koneksi atau accession ID."
    rm -f "$MERGED_FILE"
    exit 1
  fi

else
# --- MODE: SEPARATE - download masing-masing, file terpisah ---

  echo "Mengunduh masing-masing accession secara terpisah..."
  echo ""
  SUCCESS=0
  FAIL=0

  for ACC in $ACCESSION_IDS; do
    OUTFILE="$OUTPUT_DIR/${ACC}.${EXT}"
    download_one "$ACC" "$OUTFILE" && SUCCESS=$((SUCCESS+1)) || FAIL=$((FAIL+1))
  done

  echo ""
  echo "Selesai. Berhasil: $SUCCESS | Gagal: $FAIL"
  echo "File tersimpan di: $OUTPUT_DIR"

fi

echo ""