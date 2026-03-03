#!/bin/bash
set -e

# ==============================================================================
# 0. DEFINISI VARIABEL INPUT & OUTPUT
# ==============================================================================
# File Input & Referensi
LR="/data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq"
REF="/data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/mt/ref_cucumis_mito_combined.fasta" 
OPD="./"

# ==============================================================================
# --- PARAMETER TUNING (SILAKAN UBAH ANGKA DI BAWAH INI) ---
# ==============================================================================
# KONDISI A: Untuk Reads Raksasa (Giant Reads)
LEN_A=5000
ID_A=0.90

# KONDISI B: Untuk Reads Menengah (Medium Reads)
LEN_B=3000
ID_B=0.98
# ==============================================================================

# Membuat penamaan folder otomatis berdasarkan parameter yang digunakan
# Contoh jadinya: result_L5000_id0.70_L1000_id0.85
RUN_NAME="L${LEN_A}_id${ID_A}_L${LEN_B}_id${ID_B}"
OUT_DIR="${OPD}result_${RUN_NAME}"

# Buat direktori output jika belum ada
mkdir -p "$OUT_DIR"

echo "=================================================================="
echo "Folder Output : $OUT_DIR"
echo "Parameter A   : Length >= $LEN_A bp | Identity >= $ID_A"
echo "Parameter B   : Length >= $LEN_B bp | Identity >= $ID_B"
echo "=================================================================="
echo "Langkah 1: Memulai proses pemetaan (Mapping)..."
echo "=================================================================="

# ==============================================================================
# 1. PEMETAAN (MAPPING) DENGAN MINIMAP2
# ==============================================================================
minimap2 -cx map-ont "$REF" "$LR" > "$OUT_DIR/filter.paf" 2>>"$OUT_DIR/error.txt"

echo "Pemetaan selesai. Memulai penyaringan adaptif..."

# ==============================================================================
# 2. FILTER AWK HIBRIDA (ADAPTIVE STRICTNESS)
# ==============================================================================
# Menggunakan flag -v untuk melempar variabel Bash ke dalam AWK
awk -v len_a="$LEN_A" -v id_a="$ID_A" -v len_b="$LEN_B" -v id_b="$ID_B" '{
    # Ambil metrik dasar dari format PAF
    query_name = $1
    match_len = $10
    aln_len = $11
    
    # Hitung persentase identitas
    identity = match_len / aln_len
    
    # KONDISI A: Giant Reads
    if (aln_len >= len_a) {
        if (identity >= id_a) {
            print query_name
        }
    }
    # KONDISI B: Medium Reads
    else if (aln_len >= len_b) {
        if (identity >= id_b) {
            print query_name
        }
    }
}' "$OUT_DIR/filter.paf" > "$OUT_DIR/filter_name"

echo "Penyaringan selesai. Daftar ID reads tersimpan di: $OUT_DIR/filter_name"

# ==============================================================================
# 3. EKSTRAKSI READS MENGGUNAKAN SEQKIT
# ==============================================================================
echo ""
echo "=================================================================="
echo "Langkah 3: Mengekstrak sekuens DNA mitokondria dari file mentah..."
echo "=================================================================="

seqkit grep -f "$OUT_DIR/filter_name" "$LR" > "$OUT_DIR/filtered_mito_reads.fastq"

echo "Ekstraksi berhasil! File siap dirakit."
echo ""
echo "--- Statistik File Hasil Ekstraksi ---"

# Cek ukuran file
ls -lh "$OUT_DIR/filtered_mito_reads.fastq"

# Cek statistik reads (jumlah reads, total bases, N50, dll)
seqkit stat "$OUT_DIR/filtered_mito_reads.fastq"
echo "=================================================================="