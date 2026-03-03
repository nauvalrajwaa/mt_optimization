#!/bin/bash

# ==============================================================================
# SCRIPT FETCH & MERGE NCBI REFERENCES
# ==============================================================================

# Daftar Accession Number untuk Cucumis melo subsp. agrestis mitochondrion
ACCESSION_IDS="MW854329.1"
OUTPUT_FILE="ref_cucumis_mito_single.gbk"

echo "Memulai unduhan referensi dari NCBI..."
echo "Target Accessions: $ACCESSION_IDS"

# Menggunakan cURL untuk mengakses NCBI E-utilities API
# db=nuccore      -> Database nukleotida
# rettype=fasta   -> Format keluaran FASTA
# retmode=text    -> Mode teks biasa
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACCESSION_IDS}&rettype=gbwithparts&retmode=text" > "$OUTPUT_FILE"

# Validasi hasil unduhan
if [ -s "$OUTPUT_FILE" ]; then
    echo "Unduhan berhasil! File disimpan sebagai: $OUTPUT_FILE"
    
    # Menghitung jumlah sekuens (menghitung simbol '>' di file FASTA)
    NUM_SEQ=$(grep -c "^>" "$OUTPUT_FILE")
    echo "Jumlah kromosom referensi yang tergabung: $NUM_SEQ"
    
    # Menampilkan header dari masing-masing referensi yang terunduh
    echo "Daftar Header:"
    grep "^>" "$OUTPUT_FILE"
else
    echo "Gagal mengunduh referensi. Periksa koneksi internet Anda."
    # Hapus file kosong jika gagal
    rm -f "$OUTPUT_FILE" 
fi
