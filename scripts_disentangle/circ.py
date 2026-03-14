import subprocess
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from Bio import SeqIO
import os

# --- KONFIGURASI FILE ---
fasta_file = "sus_c3melmt.fasta"
ref_file = "c2_momordica.fasta"  # File referensi
output_fasta = "susc3mel_circularized.fasta"

out_self_blast = "self_blast.tsv"
out_ref_blast = "ref_blast.tsv"
dotplot_file = "mitogenome_synteny_plot.png"

# Kolom standar format tabular BLAST
columns = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
           "qstart", "qend", "sstart", "send", "evalue", "bitscore"]

# 1. Membaca sekuens draft dan referensi
record_draft = SeqIO.read(fasta_file, "fasta")
seq_len = len(record_draft.seq)

record_ref = SeqIO.read(ref_file, "fasta")
ref_len = len(record_ref.seq)

print(f"[*] Panjang draft asli: {seq_len} bp")
print(f"[*] Panjang referensi (c2): {ref_len} bp")

# ==========================================
# PROSES 1: SELF-BLAST & SIRKULARISASI
# ==========================================
print("\n[*] 1. Menjalankan self-BLAST untuk sirkularisasi...")
subprocess.run([
    "blastn", "-query", fasta_file, "-subject", fasta_file,
    "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
    "-out", out_self_blast
], check=True)

df_self = pd.read_csv(out_self_blast, sep="\t", names=columns)

print("[*] Mencari overlap di kedua ujung...")
overlap_hits = df_self[(df_self['qstart'] < 15000) & (df_self['sstart'] > seq_len - 15000) & (df_self['length'] > 500)]

if not overlap_hits.empty:
    best_hit = overlap_hits.sort_values(by=['length', 'pident'], ascending=False).iloc[0]
    overlap_len = best_hit['length']
    print(f"[+] Ditemukan overlap terminal: {overlap_len} bp (Identitas {best_hit['pident']}%).")
    
    # Trim sekuens
    trim_pos = int(best_hit['sstart']) - 1 
    circular_seq = record_draft[:trim_pos]
    circular_seq.id = f"{record_draft.id}_circularized"
    circular_seq.description = f"Circularized at {trim_pos} bp"
    
    SeqIO.write(circular_seq, output_fasta, "fasta")
    circ_len = len(circular_seq.seq)
    print(f"[+] Sirkularisasi berhasil! Tersimpan di: {output_fasta} (Panjang: {circ_len} bp)")
else:
    print("[-] Tidak ditemukan overlap terminal yang signifikan. Menggunakan sekuens asli untuk tahap selanjutnya.")
    SeqIO.write(record_draft, output_fasta, "fasta")
    circ_len = seq_len

# ==========================================
# PROSES 2: BLAST DRAFT SIRKULAR VS REFERENSI
# ==========================================
print("\n[*] 2. Menjalankan BLAST Draft vs Referensi (c2.fasta)...")
subprocess.run([
    "blastn", "-query", output_fasta, "-subject", ref_file,
    "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
    "-out", out_ref_blast
], check=True)

df_ref = pd.read_csv(out_ref_blast, sep="\t", names=columns)

# ==========================================
# PROSES 3: MEMBUAT VISUALISASI SINTENI (2 PANEL)
# ==========================================
print("\n[*] 3. Membuat Visualisasi Dotplot & Linear Synteny...")
# Menggunakan layout Atas-Bawah
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 12)) 

# --- PANEL ATAS: Dotplot Ref vs Draft ---
for index, row in df_ref.iterrows():
    if row['length'] > 200: # Filter noise pendek (> 200bp)
        color = 'blue' if row['sstart'] < row['send'] else 'red'
        ax1.plot([row['sstart'], row['send']], [row['qstart'], row['qend']], color=color, linewidth=2)

ax1.set_title("Dotplot: Referensi (c2) vs Draft Sirkular")
ax1.set_xlabel(f"Posisi Referensi ({ref_file})")
ax1.set_ylabel(f"Posisi Draft ({output_fasta})")
ax1.set_xlim(0, ref_len)
ax1.set_ylim(0, circ_len)
ax1.grid(True, linestyle='--', alpha=0.5)

# --- PANEL BAWAH: Linear Synteny (2 Garis) ---
# Menggambar 2 garis utama: Garis Referensi (Y=1) dan Garis Draft (Y=0)
ax2.plot([0, ref_len], [1, 1], color='black', linewidth=5, label='Referensi (c2)')
ax2.plot([0, circ_len], [0, 0], color='gray', linewidth=5, label='Draft Sirkular')

# Menghubungkan blok sinteni di antara dua garis tersebut
for index, row in df_ref.iterrows():
    if row['length'] > 200: # Pita ditarik hanya untuk kecocokan > 200bp
        color = 'blue' if row['sstart'] < row['send'] else 'red'
        # Membentuk pita polygon dari garis referensi ke garis draft
        poly = Polygon([(row['sstart'], 1), (row['send'], 1), 
                        (row['qend'], 0), (row['qstart'], 0)], 
                       color=color, alpha=0.25)
        ax2.add_patch(poly)

ax2.set_title("Linear Synteny Plot: Struktur Mitogenome")
ax2.set_xlim(0, max(ref_len, circ_len))
ax2.set_ylim(-0.5, 1.5)
ax2.set_yticks([0, 1])
ax2.set_yticklabels(['Draft (susc2mel)', 'Referensi (c2)'])
ax2.set_xlabel("Posisi Genom (bp)")
ax2.legend(loc='upper right')

plt.tight_layout()
plt.savefig(dotplot_file, dpi=300)
print(f"[+] Visualisasi berhasil disimpan sebagai {dotplot_file}")
