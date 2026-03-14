import subprocess
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import os
import matplotlib.pyplot as plt

# --- KONFIGURASI FILE ---
gfa_file = "assembly_graph.gfa"
ref_file = "ref3_momordica.fasta"
temp_fasta = "flye_nodes_temp.fasta"
blast_out = "gfa_vs_ref.tsv"
output_fasta = "c2mt_master_circle.fasta"
output_gfa = "c2mt_master_circle.gfa"     # [TAMBAHAN] Output GFA
dotplot_out = "c2mt_synteny_dotplot.png"  # [TAMBAHAN] Output Dotplot
dotplot_blast = "dotplot_temp.tsv"        # [TAMBAHAN] Temp file untuk dotplot

# Kolom standar format tabular BLAST
columns = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
           "qstart", "qend", "sstart", "send", "evalue", "bitscore"]

# ==========================================
# PROSES 1: EKSTRAKSI NODE DARI GFA
# ==========================================
print(f"[*] 1. Membaca file GFA: {gfa_file}...")
nodes = {}
node_tags = {} # [TAMBAHAN] Menyimpan informasi tambahan seperti depth (dp:i:)

with open(gfa_file, "r") as f:
    for line in f:
        # Flye GFA menyimpan sekuens di baris yang berawalan 'S'
        if line.startswith("S"):
            parts = line.strip().split("\t")
            node_id = parts[1]
            sequence = parts[2]
            # Abaikan node kosong (biasanya ditandai '*')
            if sequence != "*":
                nodes[node_id] = sequence
                # Simpan sisa kolom (termasuk informasi depth)
                node_tags[node_id] = "\t".join(parts[3:]) if len(parts) > 3 else ""

print(f"[+] Ditemukan {len(nodes)} segment/node berisi sekuens.")

# Simpan ke FASTA sementara agar bisa di-BLAST
with open(temp_fasta, "w") as f:
    for node_id, seq in nodes.items():
        f.write(f">{node_id}\n{seq}\n")

# ==========================================
# PROSES 2: BLAST NODE VS REFERENSI
# ==========================================
print("\n[*] 2. Menjalankan BLAST (Node vs Referensi)...")
subprocess.run([
    "blastn", "-query", temp_fasta, "-subject", ref_file,
    "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
    "-out", blast_out
], check=True)

df = pd.read_csv(blast_out, sep="\t", names=columns)

# ==========================================
# PROSES 3: MENGURUTKAN DAN MENYUSUN MASTER CIRCLE (REVISI ALIGNMENT COVERAGE)
# ==========================================
print("\n[*] 3. Memproses hasil BLAST dengan filter Alignment Coverage...")

# Tentukan posisi awal di referensi untuk patokan pengurutan
df['ref_start'] = df[['sstart', 'send']].min(axis=1)

# Urutkan berdasarkan bitscore tertinggi
df_sorted_quality = df.sort_values(by='bitscore', ascending=False)

valid_hits = []
used_nodes = {}

for index, row in df_sorted_quality.iterrows():
    node_id = row['qseqid']
    
    if node_id in nodes:
        node_len = len(nodes[node_id])
        count = used_nodes.get(node_id, 0)
        
        # HITUNG ALIGNMENT COVERAGE: 
        # Berapa rasio panjang yang cocok di BLAST dibandingkan panjang asli contig?
        align_ratio = row['length'] / node_len
        
        # ATURAN BIOLOGI:
        # Jika > 20kb (single-copy) max 1x. Jika <= 20kb (repeats) max 2x.
        max_use = 1 if node_len > 20000 else 2
        
        # FILTER: 
        # 1. Pastikan alignment > 1000 bp
        # 2. Pastikan minimal 15% (0.15) dari node tersebut benar-benar align dengan referensi
        if count < max_use and row['length'] > 1000 and align_ratio > 0.15: 
            valid_hits.append(row)
            used_nodes[node_id] = count + 1
        elif count < max_use:
            # Opsional: Tampilkan node yang ditolak agar kita tahu alasannya
            print(f"    [!] Mengabaikan {node_id} - Rasio align terlalu rendah ({align_ratio:.2f})")



# [TAMBAHAN PENGECEKAN]
if len(valid_hits) == 0:
    print("\n[X] GAGAL: Tidak ada satupun contig yang lolos filter ketat.")
    print("    Kesimpulan: Referensi c3 terlalu jauh secara evolusi dari sampel d1!")
    exit() # Menghentikan program dengan aman

valid_df = pd.DataFrame(valid_hits).sort_values(by='ref_start')

master_sequence = ""
scaffold_order = []
path_nodes = [] # [TAMBAHAN] Untuk mempermudah pembuatan link di GFA
path_dirs = []  # [TAMBAHAN] Untuk arah orientasi di link GFA

for index, row in valid_df.iterrows():
    node_id = row['qseqid']
    seq_str = nodes[node_id]
    
    # Cek orientasi
    if row['sstart'] > row['send']:
        seq_obj = Seq(seq_str).reverse_complement()
        direction = "(-)"
        path_dirs.append("-")
    else:
        seq_obj = Seq(seq_str)
        direction = "(+)"
        path_dirs.append("+")
        
    master_sequence += str(seq_obj)
    scaffold_order.append(f"{node_id}{direction}")
    path_nodes.append(node_id)
    print(f"    -> Menyisipkan {node_id} {direction} (Panjang: {len(seq_str)} bp) di referensi {int(row['ref_start'])}")

# ==========================================
# PROSES 4: MENYIMPAN HASIL FASTA
# ==========================================
print(f"\n[*] 4. Menyimpan file FASTA...")
final_record = SeqRecord(
    Seq(master_sequence), 
    id="c2mt_Master_Circle", 
    description=f"Scaffolded from Flye GFA | Path: {' -> '.join(scaffold_order)}"
)
SeqIO.write(final_record, output_fasta, "fasta")
print(f"[+] Genom sirkular tersimpan di: {output_fasta}")
print(f"[+] Panjang Master Circle: {len(master_sequence)} bp")


# ==========================================
# PROSES 5: MENYIMPAN HASIL GFA (SIRKULAR & DEPTH)
# ==========================================
print(f"\n[*] 5. Membuat file GFA Sirkular...")
unique_nodes_used = set(path_nodes)

with open(output_gfa, "w") as f_gfa:
    # Tulis Header GFA
    f_gfa.write("H\tVN:Z:1.0\n")
    
    # Tulis Segments ('S' lines) beserta informasi depth aslinya
    for n_id in unique_nodes_used:
        tags = node_tags.get(n_id, "")
        f_gfa.write(f"S\t{n_id}\t{nodes[n_id]}\t{tags}\n")
        
    # Tulis Links ('L' lines) untuk merangkai jalurnya (termasuk melingkar ke awal)
    for i in range(len(path_nodes)):
        curr_node = path_nodes[i]
        curr_dir = path_dirs[i]
        
        # Gunakan modulus (%) agar node terakhir melingkar (loop) kembali ke node pertama
        next_idx = (i + 1) % len(path_nodes)
        next_node = path_nodes[next_idx]
        next_dir = path_dirs[next_idx]
        
        # Overlap (CIGAR) kita set '*' karena sudah dirangkai
        f_gfa.write(f"L\t{curr_node}\t{curr_dir}\t{next_node}\t{next_dir}\t*\n")

print(f"[+] File GFA tersimpan di: {output_gfa}")


# ==========================================
# PROSES 6: MEMBUAT SYNTENY DOTPLOT
# ==========================================
print(f"\n[*] 6. Membuat Synteny Dotplot...")
subprocess.run([
    "blastn", "-query", output_fasta, "-subject", ref_file,
    "-outfmt", "6 qstart qend sstart send",
    "-out", dotplot_blast
], check=True)

df_dot = pd.read_csv(dotplot_blast, sep="\t", names=["qstart", "qend", "sstart", "send"])

plt.figure(figsize=(8, 8))
for _, row in df_dot.iterrows():
    # Sumbu X = Reference, Sumbu Y = Master Circle
    plt.plot([row['sstart'], row['send']], [row['qstart'], row['qend']], color='blue', linewidth=2)
    
plt.xlabel(f"Reference ({ref_file})")
plt.ylabel(f"Master Circle ({output_fasta})")
plt.title("Synteny Dotplot: Master Circle vs Reference")
plt.grid(True, linestyle='--', alpha=0.6)
plt.tight_layout()

# Simpan dan bersihkan plot
plt.savefig(dotplot_out, dpi=300)
plt.close()

print(f"[+] Dotplot berhasil digambar dan tersimpan di: {dotplot_out}")

# Bersihkan file sementara
for temp_file in [temp_fasta, dotplot_blast, blast_out]:
    if os.path.exists(temp_file):
        os.remove(temp_file)