## trial 1 ##
# minimap2 -a -x map-hifi \
#     -k 25 -w 20 -n 5 --max-chain-skip 10 \
#     -B 9 -O 12,32 -E 4,2 --secondary=no \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | samtools view -b -F 4 -q 60 - \
# | samtools fastq - > barcode05_mapped_strict.fastq

## trial 2 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | perl -ne 'if(/^@/){print; next} @F=split; $len=length($F[9]); $m=0; while($F[5] =~ /(\d+)[M=X]/g){$m+=$1} print if($len>0 && $m/$len > 0.95)' \
# | samtools fastq - > barcode05_sr_mode_end2end.fastq

## trial 3 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | perl -ne 'if(/^@/){print; next} @F=split; 
#     ($nm) = /NM:i:(\d+)/; 
#     $len = length($F[9]); 
#     if(defined $nm && $len > 0){ 
#         $err_rate = $nm / $len; 
#         print if ($err_rate < 0.02); 
#     }' \
# | samtools fastq - > barcode05_sr_mode_end2end_98.fastq


## trial 4 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | awk '
# BEGIN {FS="\t"}
# /^@/ {print; next} 
# {
#     nm = -1;
#     # Loop cari tag NM (Edit Distance)
#     for(i=12; i<=NF; i++) {
#         if(index($i, "NM:i:") == 1) {
#             nm = substr($i, 6); # Ambil angka setelah NM:i:
#             break;
#         }
#     }
    
#     len = length($10); # Panjang sequence read
    
#     # Syarat Lolos: 
#     # 1. NM ketemu (nm >= 0)
#     # 2. Error rate <= 0.03 (Maksimal 3% error / 97% Identity)
#     if (nm >= 0 && len > 0 && (nm / len) <= 0.03) { 
#         print $0;
#     }
# }' \
# | samtools view -b - \
# | samtools fastq - > barcode05_sr_mode_end2end_97.fastq

# Logika Filter:
# 1. CIGAR string ($6) TIDAK BOLEH mengandung huruf "S" (!/S/).
#    Artinya: Wajib End-to-End alignment.
# 2. Tetap menjaga Identity > 90% (nm/len <= 0.1) sebagai safety net.

## trial 5 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys

# for line in sys.stdin:
#     # 1. Print Header (Wajib untuk format SAM)
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 2. Filter Unmapped (Flag 4)
#     flag = int(parts[1])
#     if flag & 4: continue 
    
#     # 3. Filter Soft Clipping (CIGAR mengandung 'S')
#     cigar = parts[5]
#     if 'S' in cigar: continue
    
#     # 4. Filter Error Rate (Identity > 97%)
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     seq_len = len(parts[9])
    
#     # Hanya print jika data valid dan error < 3%
#     if nm >= 0 and seq_len > 0:
#         if (nm / seq_len) <= 0.03:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_FINAL_StrictBowtie.fastq

## trial 6 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/Melon/ref/cp/Mitiangua_reference.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. Filter Unmapped
#     flag = int(parts[1])
#     if flag & 4: continue 
    
#     # 2. Filter MAPQ (Mapping Quality)
#     # MAPQ 60 = Probabilitas salah mapping < 1 banding sejuta
#     mapq = int(parts[4])
#     if mapq < 60: continue

#     # 3. Filter Soft Clipping (HARGA MATI: End-to-End only)
#     cigar = parts[5]
#     if 'S' in cigar: continue
    
#     # 4. Filter Strict Error Rate (Identity > 98.5%)
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     seq_len = len(parts[9])
    
#     if nm >= 0 and seq_len > 0:
#         # Perketat ambang batas error jadi 0.015 (1.5%)
#         if (nm / seq_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_FINAL_Elite_985.fastq

# Perubahan:
# 1. Identity tetap 98.5% (Elite).
# 2. Tambah: Minimum Length 2000 bp (Strict Length).
#    Reads pendek (< 2kb) dianggap "noise" dan dibuang.

## trial 7 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. Filter Unmapped
#     flag = int(parts[1])
#     if flag & 4: continue 
    
#     # 2. Filter MAPQ >= 60 (High Confidence)
#     mapq = int(parts[4])
#     if mapq < 60: continue

#     # 3. Filter Soft Clipping (End-to-End only)
#     cigar = parts[5]
#     if 'S' in cigar: continue

#     # 4. Filter PANJANG (BARU: Tolak jika < 2000 bp)
#     # Ini akan membuang 'remah-remah' berkualitas tinggi
#     seq_len = len(parts[9])
#     if seq_len < 2000: continue
    
#     # 5. Filter Error Rate (Identity > 98.5%)
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     if nm >= 0:
#         if (nm / seq_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_FINAL_Titanium_db.fastq

## trial 8 ##
# minimap2 -a -x sr \
#     --secondary=no -k 21 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. Filter Unmapped & MAPQ (Standar Elite)
#     flag = int(parts[1])
#     if flag & 4: continue 
    
#     mapq = int(parts[4])
#     if mapq < 60: continue

#     # 2. Filter Soft Clipping (Harga Mati)
#     cigar = parts[5]
#     if 'S' in cigar: continue

#     # 3. LOGIKA BARU: ADAPTIVE FILTERING
#     seq_len = len(parts[9])
    
#     # Hitung NM (Edit Distance / Error count)
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     if nm >= 0 and seq_len > 0:
#         error_rate = nm / seq_len
        
#         # KONDISI A: Read Panjang (> 2kb)
#         # Toleransi Error 1.5% (Identity 98.5%)
#         if seq_len >= 2000:
#             if error_rate <= 0.015:
#                 sys.stdout.write(line)
        
#         # KONDISI B: Read Pendek (< 2kb)
#         # HANYA LOLOS jika Error < 1.0% (Identity 99.0%)
#         # 'Kalau pendek, harus perfect'
#         else:
#             if error_rate <= 0.010:
#                 sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_FINAL_Adaptive_db.fastq

# REVISI FINAL: RESCUE LONG READS
# 1. -k 19 (Balance sensitivity vs specificity)
# 2. HAPUS filter "No Soft Clipping" (Penting untuk reads raksasa)
# 3. Tetap Strict pada Identity (98.5%) dan MAPQ (60)

# minimap2 -a -x sr \
#     --secondary=no -k 19 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys
# import re

# # Compile regex untuk parsing CIGAR (mencari Soft clip)
# cigar_pattern = re.compile(r'(\d+)([MIDNSHP=X])')

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. Basic Filter
#     flag = int(parts[1])
#     if flag & 4: continue       # Unmapped
    
#     mapq = int(parts[4])
#     if mapq < 60: continue      # Low Confidence
    
#     # 2. ANALISIS PANJANG & CLIPPING
#     # Kita tidak lagi membuang Soft Clip (S), tapi kita cek proporsinya
#     # Read 43kb dengan clip 100bp -> OKE
#     # Read 43kb dengan clip 20kb -> JANGAN (Chimera/Junk)
    
#     raw_len = len(parts[9])
#     cigar_str = parts[5]
    
#     # Hitung total soft clipped bases
#     clipped_bases = 0
#     for length, op in cigar_pattern.findall(cigar_str):
#         if op == 'S':
#             clipped_bases += int(length)
            
#     mapped_len = raw_len - clipped_bases
    
#     # ATURAN BARU:
#     # Hanya lolos jika bagian yang TEMAPPING minimal 70% dari total panjang read
#     # Ini mencegah read sampah yang cuma nempel sedikit.
#     if mapped_len < (raw_len * 0.70): continue

#     # 3. STRICT IDENTITY (pada bagian yang mapping saja)
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     if nm >= 0 and mapped_len > 0:
#         # Error rate dihitung terhadap Mapped Length, bukan Raw Length
#         if (nm / mapped_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_FINAL_Rescue_Long.fastq

# EKSPERIMEN: HYPER-STRICT MODE
# Min Length: 500 bp
# Mapped Ratio: 90% (Hanya read yang hampir sempurna ujung-ke-ujung)

# minimap2 -a -x sr \
#     --secondary=no -k 19 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys
# import re

# cigar_pattern = re.compile(r'(\d+)([MIDNSHP=X])')

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     flag = int(parts[1])
#     if flag & 4: continue       
#     mapq = int(parts[4])
#     if mapq < 60: continue      
    
#     raw_len = len(parts[9])
#     cigar_str = parts[5]
    
#     clipped_bases = 0
#     for length, op in cigar_pattern.findall(cigar_str):
#         if op == 'S':
#             clipped_bases += int(length)
            
#     mapped_len = raw_len - clipped_bases
    
#     # --- PERUBAHAN ANDA DISINI ---
    
#     # 1. Filter Panjang Mapping (Naik ke 500bp)
#     if mapped_len < 500: continue 

#     # 2. Filter Rasio Kebersihan (Naik ke 90%)
#     # HATI-HATI: Ini akan membuang read panjang yang ujungnya jelek
#     if mapped_len < (raw_len * 0.90): continue

#     # -----------------------------

#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     if nm >= 0 and mapped_len > 0:
#         if (nm / mapped_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_HyperStrict.fastq

# minimap2 -a -x sr \
#     --secondary=no -k 19 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys
# import re

# # Regex untuk membaca pola CIGAR (memisahkan angka dan huruf)
# cigar_pattern = re.compile(r'(\d+)([MIDNSHP=X])')

# for line in sys.stdin:
#     # Tulis ulang header SAM (@SQ, @PG, dll)
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. FILTER DASAR (Wajib)
#     flag = int(parts[1])
#     if flag & 4: continue       # Skip Unmapped reads
    
#     mapq = int(parts[4])
#     if mapq < 60: continue      # Skip Low Confidence / Ambiguous mapping
    
#     # 2. HITUNG PANJANG MAPPING MURNI (Tanpa Soft Clips)
#     raw_len = len(parts[9])
#     cigar_str = parts[5]
    
#     clipped_bases = 0
#     # Loop membaca CIGAR string (misal: 100S2000M50S -> 150 clipped)
#     for length, op in cigar_pattern.findall(cigar_str):
#         if op == 'S':
#             clipped_bases += int(length)
            
#     mapped_len = raw_len - clipped_bases
    
#     # --- LOGIKA KUNCI BOWTIE2 MIMIC ---
#     # Kita HAPUS syarat persentase (raw_len * 0.70).
#     # Kita GANTI dengan syarat 'Signifikansi Absolut'.
#     # Jika ada minimal 1000 bp yang cocok, read ini BERHARGA.
    
#     if mapped_len < 1000: continue

#     # ----------------------------------

#     # 3. FILTER IDENTITY (Kualitas Alignment)
#     # Kita hanya menilai error pada bagian yang mapping saja.
#     # Bagian sampah (soft clipped) diabaikan total.
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break
            
#     if nm >= 0 and mapped_len > 0:
#         # Syarat Identity 98.5% (Max Error 1.5%)
#         # Ini memastikan yang 1000bp itu benar-benar Plastome, bukan Mitokondria.
#         if (nm / mapped_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_MIMIC_BOWTIE.fastq

# 1. ALIGNMENT & FILTERING (Menangkap Kandidat)
# Output sementara di-pipe langsung ke sorting

# minimap2 -a -x sr \
#     --secondary=no -k 20 -w 11 \
#     -A 2 -B 8 -O 12,32 -E 2,1 \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
#     /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
# | python3 -c "
# import sys
# import re

# cigar_pattern = re.compile(r'(\d+)([MIDNSHP=X])')

# for line in sys.stdin:
#     if line.startswith('@'):
#         sys.stdout.write(line)
#         continue
    
#     parts = line.split('\t')
#     if len(parts) < 11: continue
    
#     # 1. Filter Standar
#     flag = int(parts[1])
#     if flag & 4: continue       
#     mapq = int(parts[4])
#     if mapq < 60: continue      
    
#     # 2. Hitung Mapped Length (Abaikan Soft Clips)
#     raw_len = len(parts[9])
#     cigar_str = parts[5]
#     clipped_bases = 0
#     for length, op in cigar_pattern.findall(cigar_str):
#         if op == 'S':
#             clipped_bases += int(length)
#     mapped_len = raw_len - clipped_bases
    
#     # 3. FILTER PANJANG (Baseline Bowtie2)
#     # Kita ambil semua yang punya mapping > 800bp.
#     if mapped_len < 800: continue

#     # 4. Filter Identity (Strict 98.5%)
#     # Memastikan yang mapping itu benar-benar kloroplas
#     nm = -1
#     for p in parts[11:]:
#         if p.startswith('NM:i:'):
#             nm = int(p.split(':')[2])
#             break     
#     if nm >= 0 and mapped_len > 0:
#         if (nm / mapped_len) <= 0.015:
#             sys.stdout.write(line)
# " \
# | samtools view -b - \
# | samtools fastq - > barcode05_k20_FLEXIBLE.fastq

minimap2 -a -x sr \
    --secondary=no -k 25 -w 11 \
    -A 2 -B 8 -O 12,32 -E 2,1 \
    /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelleDB/0.0.0/SeedDatabase/embplant_pt.fasta \
    /data/6.PANEL_EXPERTS/wikoaw/Nauval/RAW/barcode05_cumlo_rebasecalled_clean_1000.fastq \
| python3 -c "
import sys
import re

# Regex untuk membaca pola CIGAR
cigar_pattern = re.compile(r'(\d+)([MIDNSHP=X])')

for line in sys.stdin:
    # 1. Header Pass-through
    if line.startswith('@'):
        sys.stdout.write(line)
        continue
    
    parts = line.split('\t')
    if len(parts) < 11: continue
    
    # 2. Filter Wajib (Unmapped & Low Confidence)
    flag = int(parts[1])
    if flag & 4: continue       
    mapq = int(parts[4])
    if mapq < 60: continue      
    
    # 3. Hitung Mapped Length (Abaikan Soft Clips)
    raw_len = len(parts[9])
    cigar_str = parts[5]
    clipped_bases = 0
    for length, op in cigar_pattern.findall(cigar_str):
        if op == 'S':
            clipped_bases += int(length)
    mapped_len = raw_len - clipped_bases
    
    # 4. Filter Panjang (Baseline Bowtie2)
    if mapped_len < 800: continue

    # 5. ADAPTIVE STRICT FILTER (Logic Baru)
    nm = -1
    for p in parts[11:]:
        if p.startswith('NM:i:'):
            nm = int(p.split(':')[2])
            break     
            
    if nm >= 0 and mapped_len > 0:
        error_rate = nm / mapped_len
        
        # KONDISI A: Read Raksasa (> 5000 bp)
        # Toleransi 0.9% Error
        if mapped_len >= 5000:
            if error_rate <= 0.009:
                sys.stdout.write(line)
                
        # KONDISI B: Read Pendek/Sedang (< 5000 bp)
        # Strict 0.1% Error (Hanya ambil yang kualitas Platinum)
        # Ini yang akan memangkas ukuran file.
        else:
            if error_rate <= 0.001:
                sys.stdout.write(line)
" \
| samtools view -b - \
| samtools fastq - > barcode05_k25_09_ADAPTIVE.fastq