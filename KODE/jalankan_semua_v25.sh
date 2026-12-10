#!/bin/bash
# Menjalankan seluruh run ulang v25 secara otomatis, dari 3-DRF default sampai laporan.
# Pemakaian (dari Terminal):
#   cd ~/3-DRF/KODE
#   nohup bash jalankan_semua_v25.sh 70 > ~/3-DRF/HASIL/log_semua_v25.txt 2>&1 &
# Angka 70 = jumlah inti dari saran pilot_v25.R.
#
# Urutan (dipilih agar waktu total sekecil mungkin; hampir semua beban ada di tahap 2):
#   1. 3-DRF default K1                         semua inti
#   2. 3-DRF hasil tuning K1                    semua inti
#   3. PISA (30 inti) bersamaan dengan uji komponen simulasi (sisa inti)
#   4. ANOVA petak terbagi, Tukey, waktu komputasi, laporan uji komponen

N=${1:?Isi jumlah inti, contoh: bash jalankan_semua_v25.sh 70}
cd ~/3-DRF/KODE || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
H=~/3-DRF/HASIL
cap() { echo "[$(date '+%Y-%m-%d %H:%M')] $*"; }

cap "Mulai run v25 dengan $N inti"

cap "Tahap 1: 3-DRF default"
N_INTI=$N Rscript simulasi_3DRF_K1_v25.R > $H/log_K1_v25.txt 2>&1
[ -f $H/K1_v25/hasil_mentah.csv ] || { cap "BERHENTI: K1_v25/hasil_mentah.csv tidak ada; lihat log_K1_v25.txt"; exit 1; }
cap "Tahap 1 selesai: $(ls $H/K1_v25/mc | wc -l) dari 2160 berkas"

cap "Tahap 2: 3-DRF hasil tuning"
N_INTI=$N Rscript simulasi_3DRF_setel_v25.R > $H/log_setel_v25.txt 2>&1
[ -f $H/K1_v25_setel/hasil_gabungan.csv ] || { cap "BERHENTI: K1_v25_setel/hasil_gabungan.csv tidak ada; lihat log_setel_v25.txt"; exit 1; }
cap "Tahap 2 selesai: $(ls $H/K1_v25_setel/mc | wc -l) dari 2160 berkas"

N_PISA=30
N_UJI=$(( N > 40 ? N - N_PISA : 10 ))
cap "Tahap 3: PISA ($N_PISA inti) dan uji komponen simulasi ($N_UJI inti), bersamaan"
( N_INTI=$N_PISA Rscript algoritma4_PISA_v25.R && \
  N_INTI=$N_PISA Rscript penerapan_PISA_3DRF_v25.R && \
  N_INTI=$N_PISA Rscript uji_komponen_PISA_v25.R && \
  Rscript kepentingan_F_PISA_v25.R && \
  Rscript pengganti_F_PISA_v25.R ) > $H/log_PISA_v25.txt 2>&1 &
P_PISA=$!
( N_INTI=$N_UJI Rscript uji_M123_30ulangan_v25.R && \
  N_INTI=$N_UJI Rscript uji_M123_kondisi_tambahan_v25.R ) > $H/log_uji_v25.txt 2>&1 &
P_UJI=$!
wait $P_PISA; S_PISA=$?
wait $P_UJI;  S_UJI=$?
cap "Tahap 3 selesai: PISA status $S_PISA, uji komponen status $S_UJI (0 = berhasil)"

cap "Tahap 4: analisis dan laporan"
{
  Rscript anova_petak_3DRF_v25.R
  Rscript tambahan_simulasi_3DRF_TrueME_v25.R
  Rscript -e 'rmarkdown::render("laporan_uji_komponen_3DRF_v25.Rmd")'
} > $H/log_analisis_v25.txt 2>&1
cap "Selesai. Periksa log_*_v25.txt di $H, lalu buat kirim_v25.zip (lihat JALANKAN_v25.md)"
