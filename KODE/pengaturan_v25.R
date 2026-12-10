# Pengaturan bersama run ulang v25: 3-DRF dengan mtry = floor(p_t / 3)
# Seluruh skrip *_v25.R membaca berkas ini. Pembanding (True-ME, LMM, 3Trees, 3Trees-RF, MERF)
# tidak dijalankan ulang; hasilnya diambil dari run v24 karena data dan seed sama.
VERSI_V25 <- "2026-12-08a"

# Aturan mtry bawaan DRF1-DRF3: "p3" = floor(p_t / 3) (naskah), "akar" = floor(sqrt(p_t)) (run v24)
if (!exists("ATURAN_MTRY")) ATURAN_MTRY <- "p3"
mtry_aturan <- function(p) {
  if (ATURAN_MTRY == "p3") max(1, floor(p / 3)) else max(1, floor(sqrt(p)))
}

# Banyak inti untuk setiap run paralel. Isi dengan angka yang disarankan pilot_v25.R.
if (!exists("N_INTI_V25")) N_INTI_V25 <- as.integer(Sys.getenv("N_INTI", "24"))   # bisa diisi dari terminal: N_INTI=60 Rscript ...

# BLAS satu thread per proses (server memakai OpenBLAS pthread)
batasi_blas <- function() {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
  }
  invisible(NULL)
}
batasi_blas()

# Folder hasil v24 (pembanding dan 3Trees diambil dari sini) dan akhiran folder v25
AKHIRAN_V25 <- "_v25"
