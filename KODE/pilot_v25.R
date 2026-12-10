# Pilot v25 sebelum run penuh: (1) aturan mtry, (2) reproduksi v24, (3) memori dan waktu per worker
# Jalankan dari terminal server (bukan Source di RStudio), kira-kira 30-45 menit:
#   cd ~/3-DRF/KODE
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup Rscript pilot_v25.R > ~/3-DRF/HASIL/log_pilot_v25.txt 2>&1 &
# Lalu kirim isi ~/3-DRF/HASIL/PILOT_v25/pilot_v25.txt
VERSI_PILOT <- "2026-12-08a"

SEBAGAI_WORKER <- TRUE
SKRIP_PATH <- path.expand("~/3-DRF/KODE/simulasi_3DRF_K1_v25.R")
source(SKRIP_PATH)
muat_drf()
DIR_PILOT <- file.path(HASIL_DIR, "PILOT_v25")
dir.create(DIR_PILOT, showWarnings = FALSE, recursive = TRUE)
LAPOR <- file.path(DIR_PILOT, "pilot_v25.txt")
tulis <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = LAPOR, append = TRUE) }
unlink(LAPOR)
puncak_gb <- function() {
  s <- grep("^VmHWM", readLines("/proc/self/status"), value = TRUE)
  as.numeric(gsub("\\D", "", s)) / 1024^2
}
tulis("== Pilot v25 versi ", VERSI_PILOT, " | ", format(Sys.time()), " ==")
tulis("Inti fisik: ", parallel::detectCores(logical = FALSE),
      " | RhpcBLASctl: ", requireNamespace("RhpcBLASctl", quietly = TRUE),
      " | OPENBLAS_NUM_THREADS: ", Sys.getenv("OPENBLAS_NUM_THREADS"))

# (1) Aturan mtry
mt <- function(aturan, p) { ATURAN_MTRY <<- aturan; sapply(p, mtry_aturan) }
tulis("\n(1) mtry DRF1, DRF2, DRF3")
tulis("  simulasi p = (4, 3, 7):  akar = ", paste(mt("akar", c(4, 3, 7)), collapse = ", "),
      " | p3 = ", paste(mt("p3", c(4, 3, 7)), collapse = ", "))
tulis("  PISA p = (11, 12, 23):   akar = ", paste(mt("akar", c(11, 12, 23)), collapse = ", "),
      " | p3 = ", paste(mt("p3", c(11, 12, 23)), collapse = ", "))

# (2) Reproduksi v24: aturan "akar" harus memberi hasil 3-DRF yang sama persis dengan K1_v24
id1 <- 1; mc1 <- 1
kond1 <- DESAIN[id1, ]
tulis("\n(2) Reproduksi v24 pada ", nama_kondisi(kond1), " mc", mc1)
ATURAN_MTRY <- "akar"
t0 <- Sys.time(); r_akar <- jalankan_satu_mc(kond1, id1, mc1)
dt_akar <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
f24 <- file.path(HASIL_DIR, "K1_v24", "mc", sprintf("%s_mc%03d.rds", nama_kondisi(kond1), mc1))
r24 <- if (file.exists(f24)) readRDS(f24) else {
  h <- read.csv(file.path(HASIL_DIR, "K1_v24", "hasil_mentah.csv"), check.names = FALSE)
  h[h$model == kond1$model & h$ICC == kond1$ICC & h$rho == kond1$rho & h$G == kond1$G & h$n == kond1$n & h$mc == mc1, ]
}
r24 <- r24[r24$metode == "3-DRF", ]
kol <- c("MSE", "PMSE", "clusMSE", "clusPMSE", "est_sigma2_u", "est_sigma2_e")
beda <- max(abs(as.matrix(r_akar[order(r_akar$arah), kol]) - as.matrix(r24[order(r24$arah), kol])))
tulis("  selisih maksimum terhadap v24: ", signif(beda, 3),
      if (beda < 1e-8) "  -> SAMA (kode v25 hanya mengubah mtry)" else "  -> BERBEDA: hentikan dan kirim laporan ini")
tulis("  waktu 2 fit: ", round(dt_akar, 1), " detik (v24 tercatat ", round(sum(r24$detik), 1), " detik)")

ATURAN_MTRY <- "p3"
r_p3 <- jalankan_satu_mc(kond1, id1, mc1)
tulis("  aturan p3: clusPMSE arah 1-2 = ", paste(round(r_p3$clusPMSE, 4), collapse = ", "),
      " (akar: ", paste(round(r_akar$clusPMSE, 4), collapse = ", "), ")")

# (3) Memori dan waktu per worker pada tugas terberat (M3, G = 300, n = 100), di proses worker baru
id3 <- which(DESAIN$model == "M3" & DESAIN$ICC == 0.1 & DESAIN$rho == 0.2 & DESAIN$G == 300 & DESAIN$n == 100)
tulis("\n(3) Memori dan waktu worker pada ", nama_kondisi(DESAIN[id3, ]), " mc1 arah 1")
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
cl <- parallel::makeCluster(1)
uk <- tryCatch(parallel::clusterCall(cl, function(id3) {
  assign("WORKER_SETEL", TRUE, envir = globalenv())
  source(path.expand("~/3-DRF/KODE/simulasi_3DRF_setel_v25.R"))
  batasi_blas()
  puncak <- function() as.numeric(gsub("\\D", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024^2
  kond <- DESAIN[id3, ]; mc <- 1
  dat <- generate_Y(generate_XZ(kond$G, kond$n, kond$rho, SEED_XZ + 1000 * id3 + mc), kond$model, kond$ICC,
                    SEED_Y + 1000 * id3 + mc)$data
  lip <- split_within_cluster_2fold(dat, seed = SEED_FOLD + 1000 * id3 + mc)
  latih <- dat[lip$fold1, ]; uji <- dat[lip$fold2, ]
  seed <- SEED_MODEL + 1000 * id3 + 10 * mc + 1
  m0 <- puncak()
  t0 <- Sys.time(); b <- jalankan_3DRF(latih, uji, seed); t_b <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  m_b <- puncak()
  t0 <- Sys.time(); s <- jalankan_3DRF_setel(latih, uji, seed); t_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  list(m0 = m0, m_b = m_b, m_s = puncak(), t_b = t_b, t_s = t_s, pilih = paste0(s$ns_pilih * 100, "%_", s$mtry_pilih))
}, id3)[[1]], error = function(e) e, finally = parallel::stopCluster(cl))
if (inherits(uk, "error")) {
  tulis("  GAGAL: ", conditionMessage(uk))
} else {
  tulis("  puncak RAM worker: awal ", round(uk$m0, 2), " GB | setelah 3-DRF default ", round(uk$m_b, 2),
        " GB | setelah 3-DRF hasil tuning ", round(uk$m_s, 2), " GB")
  tulis("  waktu: default ", round(uk$t_b, 1), " detik | hasil tuning ", round(uk$t_s, 1),
        " detik (v24 rata-rata kondisi terbesar: 127 dan 1177 detik) | kandidat terpilih ", uk$pilih)
  mi <- readLines("/proc/meminfo")
  tersedia <- as.numeric(gsub("\\D", "", grep("^MemAvailable", mi, value = TRUE))) / 1024^2
  per_worker <- 1.25 * uk$m_s            # cadangan 25%
  n_ram <- floor((tersedia - 8) / per_worker)
  n_saran <- max(1, min(70, n_ram, parallel::detectCores(logical = FALSE) - 10))
  tulis("\n== SARAN ==")
  tulis("  RAM tersedia ", round(tersedia, 1), " GB; per worker (dengan cadangan 25%) ", round(per_worker, 2),
        " GB -> batas RAM ", n_ram, " worker")
  tulis("  Isi di pengaturan_v25.R:  N_INTI_V25 <- ", n_saran)
}
tulis("\nSelesai: ", format(Sys.time()))
