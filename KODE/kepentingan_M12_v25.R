# Porsi kepentingan permutasi dan MDI di dalam komponen 3-DRF pada M1 dan M2 (100 ulangan uji komponen v25)
# Membangun ulang 3-DRF dengan nodesize dan mtry yang sudah terpilih di UJI_M123_30_v25 (Algoritma 2 tidak diulang),
# lalu memeriksa bahwa nilai-p uji bersama sama dengan hasil server.
# Jalankan:  cd ~/3-DRF/KODE ; N_INTI=3 OMP_NUM_THREADS=1 nohup Rscript kepentingan_M12_v25.R > ~/3-DRF/HASIL/log_kepentingan_M12_v25.txt 2>&1 &
VERSI_KEP <- "2026-12-09a"

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
N_INTI_V25 <- as.integer(Sys.getenv("N_INTI", "3"))
WORKER_SETEL <- TRUE
source(path.expand("~/3-DRF/KODE/simulasi_3DRF_setel_v25.R"))
library(lme4)
DIR_UJI30 <- file.path(HASIL_DIR, "UJI_M123_30_v25")
DIR_KEP <- file.path(HASIL_DIR, "KEPENTINGAN_M12_v25")
dir.create(file.path(DIR_KEP, "mc"), showWarnings = FALSE, recursive = TRUE)
SEED_BAGI <- 2026
N_ACAK <- 10
KOND <- which(DESAIN$ICC == 0.1 & DESAIN$rho == 0.2 & DESAIN$G == 100 & DESAIN$n == 30 & DESAIN$model %in% c("M1", "M2"))
H <- read.csv(file.path(DIR_UJI30, "uji_M123_30ulangan.csv"), stringsAsFactors = FALSE)
cat("== kepentingan_M12 versi", VERSI_KEP, "| kondisi:", KOND, "| inti:", N_INTI_V25, "==\n")

form_L <- paste(XZ_VAR, collapse = " + ")
lr <- function(D, komp_penuh, komp_buang) {
  f1 <- as.formula(paste("Y ~", paste(c(form_L, komp_penuh), collapse = " + "), "+ (1 | id_kelompok)"))
  f0 <- as.formula(paste("Y ~", paste(c(form_L, setdiff(komp_penuh, komp_buang)), collapse = " + "), "+ (1 | id_kelompok)"))
  anova(lmer(f0, data = D, REML = FALSE), lmer(f1, data = D, REML = FALSE))$`Pr(>Chisq)`[2]
}

satu_tugas <- function(id_kond, mc) {
  kond <- DESAIN[id_kond, ]
  data_XZ <- generate_XZ(G = kond$G, n = kond$n, rho = kond$rho, seed = SEED_XZ + 1000 * id_kond + mc)
  dat <- generate_Y(data_XZ, kond$model, kond$ICC, seed = SEED_Y + 1000 * id_kond + mc)$data
  set.seed(SEED_BAGI + id_kond + 1000 * (mc - 1))
  kel <- unique(dat$id_kelompok); g_S <- sample(kel, floor(length(kel) / 2))
  D_S <- dat[dat$id_kelompok %in% g_S, ]; D_E <- dat[!dat$id_kelompok %in% g_S, ]
  seed_m <- SEED_MODEL + 1000 * id_kond + 10 * mc
  h0 <- H[H$model == kond$model & H$mc == mc, ]
  f <- fit_kand(D_S, h0$ns, h0$mtry, seed_m)$h
  W <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)
  colnames(W) <- c("F1", "F2", "F3")
  DE <- cbind(D_E, W)
  p_bersama <- sapply(c("F1", "F2", "F3"), function(k) lr(DE, c("F1", "F2", "F3"), k))
  beda_p <- max(abs(p_bersama - unlist(h0[paste0("DRF_bersama_", 1:3)])))
  do.call(rbind, lapply(1:3, function(t) {
    h <- f$hutan[[t]]; v <- h$vars
    set.seed(seed_m + t)
    s <- sapply(v, function(p) mean(replicate(N_ACAK, {
      d <- D_E[, v, drop = FALSE]; d[[p]] <- sample(d[[p]])
      mean((W[, t] - (pred_drf(h$model, d) - h$center))^2) })))
    mdi <- h$model$importance[v, "IncNodePurity"]
    data.frame(model = kond$model, mc = mc, komponen = paste0("DRF", t), peubah = v,
               porsi_perm = s / sum(s), porsi_mdi = mdi / sum(mdi),
               p_bersama = p_bersama[t], beda_p = beda_p, row.names = NULL)
  }))
}

tugas <- expand.grid(mc = 1:100, i = KOND)
tugas$file <- file.path(DIR_KEP, "mc", sprintf("k%02d_mc%03d.rds", tugas$i, tugas$mc))
sisa <- which(!file.exists(tugas$file))
cat("Tugas:", nrow(tugas), "| belum selesai:", length(sisa), "\n")
t0 <- Sys.time()
log <- parallel::mclapply(sisa, function(j) {
  h <- tryCatch(suppressWarnings(suppressMessages(satu_tugas(tugas$i[j], tugas$mc[j]))), error = function(e) e)
  if (inherits(h, "error")) return(sprintf("GAGAL k%d mc%d: %s", tugas$i[j], tugas$mc[j], conditionMessage(h)))
  saveRDS(h, tugas$file[j]); "ok"
}, mc.cores = N_INTI_V25, mc.preschedule = FALSE)
gagal <- grep("^GAGAL", unlist(log), value = TRUE)
cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "menit | gagal:", length(gagal), "\n")
if (length(gagal)) print(gagal)

# Ringkasan
K <- do.call(rbind, lapply(tugas$file[file.exists(tugas$file)], readRDS))
write.csv(K, file.path(DIR_KEP, "kepentingan_M12_v25.csv"), row.names = FALSE)
cat("\nSelisih maksimum nilai-p bersama terhadap UJI_M123_30_v25:", signif(max(K$beda_p), 3), "\n")
tak_berpengaruh <- c("X2", "Z2")
ring <- aggregate(cbind(perm = porsi_perm, mdi = porsi_mdi) ~ model + mc + komponen + p_bersama,
                  data = K[K$peubah %in% tak_berpengaruh, ], FUN = sum)
cat("\n== Porsi pada X2 dan Z2 (%), rataan seluruh ulangan ==\n")
print(aggregate(cbind(perm, mdi) ~ model + komponen, data = ring, FUN = function(v) round(100 * mean(v), 1)))
cat("\n== Porsi pada X2 dan Z2 (%), hanya komponen signifikan (p bersama < 0,05) ==\n")
sg <- ring[ring$p_bersama < 0.05, ]
print(aggregate(cbind(perm, mdi) ~ model + komponen, data = sg, FUN = function(v) round(100 * mean(v), 1)))
print(table(sg$model, sg$komponen))
cat("\n== Porsi tiap peubah (%), rataan seluruh ulangan ==\n")
print(aggregate(cbind(perm = porsi_perm, mdi = porsi_mdi) ~ model + komponen + peubah, data = K,
                FUN = function(v) round(100 * mean(v), 1)))
cat("\nSemua hasil di:", DIR_KEP, "\n")
