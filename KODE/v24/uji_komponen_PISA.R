# Uji komponen nonlinier pada PISA (30 pembagian sekolah yang sama dengan Algoritma 3):
# 3-DRF (hutan dibangun ulang dengan nodesize dan mtry terpilih) vs 3Trees cp bawaan dan cp 0,01
# Tiga cara uji: gabungan, bersama, terpisah (LR, ML)
VERSI_UK <- "2026-12-07b"

# 1. Pengaturan
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
WORKER_A4 <- TRUE
source(path.expand("~/3-DRF/KODE/algoritma4_PISA.R"))
DIR_UK <- file.path(BASIS, "HASIL", "PISA_UJI_KOMPONEN")
dir.create(file.path(DIR_UK, "split"), showWarnings = FALSE, recursive = TRUE)
N_INTI_UK <- 15
cat("== uji_komponen_PISA versi", VERSI_UK, "| pembagian:", R_SPLIT, "==\n")

# 2. Fungsi uji
lr <- function(D, komp_penuh, komp_buang) {
  f1 <- as.formula(paste("Y ~", paste(c(istilah_L(), komp_penuh), collapse = " + "), "+ (1 | id_kelompok)"))
  sisa <- setdiff(komp_penuh, komp_buang)
  f0 <- as.formula(paste("Y ~", paste(c(istilah_L(), sisa), collapse = " + "), "+ (1 | id_kelompok)"))
  a <- anova(lme4::lmer(f0, data = D, REML = FALSE), lme4::lmer(f1, data = D, REML = FALSE))
  a$`Pr(>Chisq)`[2]
}
tiga_cara <- function(D, komp) {
  p <- setNames(rep(NA_real_, 7), c("gabungan", paste0("bersama_", 1:3), paste0("terpisah_", 1:3)))
  ada <- komp[!is.na(komp)]
  if (!length(ada)) return(p)
  p["gabungan"] <- lr(D, ada, ada)
  for (t in 1:3) if (!is.na(komp[t])) {
    p[paste0("bersama_", t)]  <- lr(D, ada, komp[t])
    p[paste0("terpisah_", t)] <- lr(D, komp[t], komp[t])
  }
  p
}

# 3. Satu pembagian
satu_split_uk <- function(r) {
  set.seed(SEED_A4 + r)
  g_S <- sample(SEKOLAH, floor(length(SEKOLAH) / 2))
  D_S <- dat_A4[dat_A4$id_kelompok %in% g_S, ]
  D_E <- dat_A4[!dat_A4$id_kelompok %in% g_S, ]
  seed_r <- SEED_A4 + 1000 * r
  asal <- readRDS(file.path(DIR_A4, "split", sprintf("split_%03d.rds", r)))
  ns <- asal$ragam$ns_pilih; mtry <- asal$ragam$mtry_pilih
  f <- fit_kand(D_S, ns, mtry, seed_r)$h
  W <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)
  colnames(W) <- c("F1", "F2", "F3")
  p_drf <- tiga_cara(cbind(D_E, W), c("F1", "F2", "F3"))
  t3 <- lapply(list(bawaan = NULL, cp001 = c(0.01, 0.01, 0.01)), function(cp) {
    set.seed(seed_r)
    arg <- list(Y = D_S$Y, X = D_S[, XZ_VAR], gr = factor(D_S$id_kelompok), covLin = XZ_VAR,
                covT1 = X_VAR, covT2 = Z_VAR, covT3 = XZ_VAR, niter = HP_3TREES$niter, re_form = "(1|gr)")
    if (!is.null(cp)) arg$cp <- cp
    m <- do.call(Mix3Trees::fit3Trees, arg)
    pohon <- list(m$Tree1, m$Tree2, m$Tree3)
    D <- D_E; komp <- rep(NA_character_, 3)
    for (t in 1:3) {
      D[[paste0("T", t)]] <- factor(round(predict(pohon[[t]], newdata = D_E), 8))
      if (nlevels(D[[paste0("T", t)]]) > 1) komp[t] <- paste0("T", t)
    }
    kep <- lapply(pohon, function(t) { vi <- t$variable.importance; if (is.null(vi)) NULL else round(100 * vi / sum(vi), 1) })
    list(p = tiga_cara(D, komp), daun = sapply(pohon, function(t) sum(t$frame$var == "<leaf>")), kep = kep, pohon = pohon)
  })
  list(r = r, ns = ns, mtry = mtry, p_drf = p_drf, kor_F = cor(W), sd_F = apply(W, 2, sd),
       t3b = t3$bawaan, t3c = t3$cp001)
}

# 4. Jalankan paralel
sisa <- Filter(function(r) !file.exists(file.path(DIR_UK, "split", sprintf("uk_%03d.rds", r))), seq_len(R_SPLIT))
cat("Pembagian belum selesai:", length(sisa), "\n")
t0 <- Sys.time()
log <- parallel::mclapply(sisa, function(r) {
  h <- tryCatch(suppressWarnings(suppressMessages(satu_split_uk(r))), error = function(e) e)
  if (inherits(h, "error")) return(sprintf("GAGAL r%d: %s", r, conditionMessage(h)))
  saveRDS(h, file.path(DIR_UK, "split", sprintf("uk_%03d.rds", r))); "ok"
}, mc.cores = N_INTI_UK, mc.preschedule = FALSE)
cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "menit\n")
print(grep("^GAGAL", unlist(log), value = TRUE))

# 5. Ringkasan
H <- lapply(list.files(file.path(DIR_UK, "split"), pattern = "^uk_.*\\.rds$", full.names = TRUE), readRDS)
P <- do.call(rbind, lapply(H, function(h) rbind(
  data.frame(r = h$r, metode = "3-DRF", t(h$p_drf)),
  data.frame(r = h$r, metode = "3Trees cp bawaan", t(h$t3b$p)),
  data.frame(r = h$r, metode = "3Trees cp 0,01", t(h$t3c$p)))))
write.csv(P, file.path(DIR_UK, "p_per_pembagian.csv"), row.names = FALSE)
kol <- c("gabungan", paste0("bersama_", 1:3), paste0("terpisah_", 1:3))
cat("\n== Persentase pembagian dengan p < 0,05 ==\n")
print(do.call(rbind, lapply(split(P, P$metode), function(d)
  data.frame(metode = d$metode[1], R = nrow(d), t(sapply(kol, function(k) round(100 * mean(!is.na(d[[k]]) & d[[k]] < 0.05))))))),
  row.names = FALSE)
cat("\n== Nilai-p gabungan Meinshausen (2 x median, maks 1) ==\n")
print(do.call(rbind, lapply(split(P, P$metode), function(d)
  data.frame(metode = d$metode[1], t(sapply(kol, function(k) signif(min(1, 2 * median(ifelse(is.na(d[[k]]), 1, d[[k]]))), 3)))))),
  row.names = FALSE)
cat("\n== 3Trees cp bawaan: rataan banyak daun T1-T3 ==\n")
print(round(colMeans(t(sapply(H, function(h) h$t3b$daun))), 1))
cat("\n== 3Trees cp bawaan, pembagian 1: kepentingan peubah (%) ==\n")
print(H[[1]]$t3b$kep)
cat("\n== 3-DRF: rataan korelasi antarkomponen F dan sd F ==\n")
print(round(Reduce(`+`, lapply(H, `[[`, "kor_F")) / length(H), 3))
print(round(colMeans(t(sapply(H, `[[`, "sd_F"))), 3))
cat("\nHasil di", DIR_UK, "\n")
