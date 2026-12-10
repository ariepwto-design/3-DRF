# Uji komponen nonlinier M1, M2, M3 pada dua kondisi tambahan: 3-DRF (Algoritma 3, Rencana 1) dan 3Trees
# Kondisi: (a) ICC 0,6; rho 0,2; G 100; n 30  (b) ICC 0,1; rho 0,2; G 300; n 30 (data sama dengan K1_v24)
# Tiga cara uji: gabungan (semua komponen, LR), bersama (per komponen dalam satu model), terpisah (satu komponen per model)
VERSI_UJI30 <- "2026-12-07t"

# 1. Pengaturan
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
WORKER_SETEL <- TRUE
source(path.expand("~/3-DRF/KODE/simulasi_3DRF_setel.R"))
library(lme4)
DIR_UJI30 <- file.path(HASIL_DIR, "UJI_M123_TAMBAHAN")
dir.create(file.path(DIR_UJI30, "mc"), showWarnings = FALSE, recursive = TRUE)
N_INTI_UJI <- 30
R_UJI <- 100
N_ACAK <- 5
SEED_BAGI <- 2026
KOND <- which(DESAIN$rho == 0.2 & DESAIN$n == 30 & ((DESAIN$ICC == 0.6 & DESAIN$G == 100) | (DESAIN$ICC == 0.1 & DESAIN$G == 300)))
print(DESAIN[KOND, ])
BENAR <- list(M1 = list(c(), c(), c()),
              M2 = list("X1", "Z1", c("X1", "Z1")),
              M3 = list(c("X1", "X3"), "Z1", c("X1", "Z1")))
cat("Versi", VERSI_UJI30, "| kondisi:", KOND, "| ulangan:", R_UJI, "| inti:", N_INTI_UJI, "\n")

# 2. Fungsi uji
form_L <- paste(XZ_VAR, collapse = " + ")
lr <- function(D, komp_penuh, komp_buang) {
  f1 <- as.formula(paste("Y ~", paste(c(form_L, komp_penuh), collapse = " + "), "+ (1 | id_kelompok)"))
  sisa <- setdiff(komp_penuh, komp_buang)
  f0 <- as.formula(paste("Y ~", paste(c(form_L, sisa), collapse = " + "), "+ (1 | id_kelompok)"))
  a <- anova(lmer(f0, data = D, REML = FALSE), lmer(f1, data = D, REML = FALSE))
  a$`Pr(>Chisq)`[2]
}
tiga_cara <- function(D, komp, label) {
  p <- setNames(rep(NA_real_, 7), c("gabungan", paste0("bersama_", label), paste0("terpisah_", label)))
  ada <- komp[!is.na(komp)]
  if (!length(ada)) return(p)
  p["gabungan"] <- lr(D, ada, ada)
  for (t in seq_along(komp)) if (!is.na(komp[t])) {
    p[paste0("bersama_", label[t])]  <- lr(D, ada, komp[t])
    p[paste0("terpisah_", label[t])] <- lr(D, komp[t], komp[t])
  }
  p
}
porsi_benar <- function(porsi, benar) if (length(benar)) sum(porsi[names(porsi) %in% benar]) else NA

# 3. Satu ulangan satu model
satu_tugas <- function(id_kond, mc) {
  kond <- DESAIN[id_kond, ]
  data_XZ <- generate_XZ(G = kond$G, n = kond$n, rho = kond$rho, seed = SEED_XZ + 1000 * id_kond + mc)
  dat <- generate_Y(data_XZ, kond$model, kond$ICC, seed = SEED_Y + 1000 * id_kond + mc)$data
  set.seed(SEED_BAGI + id_kond + 1000 * (mc - 1))
  kel <- unique(dat$id_kelompok)
  g_S <- sample(kel, floor(length(kel) / 2))
  D_S <- dat[dat$id_kelompok %in% g_S, ]; D_E <- dat[!dat$id_kelompok %in% g_S, ]
  seed_m <- SEED_MODEL + 1000 * id_kond + 10 * mc
  benar <- BENAR[[kond$model]]
  # 3-DRF
  k <- setel_3drf(D_S, seed_m)
  f <- fit_kand(D_S, KANDIDAT$ns[k], KANDIDAT$mtry[k], seed_m)$h
  W <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)
  colnames(W) <- c("F1", "F2", "F3")
  DE <- cbind(D_E, W)
  p_drf <- tiga_cara(DE, c("F1", "F2", "F3"), c("1", "2", "3"))
  kep_drf <- sapply(1:3, function(t) {
    h <- f$hutan[[t]]; v <- h$vars
    if (var(W[, t]) == 0) return(NA)
    s <- sapply(v, function(p) mean(replicate(N_ACAK, {
      d <- D_E[, v, drop = FALSE]; d[[p]] <- sample(d[[p]])
      mean((W[, t] - (pred_drf(h$model, d) - h$center))^2) })))
    porsi_benar(s / sum(s), benar[[t]])
  })
  # 3Trees cp bawaan dan cp 0,01
  t3 <- lapply(list(bawaan = NULL, cp001 = c(0.01, 0.01, 0.01)), function(cp) {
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
    kep <- sapply(1:3, function(t) {
      vi <- pohon[[t]]$variable.importance
      if (is.null(vi)) NA else porsi_benar(vi / sum(vi), benar[[t]])
    })
    list(p = tiga_cara(D, komp, c("1", "2", "3")),
         daun = sapply(pohon, function(t) sum(t$frame$var == "<leaf>")), kep = kep)
  })
  data.frame(id_kond = id_kond, ICC = kond$ICC, G = kond$G, model = kond$model, mc = mc,
             ns = KANDIDAT$ns[k], mtry = KANDIDAT$mtry[k],
             t(setNames(p_drf, paste0("DRF_", names(p_drf)))),
             t(setNames(kep_drf, paste0("DRF_kepbenar_", 1:3))),
             kor_F1F3 = cor(W[, 1], W[, 3]), kor_F2F3 = cor(W[, 2], W[, 3]),
             sd_F1 = sd(W[, 1]), sd_F2 = sd(W[, 2]), sd_F3 = sd(W[, 3]),
             t(setNames(t3$bawaan$p, paste0("T3b_", names(t3$bawaan$p)))),
             t(setNames(t3$bawaan$daun, paste0("T3b_daun_", 1:3))),
             t(setNames(t3$bawaan$kep, paste0("T3b_kepbenar_", 1:3))),
             t(setNames(t3$cp001$p, paste0("T3c_", names(t3$cp001$p)))),
             t(setNames(t3$cp001$daun, paste0("T3c_daun_", 1:3))),
             check.names = FALSE)
}

# 4. Jalankan paralel (tugas yang sudah selesai dilewati)
tugas <- expand.grid(mc = seq_len(R_UJI), i = KOND)
tugas$file <- file.path(DIR_UJI30, "mc", sprintf("k%02d_mc%03d.rds", tugas$i, tugas$mc))
sisa <- which(!file.exists(tugas$file))
cat("Tugas:", nrow(tugas), "| belum selesai:", length(sisa), "\n")
t_mulai <- Sys.time()
log <- parallel::mclapply(sisa, function(j) {
  h <- tryCatch(suppressWarnings(suppressMessages(satu_tugas(tugas$i[j], tugas$mc[j]))), error = function(e) e)
  if (inherits(h, "error")) return(sprintf("GAGAL k%d mc%d: %s", tugas$i[j], tugas$mc[j], conditionMessage(h)))
  saveRDS(h, tugas$file[j]); "ok"
}, mc.cores = N_INTI_UJI, mc.preschedule = FALSE)
gagal <- grep("^GAGAL", unlist(log), value = TRUE)
cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t_mulai, units = "mins")), 1), "menit | gagal:", length(gagal), "\n")
if (length(gagal)) print(gagal)

# 5. Ringkasan
H <- do.call(rbind, lapply(tugas$file[file.exists(tugas$file)], readRDS))
write.csv(H, file.path(DIR_UJI30, "uji_M123_tambahan.csv"), row.names = FALSE)
H$model <- paste0("ICC", H$ICC, "_G", H$G, "_", H$model)
pers_sig <- function(v) round(100 * mean(!is.na(v) & v < 0.05), 0)
kol <- c("gabungan", paste0("bersama_", 1:3), paste0("terpisah_", 1:3))
tab_p <- do.call(rbind, lapply(c("DRF", "T3b", "T3c"), function(m) do.call(rbind, lapply(split(H, H$model), function(d)
  data.frame(metode = c(DRF = "3-DRF", T3b = "3Trees cp bawaan", T3c = "3Trees cp 0,01")[m], model = d$model[1],
             R = nrow(d), t(sapply(kol, function(k) pers_sig(d[[paste0(m, "_", k)]]))), check.names = FALSE)))))
rownames(tab_p) <- NULL
cat("\n== Persentase ulangan dengan p < 0,05 (M1 = galat tipe I; M2, M3 = kuasa) ==\n")
print(tab_p, row.names = FALSE)
cat("\n== Rataan porsi kepentingan pada peubah yang benar (%) ==\n")
kep <- aggregate(H[, c(paste0("DRF_kepbenar_", 1:3), paste0("T3b_kepbenar_", 1:3))] * 100, by = list(model = H$model),
                 FUN = function(v) round(mean(v, na.rm = TRUE), 1))
print(kep, row.names = FALSE)
cat("\n== Rataan banyak daun 3Trees dan persentase hanya akar ==\n")
daun <- aggregate(H[, c(paste0("T3b_daun_", 1:3), paste0("T3c_daun_", 1:3))], by = list(model = H$model),
                  FUN = function(v) sprintf("%.1f (%d%%)", mean(v), round(100 * mean(v == 1))))
print(daun, row.names = FALSE)
cat("\n== 3-DRF: korelasi F1-F3, F2-F3, sd F, dan nodesize terpilih ==\n")
print(aggregate(H[, c("kor_F1F3", "kor_F2F3", "sd_F1", "sd_F2", "sd_F3")], by = list(model = H$model),
                FUN = function(v) round(mean(v), 3)), row.names = FALSE)
print(table(H$model, paste(H$ns, H$mtry)))
write.csv(tab_p, file.path(DIR_UJI30, "ringkasan_signifikan.csv"), row.names = FALSE)
cat("\nHasil tersimpan di", DIR_UJI30, "\n")
