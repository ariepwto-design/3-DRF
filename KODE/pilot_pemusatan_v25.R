# Pilot dampak pemusatan pada 3-DRF (v25)
# Membandingkan dua versi backfitting pada data, pembagian, dan seed yang sama dengan K1_v25:
#   versi "pusat"  : kode v25 (simulasi_3DRF_K1_v25.R baris 173-174), D_t = f_t - mean(f_t)
#   versi "tanpa"  : rancangan proposal (Pers. 3.21, 3.23, 3.25), D_t = f_t apa adanya
# Kondisi: ICC 0,1; rho 0,2; G 100; n 30; model M1, M2, M3; ulangan 1..N_ULANG; dua arah lipatan.
# Bawaan 2 ulangan: 2 x 2 arah x 3 model x 2 versi = 24 fit, ditambah 1 fit pemeriksaan.
# Satu proses (satu inti); DLL DRF dimuat ulang tanpa kompilasi, aman berjalan bersama Kajian 3.
# Jalankan di RStudio (server) dengan tombol Source, atau di terminal:
#   cd ~/3-DRF/KODE
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup Rscript pilot_pemusatan_v25.R > ~/3-DRF/HASIL/log_pilot_pemusatan_v25.txt 2>&1 &
# Kirim isi ~/3-DRF/HASIL/PILOT_PEMUSATAN_v25/pilot_pemusatan_v25.txt
VERSI_PILOT_P <- "2026-12-10a"
N_ULANG   <- 2
MODEL_UJI <- c("M1", "M2", "M3")

# 1. Pengaturan
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
BASIS_P <- if (.Platform$OS.type == "windows") "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF" else
  path.expand("~/3-DRF")
SEBAGAI_WORKER <- TRUE
SKRIP_PATH <- file.path(BASIS_P, "KODE", "simulasi_3DRF_K1_v25.R")
source(SKRIP_PATH)
muat_drf()
library(lme4)

DIR_P <- file.path(HASIL_DIR, "PILOT_PEMUSATAN_v25")
dir.create(DIR_P, showWarnings = FALSE, recursive = TRUE)
LAPOR_P <- file.path(DIR_P, "pilot_pemusatan_v25.txt")
unlink(LAPOR_P)
tulis <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = LAPOR_P, append = TRUE) }
tulis("== Pilot pemusatan 3-DRF v25 versi ", VERSI_PILOT_P, " | ", format(Sys.time()), " ==")
tulis("Kondisi: ICC 0,1; rho 0,2; G 100; n 30 | model: ", paste(MODEL_UJI, collapse = ", "),
      " | ulangan: 1-", N_ULANG, " | mtry: ", ATURAN_MTRY)

# 2. fit_3drf dengan pilihan pemusatan (salinan baris 137-201, ditambah catatan rata-rata)
fit_3drf_pilot <- function(data, x_vars, z_vars, pusatkan = TRUE,
                           group_var = "id_kelompok", y_var = "Y",
                           ntree = 100, mtry = NULL, nodesize = 50,
                           max_iter = 50, prec = 0.001, REML = TRUE, seed = 123) {
  vars <- c(y_var, x_vars, z_vars, group_var)
  dat <- data[complete.cases(data[, vars]), vars, drop = FALSE]
  dat[[group_var]] <- factor(dat[[group_var]])
  sets <- list(DRF1 = x_vars, DRF2 = z_vars, DRF3 = c(x_vars, z_vars))
  if (is.null(mtry)) mtry <- sapply(sets, function(v) mtry_aturan(length(v)))
  mtry <- rep_len(mtry, 3)
  nodesize <- rep_len(nodesize, 3)
  seed_komp <- seed + c(100, 200, 300)
  form_L <- as.formula(paste("Y_work ~", paste(c(x_vars, z_vars), collapse = " + "),
                             "+ (1 |", group_var, ")"))
  y <- dat[[y_var]]
  D <- matrix(0, nrow(dat), 3)
  hutan <- list(); D_simpan <- list(); riwayat_mse <- numeric(0)
  catatan <- list()
  mse_lama <- Inf
  konv <- FALSE
  for (l in seq_len(max_iter)) {
    dat$Y_work <- y - rowSums(D)
    mL <- lmer(form_L, data = dat, REML = REML)
    L <- as.numeric(predict(mL, re.form = NULL))
    rata_sisa_L <- mean(dat$Y_work - L)            # Aturan A: harus ~ 0
    h_l <- vector("list", 3)
    for (k in 1:3) {
      x_k <- dat[, sets[[k]], drop = FALSE]
      r <- y - L - rowSums(D[, -k, drop = FALSE])
      fit <- fit_drf(x_k, r, ntree, mtry[k], nodesize[k], seed_komp[k])
      p <- pred_drf(fit, x_k)
      rata_f <- mean(p)                             # Aturan B: harus sama dengan mean(r)
      pusat <- if (pusatkan) rata_f else 0
      D[, k] <- p - pusat
      h_l[[k]] <- list(model = fit, center = pusat, vars = sets[[k]])
      catatan[[length(catatan) + 1]] <- data.frame(iterasi = l, komponen = names(sets)[k],
        rata_sisa_L = rata_sisa_L, rata_r = mean(r), rata_f = rata_f)
    }
    hutan[[l]] <- h_l
    D_simpan[[l]] <- D
    mse <- mean((y - L - rowSums(D))^2)
    riwayat_mse <- c(riwayat_mse, mse)
    if (abs(mse - mse_lama) < prec) { konv <- TRUE; break }
    mse_lama <- mse
  }
  l_best <- which.min(riwayat_mse)
  dat$D_off <- rowSums(D_simpan[[l_best]])
  dat$Y <- dat[[y_var]]
  mod_E <- lmer(update(form_L, Y ~ . + offset(D_off)), data = dat, REML = REML)
  list(models = list(LMM = mod_E),
       hutan = hutan[[l_best]],
       best_iteration = l_best,
       n_iteration = length(riwayat_mse),
       converged = konv,
       riwayat_mse = riwayat_mse,
       catatan = do.call(rbind, catatan),
       vars = list(group = group_var),
       group_levels = levels(dat[[group_var]]))
}

jalankan_versi <- function(latih, uji, seed, pusatkan) {
  hp <- HP_3DRF
  hp$nodesize <- max(5, round(NS_FRAC * nrow(latih)))
  t0 <- Sys.time()
  h <- do.call(fit_3drf_pilot, c(list(data = latih, x_vars = X_VAR, z_vars = Z_VAR,
                                      pusatkan = pusatkan, seed = seed), hp))
  detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pred <- list(latih_m = predict_3drf(h, latih, re = FALSE), latih_c = predict_3drf(h, latih, re = TRUE),
               uji_m   = predict_3drf(h, uji,   re = FALSE), uji_c   = predict_3drf(h, uji,   re = TRUE))
  rk <- ringkas_lmer(h$models$LMM)
  list(h = h, pred = pred, kin = ukuran_kinerja(pred, latih, uji),
       est = c(rk$fixef, sigma2_u = rk$sigma2_u, sigma2_e = rk$sigma2_e), detik = detik)
}

siapkan_data <- function(id_kond, mc) {
  kond <- DESAIN[id_kond, ]
  data_XZ <- generate_XZ(G = kond$G, n = kond$n, rho = kond$rho, seed = SEED_XZ + 1000 * id_kond + mc)
  gen <- generate_Y(data_XZ, kond$model, kond$ICC, seed = SEED_Y + 1000 * id_kond + mc)
  lip <- split_within_cluster_2fold(gen$data, seed = SEED_FOLD + 1000 * id_kond + mc)
  list(dat = gen$data, arah = list(list(latih = lip$fold1, uji = lip$fold2),
                                   list(latih = lip$fold2, uji = lip$fold1)))
}

# 3. Pemeriksaan: salinan versi "pusat" harus identik dengan fit_3drf asli (jalankan_3DRF)
id1 <- which(DESAIN$model == MODEL_UJI[1] & DESAIN$ICC == 0.1 & DESAIN$rho == 0.2 &
             DESAIN$G == 100 & DESAIN$n == 30)
d1 <- siapkan_data(id1, 1)
latih1 <- d1$dat[d1$arah[[1]]$latih, ]; uji1 <- d1$dat[d1$arah[[1]]$uji, ]
s1 <- SEED_MODEL + 1000 * id1 + 10 * 1 + 1
t0 <- Sys.time()
asli <- suppressMessages(suppressWarnings(jalankan_3DRF(latih1, uji1, s1)))
dt_asli <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
salin <- suppressMessages(suppressWarnings(jalankan_versi(latih1, uji1, s1, TRUE)))
b0 <- max(abs(unlist(asli$pred) - unlist(salin$pred)))
tulis("\n(0) Pemeriksaan salinan: selisih maksimum prediksi fit_3drf asli vs salinan versi pusat = ",
      signif(b0, 3), if (b0 < 1e-10) "  -> SAMA (salinan sah)" else "  -> BERBEDA: hentikan dan kirim laporan ini")
tulis("    waktu satu fit: ", round(dt_asli, 1), " detik | perkiraan total: ",
      round(dt_asli * (2 * N_ULANG * length(MODEL_UJI) * 2) / 60, 1), " menit")

# 4. Perbandingan dua versi
kol_kin <- c("MSE", "PMSE", "clusMSE", "clusPMSE")
baris <- list(); log_rata <- list(); selisih <- list()
for (m in MODEL_UJI) {
  id_k <- which(DESAIN$model == m & DESAIN$ICC == 0.1 & DESAIN$rho == 0.2 & DESAIN$G == 100 & DESAIN$n == 30)
  for (mc in seq_len(N_ULANG)) {
    d <- siapkan_data(id_k, mc)
    for (a in 1:2) {
      latih <- d$dat[d$arah[[a]]$latih, ]; uji <- d$dat[d$arah[[a]]$uji, ]
      s <- SEED_MODEL + 1000 * id_k + 10 * mc + a
      v <- list(pusat = suppressMessages(suppressWarnings(jalankan_versi(latih, uji, s, TRUE))),
                tanpa = suppressMessages(suppressWarnings(jalankan_versi(latih, uji, s, FALSE))))
      for (nm in names(v)) {
        x <- v[[nm]]
        baris[[length(baris) + 1]] <- data.frame(model = m, mc = mc, arah = a, versi = nm,
          l_terpilih = x$h$best_iteration, n_iterasi = x$h$n_iteration,
          t(x$kin), t(setNames(x$est, paste0("est_", names(x$est)))),
          maks_rata_f = max(abs(x$h$catatan$rata_f)),
          maks_rata_sisa_L = max(abs(x$h$catatan$rata_sisa_L)),
          maks_beda_f_r = max(abs(x$h$catatan$rata_f - x$h$catatan$rata_r)),
          detik = x$detik, check.names = FALSE)
        log_rata[[length(log_rata) + 1]] <- cbind(model = m, mc = mc, arah = a, versi = nm, x$h$catatan)
      }
      P <- v$pusat; Tn <- v$tanpa
      n_sama <- min(length(P$h$riwayat_mse), length(Tn$h$riwayat_mse))
      selisih[[length(selisih) + 1]] <- data.frame(model = m, mc = mc, arah = a,
        l_sama = P$h$best_iteration == Tn$h$best_iteration,
        n_iter_sama = P$h$n_iteration == Tn$h$n_iteration,
        beda_maks_prediksi = max(abs(unlist(P$pred) - unlist(Tn$pred))),
        beda_maks_kinerja = max(abs(P$kin - Tn$kin)),
        beda_intersep = unname(P$est["(Intercept)"] - Tn$est["(Intercept)"]),
        beda_maks_koef_lain = max(abs(P$est[XZ_VAR] - Tn$est[XZ_VAR])),
        beda_maks_ragam = max(abs(P$est[c("sigma2_u", "sigma2_e")] - Tn$est[c("sigma2_u", "sigma2_e")])),
        beda_maks_mse_iterasi = max(abs(P$h$riwayat_mse[seq_len(n_sama)] - Tn$h$riwayat_mse[seq_len(n_sama)])))
      tulis(sprintf("%s mc%d arah%d selesai | beda prediksi %.2e | beda intersep %.2e",
                    m, mc, a, tail(selisih, 1)[[1]]$beda_maks_prediksi, tail(selisih, 1)[[1]]$beda_intersep))
    }
  }
}
hasil <- do.call(rbind, baris)
rata  <- do.call(rbind, log_rata)
beda  <- do.call(rbind, selisih)
write.csv(hasil, file.path(DIR_P, "hasil_per_versi.csv"), row.names = FALSE)
write.csv(rata,  file.path(DIR_P, "rata_per_iterasi.csv"), row.names = FALSE)
write.csv(beda,  file.path(DIR_P, "selisih_pusat_vs_tanpa.csv"), row.names = FALSE)

# 5. Ringkasan
op <- options(width = 200)
tulis("\n(1) Rata-rata selama iterasi (semua fit, semua komponen):")
tulis("    maks |rata sisa LMM| (Aturan A)        = ", signif(max(abs(rata$rata_sisa_L)), 3))
tulis("    maks |rata f - rata r| (Aturan B)      = ", signif(max(abs(rata$rata_f - rata$rata_r)), 3))
tulis("    maks |rata f| versi pusat (= pusat)    = ", signif(max(abs(rata$rata_f[rata$versi == "pusat"])), 3))
tulis("    maks |rata f| versi tanpa              = ", signif(max(abs(rata$rata_f[rata$versi == "tanpa"])), 3))
tulis("\n(2) Selisih versi pusat vs tanpa per fit:")
cat(capture.output(print(beda, digits = 3, row.names = FALSE)), sep = "\n")
cat(capture.output(print(beda, digits = 3, row.names = FALSE)), sep = "\n", file = LAPOR_P, append = TRUE)
tulis("\n(3) Kinerja dan estimasi per versi:")
kol_tampil <- c("model", "mc", "arah", "versi", "l_terpilih", "n_iterasi", kol_kin,
                "est_(Intercept)", "est_sigma2_u", "est_sigma2_e", "maks_rata_f", "detik")
cat(capture.output(print(hasil[, kol_tampil], digits = 5, row.names = FALSE)), sep = "\n")
cat(capture.output(print(hasil[, kol_tampil], digits = 5, row.names = FALSE)), sep = "\n",
    file = LAPOR_P, append = TRUE)
options(op)

maks_pred <- max(beda$beda_maks_prediksi); maks_int <- max(abs(beda$beda_intersep))
tulis("\n(4) KESIMPULAN")
tulis("    beda maksimum prediksi  = ", signif(maks_pred, 3))
tulis("    beda maksimum intersep  = ", signif(maks_int, 3))
tulis("    iterasi terpilih sama   = ", sum(beda$l_sama), " dari ", nrow(beda), " fit")
tulis(if (maks_pred < 1e-6 && maks_int < 1e-6 && all(beda$l_sama))
        "    -> TIDAK ADA DAMPAK: pemusatan hanya membuang sisa pembulatan; hasil sama dengan rancangan proposal" else
        "    -> ADA SELISIH: kirim laporan ini untuk dibahas")
tulis("\nBerkas: ", DIR_P, " | selesai ", format(Sys.time()))
