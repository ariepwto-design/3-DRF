# Penerapan Algoritma 1 (3-DRF bawaan) dan Algoritma 3 (3-DRF tersetel) serta pembanding pada PISA 2025 Indonesia Kajian 1
VERSI_P <- "2026-12-08a"   # v25: 3-DRF dengan mtry floor(p_t / 3); pembanding dari PISA_PENERAPAN (v24)
if (!exists("WORKER_P")) WORKER_P <- FALSE

# Code 1. Pengaturan, fungsi, dan data (memakai fungsi simulasi K1_v24 dan Algoritma 3 apa adanya)
WORKER_A4 <- TRUE
source(path.expand("~/3-DRF/KODE/algoritma4_PISA_v25.R"))
SKRIP_P <- file.path(BASIS, "KODE", "penerapan_PISA_3DRF_v25.R")
DIR_P   <- file.path(BASIS, "HASIL", "PISA_PENERAPAN_v25")
DIR_P_V24 <- file.path(BASIS, "HASIL", "PISA_PENERAPAN")
R_CV    <- 10
N_INTI_P <- N_INTI_V25
N_PERM  <- 5
NAMA_FIXEF <- c("(Intercept)", XZ_VAR)
form_lmm <- as.formula(paste("Y ~", paste(XZ_VAR, collapse = " + "), "+ (1 | id_kelompok)"))
METODE_P <- c("LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF-bawaan", "3-DRF-setel")

fit_3drf_bawaan <- function(latih, seed) {
  hp <- HP_3DRF
  hp$nodesize <- max(5, round(NS_FRAC * nrow(latih)))
  list(h = do.call(fit_3drf, c(list(data = latih, x_vars = X_VAR, z_vars = Z_VAR, seed = seed), hp)),
       ns = NS_FRAC, mtry = "p3")
}
fit_3drf_setel <- function(latih, seed) {
  k <- setel_3drf(latih, seed)
  list(h = fit_kand(latih, KANDIDAT$ns[k], KANDIDAT$mtry[k], seed)$h, ns = KANDIDAT$ns[k], mtry = KANDIDAT$mtry[k])
}
FIT_DRF <- list(`3-DRF-bawaan` = fit_3drf_bawaan, `3-DRF-setel` = fit_3drf_setel)
FUNGSI_P <- list(LMM = jalankan_LMM, `3Trees` = jalankan_3Trees, `3Trees-RF` = jalankan_3TreesRF, MERF = jalankan_MERF)

ringkas_drf <- function(h) {
  r <- ringkas_lmer(h$models$LMM)
  imp <- do.call(rbind, lapply(1:3, function(k) {
    m <- h$hutan[[k]]$model$importance[, "IncNodePurity"]
    data.frame(komponen = paste0("DRF", k), peubah = names(m), MDI = m, NMDI = m / sum(m), row.names = NULL)
  }))
  list(fixef = r$fixef, sigma2_u = r$sigma2_u, sigma2_e = r$sigma2_e, singular = r$singular, kepentingan = imp,
       iterasi = h$best_iteration, konvergen = h$converged)
}

kep_permutasi <- function(h, uji, seed) {
  dasar <- mean((uji$Y - predict_3drf(h, uji, TRUE))^2)
  do.call(rbind, lapply(XZ_VAR, function(p) {
    set.seed(seed + match(p, XZ_VAR))
    s <- replicate(N_PERM, { d <- uji; d[[p]] <- sample(d[[p]]); mean((d$Y - predict_3drf(h, d, TRUE))^2) })
    data.frame(peubah = p, kenaikan_persen = 100 * (mean(s) / dasar - 1), sb = 100 * sd(s) / dasar)
  }))
}

# Code 2. Satu tugas: validasi silang within-cluster dua lipatan (dua arah) atau model data penuh
satu_tugas <- function(t) {
  t0 <- Sys.time()
  if (t$jenis == "cv") {
    lip <- split_within_cluster_2fold(dat_A4, seed = SEED_FOLD + t$rep)
    arah <- if (t$arah == 1) list(lip$fold1, lip$fold2) else list(lip$fold2, lip$fold1)
    latih <- dat_A4[arah[[1]], ]; uji <- dat_A4[arah[[2]], ]
    seed <- SEED_MODEL + 10 * t$rep + t$arah
    if (t$metode %in% names(FIT_DRF)) {
      f <- FIT_DRF[[t$metode]](latih, seed)
      p <- function(d, re) predict_3drf(f$h, d, re = re)
      pred <- list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE), uji_m = p(uji, FALSE), uji_c = p(uji, TRUE))
      kp <- if (t$rep == 1) kep_permutasi(f$h, uji, seed) else NULL
      ex <- list(ns = f$ns, mtry = f$mtry, iterasi = f$h$best_iteration, konvergen = f$h$converged, permutasi = kp)
    } else {
      hs <- FUNGSI_P[[t$metode]](latih, uji, seed)
      pred <- hs$pred; ex <- list()
    }
    list(tugas = t, kinerja = ukuran_kinerja(pred, latih, uji), ekstra = ex,
         detik = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  } else {
    seed <- SEED_MODEL
    if (t$metode %in% names(FIT_DRF)) {
      f <- FIT_DRF[[t$metode]](dat_A4, seed)
      out <- c(ringkas_drf(f$h), list(ns = f$ns, mtry = f$mtry))
    } else {
      hs <- FUNGSI_P[[t$metode]](dat_A4, dat_A4, seed)
      out <- list(fixef = hs$fixef, sigma2_u = hs$sigma2_u, sigma2_e = hs$sigma2_e)
    }
    list(tugas = t, penuh = out, detik = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }
}

berkas_tugas <- function(t) file.path(DIR_P, "tugas", sprintf("%s_%s_r%02d_a%d.rds", t$jenis, gsub("[^A-Za-z0-9]", "", t$metode), t$rep, t$arah))

kerjakan_P <- function(j, tugas) {
  t <- tugas[j, ]
  f <- berkas_tugas(t)
  if (file.exists(f)) return(NULL)
  h <- tryCatch(suppressMessages(suppressWarnings(satu_tugas(t))),
                error = function(e) list(tugas = t, galat = conditionMessage(e)))
  saveRDS(h, f)
  NULL
}

# Code 3. Jalankan paralel
if (!WORKER_P) {
  cat("== penerapan_PISA_3DRF versi", VERSI_P, "==\n")
  cat(sprintf("Data: %d siswa, %d sekolah; X = %d, Z = %d; R_CV = %d\n", nrow(dat_A4), length(SEKOLAH), length(X_VAR), length(Z_VAR), R_CV))
  dir.create(file.path(DIR_P, "tugas"), showWarnings = FALSE, recursive = TRUE)
  # v25: salin tugas pembanding (bukan 3-DRF) dari v24 sehingga hanya 3-DRF yang dijalankan
  f24 <- list.files(file.path(DIR_P_V24, "tugas"), pattern = "\\.rds$", full.names = TRUE)
  f24 <- f24[!grepl("3DRF", basename(f24))]
  if (!length(f24)) stop("Tugas pembanding v24 tidak ditemukan di ", file.path(DIR_P_V24, "tugas"))
  invisible(file.copy(f24, file.path(DIR_P, "tugas"), overwrite = FALSE))
  cat("Tugas pembanding v24 disalin:", length(f24), "\n")
  tugas <- rbind(
    data.frame(jenis = "penuh", metode = c("LMM", "3Trees", "3-DRF-bawaan", "3-DRF-setel"), rep = 0, arah = 0),
    expand.grid(jenis = "cv", metode = METODE_P, rep = seq_len(R_CV), arah = 1:2, stringsAsFactors = FALSE))
  tugas$berat <- ifelse(tugas$metode == "3-DRF-setel", 3, 1) + (tugas$jenis == "penuh")
  tugas <- tugas[order(-tugas$berat), ]
  tugas <- tugas[!file.exists(sapply(seq_len(nrow(tugas)), function(j) berkas_tugas(tugas[j, ]))), ]
  cat("Tugas belum selesai:", nrow(tugas), "\n")
  if (nrow(tugas)) {
    t0 <- Sys.time()
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
    cl <- parallel::makeCluster(min(N_INTI_P, nrow(tugas)))
    invisible(parallel::clusterCall(cl, function(p) { assign("WORKER_P", TRUE, envir = globalenv()); source(p); batasi_blas(); NULL }, SKRIP_P))
    invisible(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan_P, tugas = tugas))
    parallel::stopCluster(cl)
    cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), "jam\n")
  }

  # Code 4. Ringkasan
  hs <- lapply(list.files(file.path(DIR_P, "tugas"), full.names = TRUE), readRDS)
  galat <- Filter(function(h) !is.null(h$galat), hs)
  cat("Tugas berhasil:", length(hs) - length(galat), "; galat:", length(galat), "\n")
  for (g in galat) cat(" -", g$tugas$jenis, g$tugas$metode, g$tugas$rep, g$tugas$arah, ":", g$galat, "\n")
  hs <- Filter(function(h) is.null(h$galat), hs)

  cv <- do.call(rbind, lapply(Filter(function(h) h$tugas$jenis == "cv", hs), function(h)
    data.frame(metode = h$tugas$metode, rep = h$tugas$rep, arah = h$tugas$arah, t(h$kinerja), detik = h$detik)))
  write.csv(cv, file.path(DIR_P, "kinerja_cv_mentah.csv"), row.names = FALSE)
  ring <- do.call(rbind, lapply(split(cv, cv$metode), function(d) data.frame(
    metode = d$metode[1], n = nrow(d), MSE = mean(d$MSE), PMSE = mean(d$PMSE), clusMSE = mean(d$clusMSE),
    clusPMSE = mean(d$clusPMSE), sb_clusPMSE = sd(d$clusPMSE), selisih_uji_latih = mean(d$clusPMSE - d$clusMSE),
    menit = mean(d$detik) / 60)))
  ring <- ring[match(METODE_P, ring$metode), ]
  lmm <- cv[cv$metode == "LMM", c("rep", "arah", "clusPMSE")]
  ring$rasio_clusPMSE_LMM <- sapply(ring$metode, function(m) {
    d <- merge(cv[cv$metode == m, c("rep", "arah", "clusPMSE")], lmm, by = c("rep", "arah"))
    mean(d$clusPMSE.x / d$clusPMSE.y)
  })
  ring$menang_atas_LMM <- sapply(ring$metode, function(m) {
    d <- merge(cv[cv$metode == m, c("rep", "arah", "clusPMSE")], lmm, by = c("rep", "arah"))
    mean(d$clusPMSE.x < d$clusPMSE.y)
  })
  write.csv(ring, file.path(DIR_P, "ringkasan_kinerja.csv"), row.names = FALSE)
  cat("\n== Kinerja prediksi (validasi silang within-cluster 2 lipatan x", R_CV, "ulangan) ==\n")
  print(ring, digits = 4, row.names = FALSE)

  st <- do.call(rbind, lapply(Filter(function(h) h$tugas$jenis == "cv" && h$tugas$metode == "3-DRF-setel", hs), function(h)
    data.frame(ns = h$ekstra$ns, mtry = h$ekstra$mtry)))
  if (!is.null(st)) { cat("\n== Kandidat terpilih 3-DRF tersetel (CV) ==\n"); print(table(paste0(st$ns * 100, "%_", st$mtry))) }

  kp <- do.call(rbind, lapply(Filter(function(h) h$tugas$jenis == "cv" && !is.null(h$ekstra$permutasi), hs), function(h)
    cbind(metode = h$tugas$metode, arah = h$tugas$arah, h$ekstra$permutasi)))
  if (!is.null(kp)) {
    kp_r <- aggregate(kenaikan_persen ~ metode + peubah, kp, mean)
    kp_r <- kp_r[order(kp_r$metode, -kp_r$kenaikan_persen), ]
    kp_r$tingkat <- ifelse(kp_r$peubah %in% X_VAR, "siswa", "sekolah")
    write.csv(kp_r, file.path(DIR_P, "kepentingan_permutasi.csv"), row.names = FALSE)
    cat("\n== Kepentingan permutasi (kenaikan clusPMSE %, ulangan 1, rataan dua arah) ==\n")
    print(reshape(kp_r[, c("metode", "peubah", "kenaikan_persen")], idvar = "peubah", timevar = "metode", direction = "wide"),
          digits = 3, row.names = FALSE)
  }

  pn <- Filter(function(h) h$tugas$jenis == "penuh", hs)
  if (length(pn)) {
    fe <- do.call(cbind, lapply(pn, function(h) h$penuh$fixef))
    colnames(fe) <- sapply(pn, function(h) h$tugas$metode)
    ra <- do.call(rbind, lapply(pn, function(h) data.frame(metode = h$tugas$metode, sigma2_u = h$penuh$sigma2_u,
                                                           sigma2_e = h$penuh$sigma2_e)))
    ra$ICC <- ra$sigma2_u / (ra$sigma2_u + ra$sigma2_e)
    write.csv(data.frame(parameter = rownames(fe), fe, check.names = FALSE), file.path(DIR_P, "efek_tetap_penuh.csv"), row.names = FALSE)
    write.csv(ra, file.path(DIR_P, "komponen_ragam_penuh.csv"), row.names = FALSE)
    cat("\n== Efek tetap pada data penuh ==\n"); print(round(fe, 3))
    cat("\n== Komponen ragam pada data penuh ==\n"); print(ra, digits = 4, row.names = FALSE)
    for (h in Filter(function(h) !is.null(h$penuh$kepentingan), pn)) {
      k <- h$penuh$kepentingan
      write.csv(k, file.path(DIR_P, paste0("MDI_NMDI_", gsub("[^A-Za-z0-9]", "", h$tugas$metode), ".csv")), row.names = FALSE)
      cat("\n== MDI dan NMDI", h$tugas$metode, "(data penuh; kandidat", h$penuh$ns * 100, "%", h$penuh$mtry,
          "; iterasi", h$penuh$iterasi, ") ==\n")
      for (c in unique(k$komponen)) {
        d <- k[k$komponen == c, ]; d <- d[order(-d$NMDI), ]
        cat(c, ":", paste0(d$peubah, " (", round(d$NMDI, 3), ")", collapse = ", "), "\n")
      }
    }
  }
  cat("\nSemua hasil di:", DIR_P, "\n")
}
