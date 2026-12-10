# Simulasi Kajian 1 v25: 3-DRF hasil tuning (Algoritma 2) dengan grid mtry {floor(p_t / 3), p_t}
# Data, pembagian, dan seed sama dengan K1_v24. Kandidat "p3" = floor(p_t / 3) (v24: "akar").
VERSI_SETEL <- "2026-12-08a"
if (!exists("WORKER_SETEL")) WORKER_SETEL <- FALSE

# Code 1. Pengaturan
SEBAGAI_WORKER <- TRUE
SKRIP_PATH  <- path.expand("~/3-DRF/KODE/simulasi_3DRF_K1_v25.R")
SKRIP_SETEL <- path.expand("~/3-DRF/KODE/simulasi_3DRF_setel_v25.R")
source(SKRIP_PATH)
muat_drf()

N_INTI_SETEL <- N_INTI_V25
N_MC_SETEL   <- 30
KANDIDAT <- expand.grid(ns = c(0.10, 0.20, 0.30, 0.40), mtry = c("p3", "p"), stringsAsFactors = FALSE)
MTRY_P   <- c(length(X_VAR), length(Z_VAR), length(XZ_VAR))
DIR_SETEL <- file.path(HASIL_DIR, "K1_v25_setel")
DIR_MC_SETEL <- file.path(DIR_SETEL, "mc")

# Code 2. Penyetelan dua tahap dengan validasi dalam (2-fold di dalam kelompok, dua arah)
fit_kand <- function(data, ns, mtry, seed) {
  hp <- HP_3DRF
  hp$nodesize <- max(5, round(ns * nrow(data)))
  hp$mtry <- if (mtry == "p") MTRY_P else NULL   # selain "p": mtry_aturan() = floor(p_t / 3)
  list(h = do.call(fit_3drf, c(list(data = data, x_vars = X_VAR, z_vars = Z_VAR, seed = seed), hp)),
       nodesize = hp$nodesize[1])
}

setel_3drf <- function(latih, seed) {
  lip <- split_within_cluster_2fold(latih, seed = seed + 7)
  tab <- do.call(rbind, lapply(seq_len(nrow(KANDIDAT)), function(k) {
    r <- lapply(1:2, function(b) {
      i1 <- if (b == 1) lip$fold1 else lip$fold2
      i2 <- setdiff(seq_len(nrow(latih)), i1)
      d1 <- latih[i1, ]; d2 <- latih[i2, ]
      f <- fit_kand(d1, KANDIDAT$ns[k], KANDIDAT$mtry[k], seed + 50 * k + b)$h
      e2 <- (d2$Y - predict_3drf(f, d2, TRUE))^2
      list(mse = mean((d1$Y - predict_3drf(f, d1, TRUE))^2), pmse = mean(e2),
           kel = tapply(e2, d2$id_kelompok, mean))
    })
    kel <- c(r[[1]]$kel, r[[2]]$kel)
    kel <- tapply(kel, names(kel), mean)
    data.frame(k = k, MSE = mean(c(r[[1]]$mse, r[[2]]$mse)), PMSE = mean(c(r[[1]]$pmse, r[[2]]$pmse)),
               SE = sd(kel) / sqrt(length(kel)))
  }))
  b <- which.min(tab$PMSE)
  phi1 <- tab$k[tab$PMSE <= tab$PMSE[b] + tab$SE[b]]
  rasio <- (tab$PMSE - tab$MSE) / tab$PMSE
  phi1[which.min(rasio[phi1])]
}

jalankan_3DRF_setel <- function(latih, uji, seed) {
  k <- setel_3drf(latih, seed)
  f <- fit_kand(latih, KANDIDAT$ns[k], KANDIDAT$mtry[k], seed)
  h <- f$h
  p <- function(d, re) predict_3drf(h, d, re = re)
  c(list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                     uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
         iterasi = h$best_iteration, n_iterasi = h$n_iteration,
         konvergen = as.numeric(h$converged), nodesize_DRF = f$nodesize,
         ns_pilih = KANDIDAT$ns[k], mtry_pilih = KANDIDAT$mtry[k]),
    ringkas_lmer(h$models$LMM))
}

# Code 3. Satu ulangan (seed sama dengan K1_v24)
satu_mc_setel <- function(kond, id_kond, mc) {
  data_XZ <- generate_XZ(G = kond$G, n = kond$n, rho = kond$rho, seed = SEED_XZ + 1000 * id_kond + mc)
  gen <- generate_Y(data_XZ, kond$model, kond$ICC, seed = SEED_Y + 1000 * id_kond + mc)
  dat <- gen$data
  lip <- split_within_cluster_2fold(dat, seed = SEED_FOLD + 1000 * id_kond + mc)
  arah <- list(list(lip$fold1, lip$fold2), list(lip$fold2, lip$fold1))
  do.call(rbind, lapply(1:2, function(a) {
    latih <- dat[arah[[a]][[1]], ]; uji <- dat[arah[[a]][[2]], ]
    t0 <- Sys.time()
    hs <- tryCatch(suppressMessages(suppressWarnings(
      jalankan_3DRF_setel(latih, uji, SEED_MODEL + 1000 * id_kond + 10 * mc + a))), error = function(e) e)
    detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (inherits(hs, "error")) {
      b <- data.frame(kond[FAKTOR], mc = mc, arah = a, metode = "3-DRF-setel", detik = detik,
                      galat = conditionMessage(hs), stringsAsFactors = FALSE)
    } else {
      est <- c(hs$fixef, sigma2_u = hs$sigma2_u, sigma2_e = hs$sigma2_e)
      names(est) <- paste0("est_", names(est))
      b <- data.frame(kond[FAKTOR], mc = mc, arah = a, metode = "3-DRF-setel",
                      t(ukuran_kinerja(hs$pred, latih, uji)), t(est),
                      MSE_u = mean((hs$u_hat[names(gen$u)] - gen$u)^2, na.rm = TRUE),
                      iterasi = hs$iterasi, n_iterasi = hs$n_iterasi, konvergen = hs$konvergen,
                      singular = hs$singular, nodesize_DRF = hs$nodesize_DRF,
                      ns_pilih = hs$ns_pilih, mtry_pilih = hs$mtry_pilih,
                      detik = detik, galat = NA_character_, check.names = FALSE, stringsAsFactors = FALSE)
    }
    for (k in setdiff(c(KOLOM_HASIL, "ns_pilih", "mtry_pilih"), names(b))) b[[k]] <- NA
    b[, c(KOLOM_HASIL, "ns_pilih", "mtry_pilih")]
  }))
}

kerjakan_setel <- function(j, tugas) {
  t <- tugas[j, ]
  if (file.exists(t$file)) return(NULL)
  h <- satu_mc_setel(DESAIN[t$i, ], t$i, t$mc)
  saveRDS(h, t$file)
  NULL
}

# Code 4. Jalankan paralel (melewati tugas yang sudah selesai)
if (!WORKER_SETEL) {
  cat("== simulasi_3DRF_setel versi", VERSI_SETEL, "==\n")
  dir.create(DIR_MC_SETEL, showWarnings = FALSE, recursive = TRUE)
  tugas <- expand.grid(mc = seq_len(N_MC_SETEL), i = seq_len(nrow(DESAIN)))[, c("i", "mc")]
  tugas$file <- file.path(DIR_MC_SETEL, sprintf("%s_mc%03d.rds", nama_kondisi(DESAIN[tugas$i, ]), tugas$mc))
  tugas <- tugas[!file.exists(tugas$file), ]
  tugas <- tugas[order(-DESAIN$G[tugas$i] * DESAIN$n[tugas$i]), ]
  cat(sprintf("Tugas: %d; belum selesai: %d; kandidat: %d\n", nrow(DESAIN) * N_MC_SETEL, nrow(tugas), nrow(KANDIDAT)))
  if (nrow(tugas)) {
    t0 <- Sys.time()
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")   # diwarisi worker baru
    cl <- parallel::makeCluster(N_INTI_SETEL)
    invisible(parallel::clusterCall(cl, function(p) {
      assign("WORKER_SETEL", TRUE, envir = globalenv()); source(p); batasi_blas(); NULL
    }, SKRIP_SETEL))
    log <- parallel::parLapplyLB(cl, seq_len(nrow(tugas)), function(j, tugas)
      tryCatch({ kerjakan_setel(j, tugas); "ok" },
               error = function(e) paste("GAGAL", basename(tugas$file[j]), conditionMessage(e))), tugas = tugas)
    gagal <- grep("^GAGAL", unlist(log), value = TRUE)
    if (length(gagal)) { cat("Tugas gagal:", length(gagal), "\n"); print(head(gagal, 20)) }
    parallel::stopCluster(cl)
    cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), "jam\n")
  }

  # Code 5. Gabung dengan K1_v25 (3-DRF default v25 + pembanding v24) dan ringkas
  setel <- do.call(rbind, lapply(list.files(DIR_MC_SETEL, full.names = TRUE), readRDS))
  write.csv(setel, file.path(DIR_SETEL, "hasil_mentah_setel.csv"), row.names = FALSE)
  k1 <- read.csv(file.path(OUTPUT_DIR, "hasil_mentah.csv"), check.names = FALSE)
  k1$ns_pilih <- NA; k1$mtry_pilih <- NA
  gab <- rbind(k1[, names(setel)], setel)
  gab$metode[gab$metode == "3-DRF"] <- "3-DRF-bawaan"
  write.csv(gab, file.path(DIR_SETEL, "hasil_gabungan.csv"), row.names = FALSE)

  cat("\nGalat 3-DRF-setel:", sum(!is.na(setel$galat)), "dari", nrow(setel), "\n")
  cat("\n== Kandidat terpilih ==\n")
  print(table(paste0(setel$ns_pilih * 100, "%_", setel$mtry_pilih)))
  ring <- aggregate(cbind(MSE, PMSE, clusMSE, clusPMSE, est_sigma2_e, MSE_u) ~ model + ICC + rho + G + n + metode,
                    gab[is.na(gab$galat), ], mean)
  write.csv(ring, file.path(DIR_SETEL, "ringkasan_kinerja_gabungan.csv"), row.names = FALSE)
  pes <- ring[ring$metode != "True-ME", ]
  pes$rank <- ave(pes$clusPMSE, pes$model, pes$ICC, pes$rho, pes$G, pes$n, FUN = rank)
  cat("\n== Rata-rata peringkat clusPMSE (6 metode) ==\n")
  print(round(tapply(pes$rank, pes$metode, mean), 3))
  cat("\n== Juara per model ==\n")
  print(table(pes$metode[pes$rank == 1], pes$model[pes$rank == 1]))
  cat("\n== Rata-rata clusPMSE per model ==\n")
  print(round(tapply(pes$clusPMSE, pes[, c("model", "metode")], mean), 3))
  cat("\n== sigma2_e dan selisih clusPMSE - clusMSE per metode ==\n")
  print(round(cbind(sigma2_e = tapply(pes$est_sigma2_e, pes$metode, mean),
                    selisih = tapply(pes$clusPMSE - pes$clusMSE, pes$metode, mean)), 3))
}
