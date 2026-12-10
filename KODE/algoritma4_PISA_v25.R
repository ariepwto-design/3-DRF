# Algoritma 3 naskah (uji komponen 3-DRF, pembagian sekolah berulang) pada PISA 2025 Indonesia, PV1MATH
# v25: 3-DRF dengan mtry floor(p_t / 3); hasil di PISA_ALG4_v25
VERSI_A4 <- "2026-12-08a"
if (!exists("WORKER_A4")) WORKER_A4 <- FALSE

# Code 1. Pengaturan
BASIS    <- if (.Platform$OS.type == "windows") "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF" else path.expand("~/3-DRF")
SKRIP_A4 <- file.path(BASIS, "KODE", "algoritma4_PISA_v25.R")
DATA_A4  <- file.path(BASIS, "DATA", "EXCEL_KAJIAN_1.csv")
DIR_A4   <- file.path(BASIS, "HASIL", "PISA_ALG4_v25")
DIR_A4_V24 <- file.path(BASIS, "HASIL", "PISA_ALG4")
R_SPLIT  <- 30
N_INTI_A4 <- min(30, as.integer(Sys.getenv("N_INTI", "30")))   # paling banyak 30 pembagian
SEED_A4  <- 2026
FAKTOR_LMER <- c("SCHLTYPE", "SCHSEL")

WORKER_SETEL <- TRUE
source(file.path(BASIS, "KODE", "simulasi_3DRF_setel_v25.R"))

X_VAR  <- c("ST004D01T", "ENGSCIPR", "CURIO", "ENPROBS", "COGABIL", "SELFREG", "ESCS",
            "REPEAT", "SKIPPING", "AGE", "GRADE")
Z_VAR  <- c("MEAN_ESCS", "MEAN_SELFREG", "CLSIZE", "PROATCE", "SCHLTYPE", "SCHSEL",
            "SCHSIZE_Q", "STRATIO_Q", "EDULEAD", "EDUSHORT", "NEGSCLIM", "STAFFSHORT")
XZ_VAR <- c(X_VAR, Z_VAR)
MTRY_P <- c(length(X_VAR), length(Z_VAR), length(XZ_VAR))
PAKAI_LMERTEST <- requireNamespace("lmerTest", quietly = TRUE)

# Code 2. Data
if (!file.exists(DATA_A4)) stop("Data tidak ditemukan: ", DATA_A4)
dat_A4 <- read.csv(DATA_A4)
dat_A4$Y <- dat_A4$PV1MATH
dat_A4$id_kelompok <- dat_A4$CNTSCHID
dat_A4 <- dat_A4[complete.cases(dat_A4[, c("Y", "id_kelompok", XZ_VAR)]), c("Y", "id_kelompok", XZ_VAR)]
SEKOLAH <- sort(unique(dat_A4$id_kelompok))

# Code 3. Satu pembagian sekolah
istilah_L <- function() paste(ifelse(XZ_VAR %in% FAKTOR_LMER, paste0("factor(", XZ_VAR, ")"), XZ_VAR), collapse = " + ")

tabel_coef <- function(m) {
  s <- summary(m)$coefficients
  p <- if ("Pr(>|t|)" %in% colnames(s)) s[, "Pr(>|t|)"] else 2 * pnorm(-abs(s[, "t value"]))
  data.frame(parameter = rownames(s), est = s[, "Estimate"], se = s[, "Std. Error"], p = p, row.names = NULL)
}

ragam <- function(m) {
  vc <- as.data.frame(lme4::VarCorr(m))
  c(sigma2_u = vc$vcov[vc$grp != "Residual"][1], sigma2_e = sigma(m)^2)
}

satu_split <- function(r) {
  set.seed(SEED_A4 + r)
  g_S <- sample(SEKOLAH, floor(length(SEKOLAH) / 2))
  D_S <- dat_A4[dat_A4$id_kelompok %in% g_S, ]
  D_E <- dat_A4[!dat_A4$id_kelompok %in% g_S, ]
  t0 <- Sys.time()
  seed_r <- SEED_A4 + 1000 * r
  k <- setel_3drf(D_S, seed_r)
  f <- fit_kand(D_S, KANDIDAT$ns[k], KANDIDAT$mtry[k], seed_r)$h
  W <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)
  colnames(W) <- c("F1", "F2", "F3")
  D_E <- cbind(D_E, W)
  fit_lmer <- if (PAKAI_LMERTEST) lmerTest::lmer else lme4::lmer
  form_W <- as.formula(paste("Y ~", istilah_L(), "+ F1 + F2 + F3 + (1 | id_kelompok)"))
  form_0 <- as.formula(paste("Y ~", istilah_L(), "+ (1 | id_kelompok)"))
  m_W <- fit_lmer(form_W, data = D_E, REML = TRUE)
  m_0 <- lme4::lmer(form_0, data = D_E, REML = TRUE)
  list(r = r, koef = cbind(r = r, tabel_coef(m_W)),
       ragam = data.frame(r = r, t(ragam(m_W)), sigma2_u_LMM = ragam(m_0)[1], sigma2_e_LMM = ragam(m_0)[2],
                          singular = lme4::isSingular(m_W), n_S = nrow(D_S), n_E = nrow(D_E),
                          G_S = length(g_S), G_E = length(SEKOLAH) - length(g_S),
                          ns_pilih = KANDIDAT$ns[k], mtry_pilih = KANDIDAT$mtry[k],
                          iterasi = f$best_iteration, konvergen = f$converged,
                          mtry_1 = f$settings$mtry[1], mtry_2 = f$settings$mtry[2], mtry_3 = f$settings$mtry[3],
                          detik = as.numeric(difftime(Sys.time(), t0, units = "secs")), row.names = NULL),
       cor_W = cor(W))
}

kerjakan_A4 <- function(r) {
  f <- file.path(DIR_A4, "split", sprintf("split_%03d.rds", r))
  if (file.exists(f)) return(NULL)
  h <- tryCatch(suppressMessages(satu_split(r)), error = function(e) list(r = r, galat = conditionMessage(e)))
  saveRDS(h, f)
  NULL
}

# Code 4. Jalankan paralel (melewati pembagian yang sudah selesai)
if (!WORKER_A4) {
  cat("== algoritma4_PISA versi", VERSI_A4, "==\n")
  cat(sprintf("Data: %d siswa, %d sekolah; X = %d, Z = %d; lmerTest: %s\n",
              nrow(dat_A4), length(SEKOLAH), length(X_VAR), length(Z_VAR), PAKAI_LMERTEST))
  dir.create(file.path(DIR_A4, "split"), showWarnings = FALSE, recursive = TRUE)
  sisa <- Filter(function(r) !file.exists(file.path(DIR_A4, "split", sprintf("split_%03d.rds", r))), seq_len(R_SPLIT))
  cat("Pembagian belum selesai:", length(sisa), "dari", R_SPLIT, "\n")
  if (length(sisa)) {
    t0 <- Sys.time()
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
    cl <- parallel::makeCluster(min(N_INTI_A4, length(sisa)))
    invisible(parallel::clusterCall(cl, function(p) { assign("WORKER_A4", TRUE, envir = globalenv()); source(p); batasi_blas(); NULL }, SKRIP_A4))
    invisible(parallel::parLapplyLB(cl, sisa, kerjakan_A4))
    parallel::stopCluster(cl)
    cat("Selesai dalam", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), "jam\n")
  }

  # Code 5. Ringkasan Rencana 1 (pembagian pertama) dan Rencana 2 (R pembagian)
  hs <- lapply(list.files(file.path(DIR_A4, "split"), full.names = TRUE), readRDS)
  galat <- Filter(function(h) !is.null(h$galat), hs)
  hs <- Filter(function(h) is.null(h$galat), hs)
  cat("Pembagian berhasil:", length(hs), "; galat:", length(galat), "\n")
  if (length(galat)) print(sapply(galat, function(h) paste(h$r, h$galat)))
  koef <- do.call(rbind, lapply(hs, `[[`, "koef"))
  rg   <- do.call(rbind, lapply(hs, `[[`, "ragam"))
  write.csv(koef, file.path(DIR_A4, "koefisien_per_split.csv"), row.names = FALSE)
  write.csv(rg, file.path(DIR_A4, "ragam_per_split.csv"), row.names = FALSE)

  r1 <- min(koef$r)
  rencana1 <- koef[koef$r == r1, -1]
  rencana1$selang_bawah <- rencana1$est - qnorm(0.975) * rencana1$se
  rencana1$selang_atas  <- rencana1$est + qnorm(0.975) * rencana1$se
  write.csv(rencana1, file.path(DIR_A4, "rencana1.csv"), row.names = FALSE)

  rencana2 <- do.call(rbind, lapply(split(koef, koef$parameter), function(d) data.frame(
    parameter = d$parameter[1], R = nrow(d), rataan = mean(d$est), sb_antarsplit = sd(d$est),
    rataan_se = mean(d$se), persentil_2.5 = unname(quantile(d$est, 0.025)),
    persentil_97.5 = unname(quantile(d$est, 0.975)),
    p_gabung = min(1, 2 * median(d$p)), prop_nyata = mean(d$p < 0.05))))
  rencana2 <- rencana2[match(unique(koef$parameter), rencana2$parameter), ]
  write.csv(rencana2, file.path(DIR_A4, "rencana2.csv"), row.names = FALSE)

  ring_rg <- data.frame(ukuran = c("sigma2_u", "sigma2_e", "sigma2_u_LMM", "sigma2_e_LMM"),
                        rencana1 = unlist(rg[rg$r == r1, c("sigma2_u", "sigma2_e", "sigma2_u_LMM", "sigma2_e_LMM")]),
                        rataan_R = colMeans(rg[, c("sigma2_u", "sigma2_e", "sigma2_u_LMM", "sigma2_e_LMM")]),
                        sb_R = apply(rg[, c("sigma2_u", "sigma2_e", "sigma2_u_LMM", "sigma2_e_LMM")], 2, sd))
  write.csv(ring_rg, file.path(DIR_A4, "ringkasan_ragam.csv"), row.names = FALSE)

  cat("\n== Rencana 1 (pembagian", r1, "): komponen nonlinier ==\n")
  print(rencana1[rencana1$parameter %in% c("F1", "F2", "F3"), ], digits = 4, row.names = FALSE)
  cat("\n== Rencana 2 (", length(hs), "pembagian): komponen nonlinier ==\n")
  print(rencana2[rencana2$parameter %in% c("F1", "F2", "F3"), ], digits = 4, row.names = FALSE)
  cat("\n== Komponen ragam (diagnostik: sigma2_u dengan F vs LMM tanpa F) ==\n")
  print(ring_rg, digits = 4, row.names = FALSE)
  cat("\n== Kandidat terpilih Algoritma 3 di D_S ==\n")
  print(table(paste0(rg$ns_pilih * 100, "%_", rg$mtry_pilih)))
  cat("mtry DRF1-DRF3 yang dipakai:\n"); print(table(paste(rg$mtry_1, rg$mtry_2, rg$mtry_3)))
  cat("\nRata-rata waktu per pembagian:", round(mean(rg$detik) / 60, 1), "menit; konvergen:",
      sum(rg$konvergen), "dari", nrow(rg), "; singular:", sum(rg$singular), "\n")
  cat("\n== Korelasi F1-F3 pada D_E (rataan antarsplit) ==\n")
  print(round(Reduce(`+`, lapply(hs, `[[`, "cor_W")) / length(hs), 3))
  cat("\nSemua hasil di:", DIR_A4, "\n")
}
