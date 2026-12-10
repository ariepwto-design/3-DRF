# Simulasi Kajian 1 v25: 3-DRF dengan mtry = floor(p_t / 3); pembanding diambil dari K1_v24
# Perbedaan dengan simulasi_3DRF_K1_30ulangan.R (v24):
#   (1) mtry bawaan DRF1-DRF3 mengikuti mtry_aturan() di pengaturan_v25.R (floor(p_t / 3));
#   (2) hanya 3-DRF yang dijalankan; data, pembagian, dan seed sama dengan v24;
#   (3) hasil di K1_v25; ringkasan menggabungkan 3-DRF v25 dengan pembanding K1_v24;
#   (4) BLAS satu thread per worker, tugas terberat dijalankan lebih dulu.
VERSI <- "2026-12-08a"
cat("== simulasi_3DRF versi", VERSI, "(v25) ==\n")
if (!exists("SEBAGAI_WORKER")) SEBAGAI_WORKER <- FALSE

# Code 1. Pengaturan

# Lokasi folder
BASIS <- if (.Platform$OS.type == "windows") "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF" else
  path.expand("~/3-DRF")   # server IPB
SKRIP_PATH_BAWAAN <- file.path(BASIS, "KODE", "simulasi_3DRF_K1_v25.R")
source(file.path(BASIS, "KODE", "pengaturan_v25.R"))
HASIL_DIR <- file.path(BASIS, "HASIL")
DRF_DIR   <- file.path(BASIS, "DRF")
DRF_LIB   <- "DRFreg.so"

# Komputasi
N_INTI <- N_INTI_V25
N_MC   <- 30
ANALISIS_SAJA <- FALSE

# Desain faktorial: 3 x 2 x 2 x 2 x 3 = 72 skenario
DESAIN <- expand.grid(
  model = c("M1", "M2", "M3"),
  ICC   = c(0.10, 0.60),
  rho   = c(0.20, 0.80),
  G     = c(100, 300),
  n     = c(30, 60, 100),
  stringsAsFactors = FALSE
)
FAKTOR <- c("model", "ICC", "rho", "G", "n")
MODEL_SEMUA <- c("True-ME", "LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF")
MODEL_DIJALANKAN <- "3-DRF"   # v25: hanya 3-DRF; pembanding dari K1_v24
SEED_XZ <- 123; SEED_Y <- 456; SEED_FOLD <- 789; SEED_MODEL <- 1000

# Hyperparameter
NS_FRAC     <- 0.05   # nodesize 3-DRF dan MERF: 5% data latih (min 5)
HP_3DRF     <- list(ntree = 100, mtry = NULL, max_iter = 50, prec = 0.001)
HP_3TREESRF <- list(num.trees = 100, min.node.size = 5, max.depth = 3,
                    max_iter = 50, prec = 0.001)
HP_3TREES   <- list(niter = 50)
HP_MERF     <- list(iter = 50, ntree = 100, delta = 0.001)

# Lokasi skrip (dipakai worker paralel)
if (!SEBAGAI_WORKER) {
  SKRIP_PATH <- SKRIP_PATH_BAWAAN
  lokasi <- tryCatch(normalizePath(sys.frame(1)$ofile, winslash = "/"), error = function(e) NULL)
  if (!is.null(lokasi) && file.exists(lokasi)) SKRIP_PATH <- lokasi
  if (!file.exists(SKRIP_PATH)) {
    stop("Skrip tidak ditemukan di SKRIP_PATH: ", SKRIP_PATH,
         "\nJalankan dengan tombol Source, atau isi SKRIP_PATH_BAWAAN dengan lokasi file ini.")
  }
}
OUTPUT_DIR <- file.path(HASIL_DIR, "K1_v25")
DIR_V24    <- file.path(HASIL_DIR, "K1_v24")
if (!SEBAGAI_WORKER) cat("Skrip:", SKRIP_PATH, "\nFolder hasil:", OUTPUT_DIR, "\n")

# Paket dan fungsi DRF regresi
suppressPackageStartupMessages({
  library(MASS)
  library(ranger)
  library(Mix3Trees)
  library(LongituRF)
})
source(file.path(dirname(SKRIP_PATH), "DRF_regresi.R"))
library(lme4)
library(rpart)

# Code 2. Parameter sejati dan pembangkitan data

X_VAR  <- paste0("X", 1:4)
Z_VAR  <- paste0("Z", 1:3)
XZ_VAR <- c(X_VAR, Z_VAR)
NAMA_FIXEF <- c("(Intercept)", XZ_VAR)
BETA_BENAR  <- c(5, 4, 0, 2, 2)
GAMMA_BENAR <- c(2, 0, 2)
SIGMA2_E    <- 9

latent_rho <- function(n, p, rho) {
  R <- matrix(rho, p, p); diag(R) <- 1
  MASS::mvrnorm(n, rep(0, p), R)
}

generate_XZ <- function(G, n, rho, seed) {
  set.seed(seed)
  X <- cbind(latent_rho(G * n, 3, rho), rbinom(G * n, 1, 0.5))
  Z <- cbind(latent_rho(G, 2, rho), rbinom(G, 1, 0.5))
  colnames(X) <- X_VAR; colnames(Z) <- Z_VAR
  data.frame(id_kelompok = rep(seq_len(G), each = n), X,
             Z[rep(seq_len(G), each = n), , drop = FALSE], row.names = NULL)
}

generate_Y <- function(data, model, ICC, seed) {
  set.seed(seed)
  G <- length(unique(data$id_kelompok))
  sigma2_u <- SIGMA2_E * ICC / (1 - ICC)
  u_group <- rnorm(G, 0, sqrt(sigma2_u))
  u <- u_group[match(data$id_kelompok, unique(data$id_kelompok))]
  eta <- BETA_BENAR[1] + as.matrix(data[, X_VAR]) %*% BETA_BENAR[-1] +
    as.matrix(data[, Z_VAR]) %*% GAMMA_BENAR
  ambang <- 2 * (data$X1 > 0) + 3 * (data$Z1 > 0) - 3 * (data$X1 > 0) * (data$Z1 > 0)
  if (model == "M2") {
    eta <- eta + ambang
  } else if (model == "M3") {
    eta <- eta + ambang + 0.5 * data$X3^2 + 2 * sin(data$X3)
  } else if (model != "M1") stop("Model harus M1, M2, atau M3.")
  data$DGP <- model
  data$Y <- as.numeric(eta) + u + rnorm(nrow(data), 0, sqrt(SIGMA2_E))
  list(data = data,
       u = setNames(u_group, unique(data$id_kelompok)),
       benar = c(setNames(c(BETA_BENAR, GAMMA_BENAR), NAMA_FIXEF),
                 sigma2_u = sigma2_u, sigma2_e = SIGMA2_E))
}

split_within_cluster_2fold <- function(data, group_var = "id_kelompok", seed = 123) {
  set.seed(seed)
  f1 <- unlist(lapply(split(seq_len(nrow(data)), data[[group_var]]),
                      function(i) { i <- sample(i); i[seq_len(floor(length(i) / 2))] }))
  list(fold1 = sort(f1), fold2 = setdiff(seq_len(nrow(data)), f1))
}

# Code 3. Fungsi 3-DRF

fit_drf <- function(x, r, ntree, mtry, nodesize, seed) {
  set.seed(seed)
  DRF.default(x = x, y = r, ntree = ntree, mtry = mtry,
              nodesize = nodesize, keep.forest = TRUE)
}

pred_drf <- function(fit, newdata) as.numeric(predict(fit, newdata = newdata))

fit_3drf <- function(data, x_vars, z_vars, group_var = "id_kelompok", y_var = "Y",
                     ntree = 100, mtry = NULL, nodesize = 50,
                     max_iter = 50, prec = 0.001, REML = TRUE, seed = 123) {
  if (!exists("DRF_DLL", envir = globalenv()) || !is.loaded("regRF", PACKAGE = DRF_DLL)) {
    stop("DRF regresi belum dimuat. Jalankan siapkan_drf() terlebih dahulu.")
  }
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

  # Inisialisasi: D1 = D2 = D3 = 0
  y <- dat[[y_var]]
  D <- matrix(0, nrow(dat), 3)
  hutan <- list(); D_simpan <- list(); riwayat_mse <- numeric(0)
  mse_lama <- Inf
  konv <- FALSE
  # Iterasi backfitting
  for (l in seq_len(max_iter)) {
    # Bagian linear (LMM)
    dat$Y_work <- y - rowSums(D)
    mL <- lmer(form_L, data = dat, REML = REML)
    L <- as.numeric(predict(mL, re.form = NULL))
    # DRF1 (X), DRF2 (Z), DRF3 (X, Z) pada sisaan parsial
    h_l <- vector("list", 3)
    for (k in 1:3) {
      x_k <- dat[, sets[[k]], drop = FALSE]
      r <- y - L - rowSums(D[, -k, drop = FALSE])
      fit <- fit_drf(x_k, r, ntree, mtry[k], nodesize[k], seed_komp[k])
      p <- pred_drf(fit, x_k); pusat <- mean(p)
      D[, k] <- p - pusat
      h_l[[k]] <- list(model = fit, center = pusat, vars = sets[[k]])
    }
    hutan[[l]] <- h_l
    D_simpan[[l]] <- D
    # MSE dan kriteria berhenti
    mse <- mean((y - L - rowSums(D))^2)
    riwayat_mse <- c(riwayat_mse, mse)
    if (abs(mse - mse_lama) < prec) { konv <- TRUE; break }
    mse_lama <- mse
  }
  # Iterasi terpilih: MSE terkecil
  l_best <- which.min(riwayat_mse)

  # Model akhir: LMM dengan D1 + D2 + D3 sebagai offset
  dat$D_off <- rowSums(D_simpan[[l_best]])
  dat$Y <- dat[[y_var]]
  mod_E <- lmer(update(form_L, Y ~ . + offset(D_off)), data = dat, REML = REML)

  list(models = list(LMM = mod_E),
       hutan = hutan[[l_best]],
       best_iteration = l_best,
       n_iteration = length(riwayat_mse),
       converged = konv,
       settings = list(mtry = setNames(mtry, names(sets)), nodesize = setNames(nodesize, names(sets)),
                       aturan_mtry = ATURAN_MTRY),
       vars = list(group = group_var),
       group_levels = levels(dat[[group_var]]))
}

predict_3drf <- function(object, newdata, re = TRUE) {
  g <- object$vars$group
  newdata[[g]] <- factor(newdata[[g]], levels = object$group_levels)
  D <- 0
  for (h in object$hutan) {
    D <- D + (pred_drf(h$model, newdata[, h$vars, drop = FALSE]) - h$center)
  }
  newdata$D_off <- D
  as.numeric(predict(object$models$LMM, newdata = newdata,
                     re.form = if (re) NULL else NA, allow.new.levels = TRUE))
}

# Code 4. Model pembanding

ringkas_lmer <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  re <- lme4::ranef(fit)[[1]]
  fe <- lme4::fixef(fit)
  list(fixef = setNames(fe[NAMA_FIXEF], NAMA_FIXEF),
       sigma2_u = vc$vcov[vc$grp != "Residual"][1],
       sigma2_e = sigma(fit)^2,
       u_hat = setNames(re[, 1], rownames(re)),
       singular = as.numeric(lme4::isSingular(fit)))
}

form_lmm <- as.formula(paste("Y ~", paste(XZ_VAR, collapse = " + "), "+ (1 | id_kelompok)"))

jalankan_LMM <- function(latih, uji, seed) {
  fit <- lme4::lmer(form_lmm, data = latih, REML = TRUE)
  p <- function(d, re) as.numeric(predict(fit, newdata = d, re.form = if (re) NULL else NA,
                                          allow.new.levels = TRUE))
  c(list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                     uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
         iterasi = NA_integer_),
    ringkas_lmer(fit))
}

# True-ME: LMM yang mengetahui bentuk fungsi sebenarnya (patokan)
form_true <- function(model) {
  ambang <- c("I(1 * (X1 > 0))", "I(1 * (Z1 > 0))", "I(1 * (X1 > 0) * (Z1 > 0))")
  tambah <- switch(model, M1 = character(0), M2 = ambang, M3 = c(ambang, "I(X3^2)", "sin(X3)"))
  as.formula(paste("Y ~", paste(c(XZ_VAR, tambah), collapse = " + "), "+ (1 | id_kelompok)"))
}

jalankan_TrueME <- function(latih, uji, seed) {
  fit <- lme4::lmer(form_true(latih$DGP[1]), data = latih, REML = TRUE)
  p <- function(d, re) as.numeric(predict(fit, newdata = d, re.form = if (re) NULL else NA,
                                          allow.new.levels = TRUE))
  c(list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                     uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
         iterasi = NA_integer_),
    ringkas_lmer(fit))
}

jalankan_3Trees <- function(latih, uji, seed) {
  buat <- function(d) data.frame(Y = d$Y, gr = factor(d$id_kelompok), d[, XZ_VAR])
  tr <- buat(latih); te <- buat(uji)
  te$gr <- factor(te$gr, levels = levels(tr$gr))
  set.seed(seed)
  fit <- Mix3Trees::fit3Trees(Y = tr$Y, X = tr[, XZ_VAR], gr = tr$gr,
                              covLin = XZ_VAR, covT1 = X_VAR, covT2 = Z_VAR, covT3 = XZ_VAR,
                              niter = HP_3TREES$niter, re_form = "(1|gr)",
                              selective.inference = FALSE)
  p <- function(d, re) as.numeric(predictT3(mod3T = fit, newdata = d, re = re))
  c(list(pred = list(latih_m = p(tr, FALSE), latih_c = p(tr, TRUE),
                     uji_m = p(te, FALSE), uji_c = p(te, TRUE)),
         iterasi = NA_integer_),
    ringkas_lmer(fit$mod.final))
}

fit_3trees_rf <- function(data, num.trees, min.node.size, max.depth,
                          max_iter, prec, seed) {
  y <- data$Y; n <- length(y)
  data$gr <- factor(data$id_kelompok)
  sets <- list(T1 = X_VAR, T2 = Z_VAR, T3 = XZ_VAR)
  f_L <- as.formula(paste("Y_pres ~", paste(XZ_VAR, collapse = " + "), "+ (1 | gr)"))

  rf_fit <- function(vars, k) {
    ranger::ranger(x = data[, vars, drop = FALSE], y = data$Y_pres,
                   num.trees = num.trees, min.node.size = min.node.size,
                   max.depth = max.depth, mtry = max(1, floor(sqrt(length(vars)))),
                   seed = seed + k, num.threads = 1)
  }

  YhatT <- matrix(mean(y) / 3, n, 3)
  YhatL <- predict(lm(as.formula(paste("Y ~", paste(XZ_VAR, collapse = " + "))), data = data))
  mse <- mse_best <- Inf; t <- 0; best <- NULL
  repeat {
    mse_old <- mse
    data$Y_pres <- y - rowSums(YhatT)
    mod_L <- suppressMessages(lme4::lmer(f_L, data = data, REML = FALSE))
    YhatL <- predict(mod_L, re.form = NULL)
    forest <- vector("list", 3)
    for (k in 1:3) {
      data$Y_pres <- y - YhatL - rowSums(YhatT[, -k, drop = FALSE])
      forest[[k]] <- rf_fit(sets[[k]], k)
      YhatT[, k] <- predict(forest[[k]], data = data[, sets[[k]], drop = FALSE])$predictions
    }
    mse <- mean((y - YhatL - rowSums(YhatT))^2)
    t <- t + 1
    if (mse < mse_best) { mse_best <- mse; best <- forest; t_best <- t }
    if (abs(mse_old - mse) <= prec || t >= max_iter) break
  }

  idx <- sapply(1:3, function(k) {
    pa <- predict(best[[k]], data = data[, sets[[k]], drop = FALSE], predict.all = TRUE)$predictions
    which.min(colMeans((pa - y)^2))
  })
  simpul <- function(d, k) {
    predict(best[[k]], data = d[, sets[[k]], drop = FALSE],
            type = "terminalNodes")$predictions[, idx[k]]
  }
  lev <- lapply(1:3, function(k) sort(unique(simpul(data, k))))
  buat_faktor <- function(d) {
    for (k in 1:3) d[[paste0("Tree", k)]] <- factor(simpul(d, k), levels = lev[[k]])
    d
  }
  data2 <- buat_faktor(data)
  terms_tree <- paste0("Tree", 1:3)[sapply(lev, length) > 1]
  f_E <- as.formula(paste("Y ~", paste(c(XZ_VAR, terms_tree), collapse = " + "), "+ (1 | gr)"))
  mod_E <- suppressMessages(lme4::lmer(f_E, data = data2, REML = TRUE))
  list(model = mod_E, forest = best, idx = idx, buat_faktor = buat_faktor,
       iterasi = t_best, n_iter = t)
}

jalankan_3TreesRF <- function(latih, uji, seed) {
  h <- do.call(fit_3trees_rf, c(list(data = latih, seed = seed), HP_3TREESRF))
  p <- function(d, re) {
    d$gr <- factor(d$id_kelompok, levels = levels(factor(latih$id_kelompok)))
    as.numeric(predict(h$model, newdata = h$buat_faktor(d),
                       re.form = if (re) NULL else NA, allow.new.levels = TRUE))
  }
  c(list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                     uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
         iterasi = h$iterasi),
    ringkas_lmer(h$model))
}

# LongituRF::MERF tanpa perubahan algoritma; nodesize diteruskan ke randomForest
buat_MERF_ns <- function(nodesize) {
  f <- LongituRF::MERF
  e <- new.env(parent = environment(f))
  e$randomForest <- function(...) randomForest::randomForest(..., nodesize = nodesize)
  environment(f) <- e
  f
}

jalankan_MERF <- function(latih, uji, seed) {
  ns <- max(5, round(NS_FRAC * nrow(latih)))
  set.seed(seed)
  X_tr <- as.matrix(latih[, XZ_VAR]); id_tr <- latih$id_kelompok
  fit <- buat_MERF_ns(ns)(X = X_tr, Y = latih$Y, id = id_tr,
                         Z = matrix(1, nrow(latih), 1),
                         iter = HP_MERF$iter, ntree = HP_MERF$ntree,
                         time = rep(1, nrow(latih)), sto = "none",
                         delta = HP_MERF$delta)
  b <- as.numeric(fit$random_effects)
  names(b) <- as.character(fit$id_btilde)
  p <- function(d, re) {
    f <- as.numeric(predict(fit$forest, as.matrix(d[, XZ_VAR])))
    if (re) f <- f + ifelse(is.na(b[as.character(d$id_kelompok)]), 0,
                            b[as.character(d$id_kelompok)])
    f
  }
  list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                   uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
       iterasi = NA_integer_,
       fixef = setNames(rep(NA_real_, length(NAMA_FIXEF)), NAMA_FIXEF),
       sigma2_u = as.numeric(fit$var_random_effects)[1],
       sigma2_e = as.numeric(fit$sigma)[1],
       u_hat = b, nodesize_DRF = ns)
}

jalankan_3DRF <- function(latih, uji, seed) {
  hp <- HP_3DRF
  hp$nodesize <- max(5, round(NS_FRAC * nrow(latih)))
  h <- do.call(fit_3drf, c(list(data = latih, x_vars = X_VAR, z_vars = Z_VAR, seed = seed), hp))
  p <- function(d, re) predict_3drf(h, d, re = re)
  c(list(pred = list(latih_m = p(latih, FALSE), latih_c = p(latih, TRUE),
                     uji_m = p(uji, FALSE), uji_c = p(uji, TRUE)),
         iterasi = h$best_iteration, n_iterasi = h$n_iteration,
         konvergen = as.numeric(h$converged), nodesize_DRF = hp$nodesize[1]),
    ringkas_lmer(h$models$LMM))
}

FUNGSI_MODEL <- list(`True-ME` = jalankan_TrueME, LMM = jalankan_LMM, `3Trees` = jalankan_3Trees,
                     `3Trees-RF` = jalankan_3TreesRF, MERF = jalankan_MERF,
                     `3-DRF` = jalankan_3DRF)

# Code 5. Satu ulangan: bangkitkan data, latih, uji, hitung metrik

ukuran_kinerja <- function(pred, latih, uji) {
  c(MSE      = mean((latih$Y - pred$latih_m)^2),
    PMSE     = mean((uji$Y   - pred$uji_m)^2),
    clusMSE  = mean((latih$Y - pred$latih_c)^2),
    clusPMSE = mean((uji$Y   - pred$uji_c)^2))
}

KOLOM_HASIL <- c(FAKTOR, "mc", "arah", "metode", "MSE", "PMSE", "clusMSE", "clusPMSE",
                 paste0("est_", c(NAMA_FIXEF, "sigma2_u", "sigma2_e")), "MSE_u",
                 "iterasi", "n_iterasi", "konvergen", "singular", "nodesize_DRF",
                 "detik", "galat")

jalankan_satu_mc <- function(kond, id_kond, mc) {
  data_XZ <- generate_XZ(G = kond$G, n = kond$n, rho = kond$rho, seed = SEED_XZ + 1000 * id_kond + mc)
  gen <- generate_Y(data_XZ, kond$model, kond$ICC, seed = SEED_Y + 1000 * id_kond + mc)
  dat <- gen$data
  lip <- split_within_cluster_2fold(dat, seed = SEED_FOLD + 1000 * id_kond + mc)
  arah <- list(list(latih = lip$fold1, uji = lip$fold2), list(latih = lip$fold2, uji = lip$fold1))
  baris <- list()
  for (a in 1:2) {
    latih <- dat[arah[[a]]$latih, ]; uji <- dat[arah[[a]]$uji, ]
    for (m in MODEL_DIJALANKAN) {
      t0 <- Sys.time()
      hasil <- tryCatch(suppressMessages(suppressWarnings(
        FUNGSI_MODEL[[m]](latih, uji, SEED_MODEL + 1000 * id_kond + 10 * mc + a))),
        error = function(e) e)
      detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      if (inherits(hasil, "error")) {
        b <- data.frame(kond[FAKTOR], mc = mc, arah = a, metode = m,
                        detik = detik, galat = conditionMessage(hasil), stringsAsFactors = FALSE)
      } else {
        kin <- ukuran_kinerja(hasil$pred, latih, uji)
        mse_u <- if (is.null(hasil$u_hat)) NA_real_ else
          mean((hasil$u_hat[names(gen$u)] - gen$u)^2, na.rm = TRUE)
        est <- c(hasil$fixef, sigma2_u = hasil$sigma2_u, sigma2_e = hasil$sigma2_e)
        names(est) <- paste0("est_", names(est))
        diag <- c(iterasi = hasil$iterasi, n_iterasi = hasil$n_iterasi,
                  konvergen = hasil$konvergen, singular = hasil$singular,
                  nodesize_DRF = hasil$nodesize_DRF)
        b <- data.frame(kond[FAKTOR], mc = mc, arah = a, metode = m,
                        t(kin), t(est), MSE_u = mse_u, t(diag),
                        detik = detik, galat = NA_character_,
                        check.names = FALSE, stringsAsFactors = FALSE)
      }
      for (k in setdiff(KOLOM_HASIL, names(b))) b[[k]] <- NA
      baris[[length(baris) + 1]] <- b[, KOLOM_HASIL]
    }
  }
  hasil <- do.call(rbind, baris)
  attr(hasil, "benar") <- gen$benar
  hasil
}

nama_kondisi <- function(k) sprintf("%s_ICC%.2f_rho%.2f_G%d_n%d",
                                    k$model, k$ICC, k$rho, as.integer(k$G), as.integer(k$n))

kerjakan_tugas <- function(j, tugas) {
  t <- tugas[j, ]
  kond <- DESAIN[t$i, ]
  t0 <- Sys.time()
  res <- tryCatch(jalankan_satu_mc(kond, t$i, t$mc), error = function(e) e)
  if (inherits(res, "error"))
    return(sprintf("GAGAL %s mc%03d: %s", nama_kondisi(kond), t$mc, conditionMessage(res)))
  saveRDS(res, t$file)
  gagal <- unique(res$metode[!is.na(res$galat)])
  sprintf("%s mc%03d selesai (%.0f detik)%s", nama_kondisi(kond), t$mc,
          as.numeric(difftime(Sys.time(), t0, units = "secs")),
          if (length(gagal)) paste(" | model gagal:", paste(gagal, collapse = ", ")) else "")
}

cek_kemajuan <- function() {
  f <- list.files(file.path(OUTPUT_DIR, "mc"), pattern = "\\.rds$", full.names = TRUE)
  total <- nrow(DESAIN) * N_MC
  cat(sprintf("Selesai %d dari %d tugas (%.1f%%)\n", length(f), total, 100 * length(f) / total))
  if (length(f) > 1) {
    w <- sort(file.mtime(f))
    laju <- as.numeric(difftime(max(w), min(w), units = "hours")) / (length(f) - 1)
    cat(sprintf("Perkiraan sisa waktu: %.1f jam\n", laju * (total - length(f))))
  }
  invisible(length(f))
}

# Code 6. Replikasi Monte Carlo

DIR_MC <- file.path(OUTPUT_DIR, "mc")

if (!SEBAGAI_WORKER && !ANALISIS_SAJA) {
  siapkan_drf()
  dir.create(DIR_MC, showWarnings = FALSE, recursive = TRUE)
  writeLines(c(paste("Mulai:", format(Sys.time())), paste("N_INTI:", N_INTI),
               paste("ATURAN_MTRY:", ATURAN_MTRY, "| mtry (X, Z, XZ):",
                     paste(sapply(list(X_VAR, Z_VAR, XZ_VAR), function(v) mtry_aturan(length(v))), collapse = ", ")),
               capture.output(str(list(N_MC = N_MC, SIGMA2_E = SIGMA2_E, MODEL = MODEL_DIJALANKAN,
                                       NS_FRAC = NS_FRAC, HP_3DRF = HP_3DRF, HP_3TREESRF = HP_3TREESRF,
                                       HP_3TREES = HP_3TREES, HP_MERF = HP_MERF,
                                       BETA_BENAR = BETA_BENAR, GAMMA_BENAR = GAMMA_BENAR))),
               capture.output(print(DESAIN, row.names = FALSE))),
             file.path(OUTPUT_DIR, "pengaturan.txt"))
  writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))

  tugas <- expand.grid(mc = seq_len(N_MC), i = seq_len(nrow(DESAIN)))[, c("i", "mc")]
  tugas$file <- file.path(DIR_MC, sprintf("%s_mc%03d.rds", nama_kondisi(DESAIN[tugas$i, ]), tugas$mc))
  tugas <- tugas[!file.exists(tugas$file), ]
  tugas <- tugas[order(-DESAIN$G[tugas$i] * DESAIN$n[tugas$i]), ]   # terberat lebih dulu
  cat(sprintf("\nTugas: %d (kondisi x MC); belum selesai: %d\n", nrow(DESAIN) * N_MC, nrow(tugas)))

  if (nrow(tugas)) {
    cat("Uji tugas pertama...\n")
    pesan <- kerjakan_tugas(1, tugas)
    cat(pesan, "\n")
    if (grepl("^GAGAL|model gagal", pesan)) {
      f1 <- tugas$file[1]
      if (file.exists(f1)) {
        r1 <- readRDS(f1); print(unique(r1[!is.na(r1$galat), c("metode", "galat")]), row.names = FALSE)
        unlink(f1)
      }
      stop("Tugas pertama gagal. Periksa pesan di atas sebelum menjalankan simulasi penuh.")
    }
    tugas <- tugas[-1, ]
  }

  if (nrow(tugas)) {
    t_mulai <- Sys.time()
    if (N_INTI > 1) {
      cat(sprintf("Menjalankan %d tugas dengan %d inti...\n", nrow(tugas), N_INTI))
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")   # diwarisi worker baru
      cl <- parallel::makeCluster(N_INTI)
      parallel::clusterCall(cl, function(p) {
        assign("SEBAGAI_WORKER", TRUE, envir = globalenv())
        assign("SKRIP_PATH", p, envir = globalenv())
        Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
        source(p)
        batasi_blas()
        muat_drf()
        NULL
      }, SKRIP_PATH)
      versi_w <- unlist(parallel::clusterEvalQ(cl, if (exists("VERSI")) VERSI else "lama"))
      if (any(versi_w != VERSI)) {
        parallel::stopCluster(cl)
        stop("Worker memakai skrip versi ", paste(unique(versi_w), collapse = ", "),
             ", bukan ", VERSI, ". Simpan file ini di: ", SKRIP_PATH)
      }
      log <- tryCatch(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan_tugas, tugas = tugas),
                      finally = parallel::stopCluster(cl))
      writeLines(unlist(log), file.path(OUTPUT_DIR, sprintf("log_%s.txt", format(t_mulai, "%Y%m%d_%H%M"))))
      cat(unlist(log), sep = "\n")
    } else {
      for (j in seq_len(nrow(tugas))) {
        cat(sprintf("[%d/%d] %s\n", j, nrow(tugas), kerjakan_tugas(j, tugas)))
      }
    }
    cat(sprintf("\nSelesai dalam %.1f jam\n", as.numeric(difftime(Sys.time(), t_mulai, units = "hours"))))
  }
  write(paste("Selesai:", format(Sys.time())), file.path(OUTPUT_DIR, "pengaturan.txt"), append = TRUE)
}

# Code 7. Ringkasan hasil

if (!SEBAGAI_WORKER) {


f_mc <- list.files(DIR_MC, pattern = "\\.rds$", full.names = TRUE)
if (!length(f_mc)) stop("Belum ada hasil di ", DIR_MC)
semua <- lapply(f_mc, readRDS)
kunci_kondisi <- function(d) paste(d$model, d$ICC, d$rho, d$G, d$n)
benar_per <- lapply(semua, attr, "benar")
names(benar_per) <- sapply(semua, function(h) kunci_kondisi(h[1, ]))
benar_per <- benar_per[!duplicated(names(benar_per))]
hasil_v25 <- do.call(rbind, semua)
if (length(f_mc) < nrow(DESAIN) * N_MC)
  warning("Run v25 belum lengkap: ", length(f_mc), " dari ", nrow(DESAIN) * N_MC, " berkas MC.")
# Gabung: 3-DRF v25 + pembanding v24 (data, pembagian, dan seed sama)
f_v24 <- file.path(DIR_V24, "hasil_mentah.csv")
if (!file.exists(f_v24)) stop("Hasil pembanding v24 tidak ditemukan: ", f_v24)
v24 <- read.csv(f_v24, check.names = FALSE, stringsAsFactors = FALSE)
v24 <- v24[v24$metode != "3-DRF", ]
kunci_mc <- function(d) paste(kunci_kondisi(d), d$mc, d$arah)
v24 <- v24[kunci_mc(v24) %in% kunci_mc(hasil_v25), KOLOM_HASIL]
hasil_mentah <- rbind(v24, hasil_v25[, KOLOM_HASIL])
MODEL_DIJALANKAN <- MODEL_SEMUA
cat(sprintf("Gabungan: %d baris 3-DRF v25 + %d baris pembanding v24\n", nrow(hasil_v25), nrow(v24)))
write.csv(hasil_mentah, file.path(OUTPUT_DIR, "hasil_mentah.csv"), row.names = FALSE)
cat(sprintf("\nHasil dibaca: %d berkas MC, %d baris\n", length(f_mc), nrow(hasil_mentah)))

galat <- hasil_mentah[!is.na(hasil_mentah$galat), c(FAKTOR, "mc", "arah", "metode", "galat")]
if (nrow(galat)) {
  cat("\nModel yang gagal (jumlah baris per metode):\n"); print(table(galat$metode))
  print(unique(galat[, c("metode", "galat")]), row.names = FALSE)
}

ok <- hasil_mentah[is.na(hasil_mentah$galat), ]
kunci <- c(FAKTOR, "mc", "metode")
nilai <- setdiff(names(ok)[sapply(ok, is.numeric)], c(FAKTOR, "mc", "arah"))
per_mc <- aggregate(ok[, nilai], by = ok[, kunci], FUN = mean)

ukuran <- c("MSE", "PMSE", "clusMSE", "clusPMSE", "MSE_u", "detik")
ring_kinerja <- do.call(rbind, lapply(split(per_mc, per_mc[, c(FAKTOR, "metode")], drop = TRUE),
  function(d) data.frame(d[1, c(FAKTOR, "metode")], n_MC = nrow(d),
                         t(sapply(ukuran, function(u) mean(d[[u]], na.rm = TRUE))),
                         t(setNames(sapply(ukuran, function(u) sd(d[[u]], na.rm = TRUE) / sqrt(nrow(d))),
                                    paste0("MCSE_", ukuran))),
                         check.names = FALSE)))
rownames(ring_kinerja) <- NULL
write.csv(ring_kinerja, file.path(OUTPUT_DIR, "ringkasan_kinerja.csv"), row.names = FALSE)

par_est <- c(NAMA_FIXEF, "sigma2_u", "sigma2_e")
ring_bias <- do.call(rbind, lapply(split(per_mc, per_mc[, c(FAKTOR, "metode")], drop = TRUE),
  function(d) {
    th <- benar_per[[kunci_kondisi(d[1, ])]]
    do.call(rbind, lapply(par_est, function(p) {
      e <- d[[paste0("est_", p)]]; e <- e[!is.na(e)]
      if (!length(e)) return(NULL)
      data.frame(d[1, c(FAKTOR, "metode")], parameter = p, benar = th[[p]],
                 rata2 = mean(e), Bias = mean(e) - th[[p]],
                 Bias_rel = if (th[[p]] == 0) NA_real_ else (mean(e) - th[[p]]) / abs(th[[p]]),
                 RMSE = sqrt(mean((e - th[[p]])^2)),
                 MCSE_bias = sd(e) / sqrt(length(e)), n = length(e))
    }))
  }))
rownames(ring_bias) <- NULL
write.csv(ring_bias, file.path(OUTPUT_DIR, "ringkasan_bias.csv"), row.names = FALSE)

# Peringkat tanpa True-ME (patokan, bukan pesaing)
rk <- ring_kinerja$metode != "True-ME"
ring_kinerja$peringkat <- NA
ring_kinerja$peringkat[rk] <- ave(ring_kinerja$clusPMSE[rk], kunci_kondisi(ring_kinerja[rk, ]),
                                  FUN = function(v) rank(v, ties.method = "min"))
tab_juara <- table(ring_kinerja$metode[rk & ring_kinerja$peringkat == 1])
rata_peringkat <- tapply(ring_kinerja$peringkat[rk], ring_kinerja$metode[rk], mean)
write.csv(data.frame(metode = names(rata_peringkat), rata_peringkat = as.numeric(rata_peringkat),
                     juara = as.numeric(tab_juara[names(rata_peringkat)])),
          file.path(OUTPUT_DIR, "peringkat.csv"), row.names = FALSE)

d3 <- ok[grepl("^3-DRF", ok$metode), ]
if (nrow(d3)) {
  diag3 <- aggregate(cbind(iterasi_1 = d3$iterasi == 1, konvergen = d3$konvergen,
                           singular = d3$singular, iterasi = d3$iterasi, n_iterasi = d3$n_iterasi,
                           nodesize = d3$nodesize_DRF),
                     by = d3[, c(FAKTOR, "metode")], FUN = mean, na.rm = TRUE)
  write.csv(diag3, file.path(OUTPUT_DIR, "diagnostik_3DRF.csv"), row.names = FALSE)
}

selisih <- do.call(rbind, lapply(split(ring_kinerja, kunci_kondisi(ring_kinerja)), function(d) {
  if (!"3-DRF" %in% d$metode) return(NULL)
  lain <- d[!d$metode %in% c("3-DRF", "True-ME"), ]
  data.frame(d[1, FAKTOR],
             clusPMSE_3DRF = d$clusPMSE[d$metode == "3-DRF"],
             pesaing = lain$metode[which.min(lain$clusPMSE)],
             clusPMSE_pesaing = min(lain$clusPMSE),
             selisih = d$clusPMSE[d$metode == "3-DRF"] - min(lain$clusPMSE))
}))
rownames(selisih) <- NULL
write.csv(selisih, file.path(OUTPUT_DIR, "titik_balik.csv"), row.names = FALSE)

options(max.print = 1e5)
cat("\n===== KINERJA (rata-rata MC) =====\n")
print(ring_kinerja[, c(FAKTOR, "metode", "n_MC", "MSE", "PMSE", "clusMSE", "clusPMSE", "MSE_u", "peringkat")],
      digits = 4, row.names = FALSE)
cat("\n===== BIAS KOMPONEN VARIANS =====\n")
print(ring_bias[ring_bias$parameter %in% c("sigma2_u", "sigma2_e"), ], digits = 4, row.names = FALSE)
cat("\n===== PERINGKAT clusPMSE =====\n")
print(round(sort(rata_peringkat), 2)); print(tab_juara)
if (nrow(d3)) { cat("\n===== DIAGNOSTIK 3-DRF =====\n"); print(diag3, digits = 3, row.names = FALSE) }
cat("\n===== TITIK BALIK (selisih < 0: 3-DRF unggul) =====\n")
print(selisih, digits = 4, row.names = FALSE)

# ANOVA log(clusPMSE) dan eta kuadrat

fak_ok <- FAKTOR[sapply(FAKTOR, function(f) length(unique(per_mc[[f]])) > 1)]
if (length(fak_ok) && length(unique(per_mc$metode)) > 1) {
  da <- per_mc[per_mc$metode != "True-ME", ]
  for (f in c(fak_ok, "metode")) da[[f]] <- factor(da[[f]])
  form_a <- as.formula(paste("log(clusPMSE) ~ (", paste(c("metode", fak_ok), collapse = " + "), ")^2"))
  tab_a <- summary(aov(form_a, data = da))[[1]]
  eta <- data.frame(sumber = trimws(rownames(tab_a)), df = tab_a$Df, SS = tab_a$`Sum Sq`,
                    eta2 = tab_a$`Sum Sq` / sum(tab_a$`Sum Sq`), p = tab_a$`Pr(>F)`)
  eta <- eta[order(-eta$eta2), ]
  write.csv(eta, file.path(OUTPUT_DIR, "anova_eta2.csv"), row.names = FALSE)
  cat("\n===== ANOVA log(clusPMSE): eta kuadrat =====\n")
  print(eta, digits = 3, row.names = FALSE)
}

# Code 8. Plot


if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  per_mc$metode <- factor(per_mc$metode, levels = rev(MODEL_DIJALANKAN))
  per_mc$panel <- sprintf("%s | rho = %.1f", per_mc$model, per_mc$rho)
  WARNA_METODE <- c(`True-ME` = "#9E9E9E", LMM = "#F2C12E", `3Trees` = "#A6D854", `3Trees-RF` = "#3BAA5C",
                    MERF = "#5DA5DA", `3-DRF` = "#1F3A93")
  kombinasi <- unique(per_mc[, c("ICC", "G", "n")])
  for (j in seq_len(nrow(kombinasi))) {
    kb <- kombinasi[j, ]
    d <- per_mc[per_mc$ICC == kb$ICC & per_mc$G == kb$G & per_mc$n == kb$n, ]
    label <- sprintf("ICC%.2f_G%d_n%d", kb$ICC, as.integer(kb$G), as.integer(kb$n))
    judul <- sprintf("ICC = %.2f, G = %d, n = %d", kb$ICC, as.integer(kb$G), as.integer(kb$n))

    dl <- do.call(rbind, lapply(c("MSE", "clusMSE", "PMSE", "clusPMSE"), function(u)
      data.frame(d[, c("metode", "panel")], ukuran = u, nilai = d[[u]])))
    dl$ukuran <- factor(dl$ukuran, levels = c("MSE", "clusMSE", "PMSE", "clusPMSE"))
    if (requireNamespace("ggridges", quietly = TRUE)) {
      g1 <- ggplot(dl, aes(x = nilai, y = metode, fill = metode)) +
        ggridges::geom_density_ridges(scale = 1.5, alpha = 0.85, colour = "grey20",
                                      rel_min_height = 0.01) +
        facet_grid(panel ~ ukuran, scales = "free_x") +
        scale_fill_manual(values = WARNA_METODE) +
        labs(x = NULL, y = "Metode", title = paste("Kinerja prediksi,", judul)) +
        theme_bw() + theme(legend.position = "none")
    } else {
      g1 <- ggplot(dl, aes(x = metode, y = nilai, fill = metode)) +
        geom_boxplot(outlier.size = 0.6) + facet_grid(panel ~ ukuran, scales = "free_y") +
        scale_fill_manual(values = WARNA_METODE) +
        labs(x = NULL, y = NULL, title = paste("Kinerja prediksi,", judul)) +
        theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
    }
    ggsave(file.path(OUTPUT_DIR, paste0("plot_kinerja_", label, ".png")), g1, width = 12, height = 10, dpi = 150)

    de <- do.call(rbind, lapply(c(XZ_VAR, "sigma2_u", "sigma2_e"), function(p)
      data.frame(d[, c("metode", "panel", FAKTOR)], parameter = p, estimasi = d[[paste0("est_", p)]])))
    de <- de[!is.na(de$estimasi), ]
    de$benar <- mapply(function(k, p) benar_per[[k]][[p]], kunci_kondisi(de), as.character(de$parameter))
    de$parameter <- factor(de$parameter, levels = c(XZ_VAR, "sigma2_u", "sigma2_e"))
    de$metode <- factor(as.character(de$metode), levels = MODEL_DIJALANKAN)
    g2 <- ggplot(de, aes(x = metode, y = estimasi, fill = metode)) +
      geom_boxplot(outlier.size = 0.5) +
      scale_fill_manual(values = WARNA_METODE, breaks = MODEL_DIJALANKAN) +
      geom_hline(aes(yintercept = benar), colour = "red", linetype = "dashed") +
      facet_grid(panel ~ parameter, scales = "free") +
      labs(x = NULL, y = NULL, title = paste("Estimasi parameter,", judul, "(garis merah = nilai benar)")) +
      theme_bw() + theme(legend.position = "bottom", axis.text.x = element_blank(), axis.ticks.x = element_blank())
    ggsave(file.path(OUTPUT_DIR, paste0("plot_estimasi_", label, ".png")), g2, width = 18, height = 8, dpi = 150)
  }

  if (!is.null(selisih) && nrow(selisih)) {
    sl <- do.call(rbind, lapply(FAKTOR, function(f)
      data.frame(faktor = f, taraf = as.character(selisih[[f]]), selisih = selisih$selisih)))
    g3 <- ggplot(sl, aes(x = taraf, y = selisih)) +
      geom_hline(yintercept = 0, colour = "red", linetype = "dashed") +
      geom_boxplot(fill = "grey85", outlier.size = 0.6) +
      facet_wrap(~ faktor, scales = "free_x", nrow = 1) +
      labs(x = NULL, y = "clusPMSE 3-DRF - pesaing terbaik",
           title = "Titik balik: di bawah garis merah 3-DRF unggul") +
      theme_bw()
    ggsave(file.path(OUTPUT_DIR, "plot_titik_balik.png"), g3, width = 12, height = 4.5, dpi = 150)
  }
  cat("\nPlot tersimpan di folder:", normalizePath(OUTPUT_DIR), "\n")
}

}

