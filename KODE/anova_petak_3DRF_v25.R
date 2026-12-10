# ANOVA petak terbagi clusMSE/clusPMSE: petak utama = gugus data (kondisi x ulangan), anak petak = metode
VERSI <- "2026-12-08a"   # v25: 3-DRF mtry floor(p_t / 3) + pembanding v24

# Code 1. Baca dan pasangkan data
BASIS     <- path.expand("~/3-DRF")
DIR_K1    <- file.path(BASIS, "HASIL", "K1_v25")
DIR_SETEL <- file.path(BASIS, "HASIL", "K1_v25_setel")
DIR_OUT   <- file.path(DIR_SETEL, "anova_petak")
dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)
FAKTOR <- c("model", "ICC", "rho", "G", "n")
METODE <- c("LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF-bawaan", "3-DRF-setel")
LABEL  <- c("LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF default", "3-DRF hasil tuning")

setel <- do.call(rbind, lapply(list.files(file.path(DIR_SETEL, "mc"), full.names = TRUE), readRDS))
k1    <- read.csv(file.path(DIR_K1, "hasil_mentah.csv"), check.names = FALSE)
k1$metode[k1$metode == "3-DRF"] <- "3-DRF-bawaan"
kunci <- function(d) paste(d$model, d$ICC, d$rho, d$G, d$n, d$mc, d$arah)
k1    <- k1[kunci(k1) %in% kunci(setel), ]
kol   <- intersect(names(k1), names(setel))
gab   <- rbind(k1[, kol], setel[, kol])
gab   <- gab[is.na(gab$galat) & gab$metode %in% METODE, ]
per   <- aggregate(gab[c("MSE", "PMSE", "clusMSE", "clusPMSE")], gab[, c(FAKTOR, "mc", "metode")], mean)
per$metode <- factor(per$metode, METODE, LABEL)
for (f in FAKTOR) per[[f]] <- factor(per[[f]])
per$gugus <- interaction(per[, c(FAKTOR, "mc")], drop = TRUE)
K <- nlevels(per$metode)
cat("Baris:", nrow(per), " gugus data:", nlevels(per$gugus),
    " seimbang:", all(table(per$gugus) == K), "\n")

# Code 2. ANOVA petak terbagi
anova_petak <- function(y) {
  per$y <- per[[y]]
  B <- aggregate(y ~ model + ICC + rho + G + n + mc, per, mean)
  aB <- anova(lm(y ~ model * ICC * rho * G * n, B))
  aB[, c("Sum Sq", "Mean Sq")] <- aB[, c("Sum Sq", "Mean Sq")] * K
  per$w <- per$y - ave(per$y, per$gugus)
  aW <- anova(lm(w ~ metode * model * ICC * rho * G * n, per))
  aW <- aW[grepl("metode", rownames(aW)) | rownames(aW) == "Residuals", ]
  nk <- nrow(unique(per[, FAKTOR]))
  dfW <- nrow(per) - nlevels(per$gugus) - (K - 1) * nk
  aW["Residuals", "Df"] <- dfW
  aW["Residuals", "Mean Sq"] <- aW["Residuals", "Sum Sq"] / dfW
  ab <- function(a, strata, ket) {
    msE <- a["Residuals", "Mean Sq"]; dfE <- a["Residuals", "Df"]
    d <- data.frame(strata = strata, sumber = trimws(rownames(a)), db = a$Df, JK = a$`Sum Sq`,
                    KT = a$`Mean Sq`, row.names = NULL)
    d$F <- ifelse(d$sumber == "Residuals", NA, d$KT / msE)
    d$p <- pf(d$F, d$db, dfE, lower.tail = FALSE)
    d$sumber[d$sumber == "Residuals"] <- ket
    d
  }
  out <- rbind(ab(aB, "petak utama", "Galat petak utama"), ab(aW, "anak petak", "Galat anak petak"))
  out$eta2 <- out$JK / sum((per$y - mean(per$y))^2)
  write.csv(out, file.path(DIR_OUT, paste0("anova_petak_", y, ".csv")), row.names = FALSE)
  list(tabel = out, MSE = aW["Residuals", "Mean Sq"], df = dfW)
}
A_pmse <- anova_petak("clusPMSE")
A_mse  <- anova_petak("clusMSE")

# Code 3. Tukey-Kramer antarmetode di dalam kelompok, galat anak petak
tukey_grup <- function(y, A, grup, nama) {
  per$g <- interaction(per[, grup], drop = TRUE)
  q95 <- qtukey(0.95, K, A$df)
  out <- do.call(rbind, lapply(levels(per$g), function(g) {
    d <- per[per$g == g, ]
    m <- tapply(d[[y]], d$metode, mean); r <- tapply(d[[y]], d$metode, length)
    pr <- t(combn(names(m), 2))
    se <- sqrt(A$MSE / 2 * (1 / r[pr[, 1]] + 1 / r[pr[, 2]]))
    dif <- m[pr[, 1]] - m[pr[, 2]]
    data.frame(respons = y, kelompok = g, metode_1 = pr[, 1], metode_2 = pr[, 2], selisih = dif,
               bawah = dif - q95 * se, atas = dif + q95 * se,
               p_adj = ptukey(abs(dif) / se, K, A$df, lower.tail = FALSE), row.names = NULL)
  }))
  write.csv(out, file.path(DIR_OUT, sprintf("tukey_petak_%s_%s.csv", y, nama)), row.names = FALSE)
  out
}
T_pmse_m  <- tukey_grup("clusPMSE", A_pmse, "model", "model")
T_mse_m   <- tukey_grup("clusMSE",  A_mse,  "model", "model")
T_pmse_mr <- tukey_grup("clusPMSE", A_pmse, c("model", "ICC", "rho"), "model_ICC_rho")
T_mse_mr  <- tukey_grup("clusMSE",  A_mse,  c("model", "ICC", "rho"), "model_ICC_rho")

# Code 4. Galat baku Monte Carlo per kondisi x metode
UKUR <- c("MSE", "PMSE", "clusMSE", "clusPMSE")
mcse <- do.call(rbind, lapply(UKUR, function(v) {
  a <- aggregate(per[[v]], per[, c(FAKTOR, "metode")], function(x) c(rataan = mean(x), sb = sd(x), n = length(x)))
  data.frame(a[, c(FAKTOR, "metode")], ukuran = v, rataan = a$x[, "rataan"], sb = a$x[, "sb"],
             mcse = a$x[, "sb"] / sqrt(a$x[, "n"]))
}))
write.csv(mcse, file.path(DIR_OUT, "mcse_kondisi.csv"), row.names = FALSE)
mcse_maks <- aggregate(mcse ~ model + metode + ukuran, mcse, max)
write.csv(mcse_maks, file.path(DIR_OUT, "mcse_maks_model.csv"), row.names = FALSE)

# Code 5. Ringkasan di konsol
options(width = 160)
for (y in c("clusPMSE", "clusMSE")) {
  a <- if (y == "clusPMSE") A_pmse$tabel else A_mse$tabel
  cat("\nANOVA petak terbagi", y, "(eta2 >= 0,001 dan galat)\n")
  print(a[a$eta2 >= 0.001 | grepl("Galat", a$sumber), ], digits = 4, row.names = FALSE)
}
cat("\nTukey clusPMSE di dalam model (pasangan dengan 3-DRF)\n")
print(T_pmse_m[grepl("3-DRF", T_pmse_m$metode_1) | grepl("3-DRF", T_pmse_m$metode_2), ],
      digits = 3, row.names = FALSE)
cat("\nMCSE maksimum per model x metode\n")
print(reshape(mcse_maks, idvar = c("model", "metode"), timevar = "ukuran", direction = "wide"), digits = 3, row.names = FALSE)
cat("Selesai. Keluaran di", DIR_OUT, "\n")
