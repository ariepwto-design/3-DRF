# Analisis tambahan simulasi 3-DRF dengan True-ME (gaya laporan Asri): boxplot pengaruh tetap, bias ragam, waktu, Tukey
VERSI <- "2026-12-08a"   # v25: 3-DRF mtry floor(p_t / 3) + pembanding v24

# Code 1. Baca dan pasangkan data (sama dengan laporan_3DRF_setel.R)
BASIS     <- path.expand("~/3-DRF")
DIR_K1    <- file.path(BASIS, "HASIL", "K1_v25")
DIR_SETEL <- file.path(BASIS, "HASIL", "K1_v25_setel")
DIR_OUT   <- file.path(DIR_SETEL, "tambahan_TrueME")
dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)
FAKTOR <- c("model", "ICC", "rho", "G", "n")
METODE <- c("True-ME", "LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF-bawaan", "3-DRF-setel")
WARNA  <- c("#d9d9d9", "#7f7f7f", "#2ca02c", "#1f77b4", "#ff7f0e", "#9467bd", "#d62728")
names(WARNA) <- METODE

setel <- do.call(rbind, lapply(list.files(file.path(DIR_SETEL, "mc"), full.names = TRUE), readRDS))
k1    <- read.csv(file.path(DIR_K1, "hasil_mentah.csv"), check.names = FALSE)
k1$metode[k1$metode == "3-DRF"] <- "3-DRF-bawaan"
kunci <- function(d) paste(d$model, d$ICC, d$rho, d$G, d$n, d$mc, d$arah)
k1    <- k1[kunci(k1) %in% kunci(setel), ]
kol   <- intersect(names(k1), names(setel))
gab   <- rbind(k1[, kol], setel[, kol])
gab   <- gab[is.na(gab$galat) & gab$metode %in% METODE & !(gab$metode == "True-ME" & gab$model == "M1"), ]
gab$metode <- factor(gab$metode, METODE)
levels(gab$metode) <- METODE <- c("True-ME", "LMM", "3Trees", "3Trees-RF", "MERF", "3-DRF default", "3-DRF hasil tuning")
names(WARNA) <- METODE

fe <- grep("^est_(\\(Intercept\\)|X|Z)", names(gab), value = TRUE)
num <- c("clusPMSE", fe, "est_sigma2_u", "est_sigma2_e", "detik")
per <- aggregate(gab[num], gab[, c(FAKTOR, "mc", "metode")], mean, na.action = na.pass)
cat("Kolom pengaruh tetap:", fe, "\n")
cat("Baris per ulangan:", nrow(per), "\n")

# Code 2. Boxplot dugaan pengaruh tetap per model x rho
benar <- c("est_(Intercept)" = 5, est_X1 = 4, est_X2 = 0, est_X3 = 2, est_X4 = 2,
           est_Z1 = 2, est_Z2 = 0, est_Z3 = 2)
fe <- intersect(names(benar), fe)
MET_FE <- setdiff(METODE, "MERF")
for (m in c("M1", "M2", "M3")) for (r in c(0.2, 0.8)) {
  d <- per[per$model == m & abs(per$rho - r) < 1e-9 & per$metode %in% MET_FE, ]
  d$metode <- droplevels(d$metode)
  png(file.path(DIR_OUT, sprintf("boxplot_FE_%s_rho%s.png", m, sub("\\.", "", r))), 2400, 1300, res = 200)
  par(mfrow = c(2, 4), mar = c(7, 4, 3, 1))
  for (v in fe) {
    boxplot(d[[v]] ~ d$metode, col = WARNA[levels(d$metode)], las = 2, xlab = "", ylab = "Dugaan",
            main = sub("est_", "", v), outline = FALSE)
    abline(h = benar[v], col = "red", lty = 2, lwd = 2)
  }
  mtext(sprintf("%s, rho = %s", m, r), outer = TRUE, line = -1.5, font = 2)
  dev.off()
}

# Code 3. Bias komponen ragam per ICC x model x rho
per$s2u_benar <- ifelse(abs(per$ICC - 0.1) < 1e-9, 1, 13.5)
per$br_s2u <- per$est_sigma2_u / per$s2u_benar - 1
per$br_s2e <- per$est_sigma2_e / 9 - 1
per$ab_su  <- abs(sqrt(per$est_sigma2_u) - sqrt(per$s2u_benar))
per$ab_se  <- abs(sqrt(per$est_sigma2_e) - 3)
bias <- aggregate(cbind(br_s2u, br_s2e, ab_su, ab_se) ~ ICC + model + rho + metode, per, mean)
sdab <- aggregate(cbind(sd_ab_su = ab_su, sd_ab_se = ab_se) ~ ICC + model + rho + metode, per, sd)
bias <- merge(bias, sdab)
bias <- bias[order(bias$ICC, bias$model, bias$rho, bias$metode), ]
write.csv(bias, file.path(DIR_OUT, "bias_ragam_ICC_model_rho.csv"), row.names = FALSE)

# Code 4. Waktu komputasi menurut G x n
waktu <- aggregate(detik ~ G + n + metode, per, mean)
waktu$N_latih <- waktu$G * waktu$n / 2
waktu <- waktu[order(waktu$metode, waktu$N_latih), ]
write.csv(waktu, file.path(DIR_OUT, "waktu_G_n.csv"), row.names = FALSE)
png(file.path(DIR_OUT, "waktu_komputasi.png"), 2200, 1300, res = 220)
par(mar = c(5, 5, 2, 13), xpd = TRUE)
xs <- sort(unique(waktu$N_latih))
plot(range(xs), range(waktu$detik), type = "n", log = "xy", xlab = "Banyak data latih (G x n / 2)",
     ylab = "Detik per fit (skala log)")
for (mt in METODE) { w <- waktu[waktu$metode == mt, ]; lines(w$N_latih, w$detik, type = "b", pch = 19, col = WARNA[mt], lwd = 2) }
legend("topright", inset = c(-0.45, 0), METODE, col = WARNA, lwd = 2, pch = 19, bty = "n", cex = 0.8)
dev.off()

# Code 5. Uji Tukey clusPMSE antarmetode per model (blok = kondisi x ulangan)
per$blok <- factor(paste(per$model, per$ICC, per$rho, per$G, per$n, per$mc))
tukey <- do.call(rbind, lapply(c("M1", "M2", "M3"), function(m) {
  d <- per[per$model == m, ]
  d$metode <- droplevels(d$metode)
  fit <- aov(log(clusPMSE) ~ metode + blok, data = d)
  t <- TukeyHSD(fit, "metode")$metode
  data.frame(model = m, pasangan = rownames(t), selisih_log = t[, "diff"], bawah = t[, "lwr"],
             atas = t[, "upr"], p_adj = t[, "p adj"], row.names = NULL)
}))
write.csv(tukey, file.path(DIR_OUT, "tukey_clusPMSE.csv"), row.names = FALSE)

# Code 6. Ringkasan di konsol
options(width = 160)
print(bias[, c("ICC", "model", "rho", "metode", "br_s2u", "br_s2e")], digits = 3, row.names = FALSE)
print(waktu, digits = 3, row.names = FALSE)
print(tukey[grepl("3-DRF", tukey$pasangan), ], digits = 3, row.names = FALSE)
cat("Selesai. Keluaran di", DIR_OUT, "\n")
