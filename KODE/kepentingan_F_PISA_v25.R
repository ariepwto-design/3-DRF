# Kepentingan peubah di dalam DRF1-DRF3 (pembagian 1) dan pohon pengganti lebih dalam
VERSI_KF <- "2026-12-08a"   # v25: mtry floor(p_t / 3), kandidat dari pembagian 1 v25

# Code 1. Muat fungsi dan data, bangun ulang 3-DRF pembagian 1 dengan kandidat terpilih v25
WORKER_A4 <- TRUE
source(path.expand("~/3-DRF/KODE/algoritma4_PISA_v25.R"))
DIR_KF <- file.path(BASIS, "HASIL", "PISA_3TREES_v25")
# v25: nodesize dan mtry = kandidat terpilih Algoritma 2 pada pembagian 1 run v25 (v24: 40%, akar)
a1 <- readRDS(file.path(DIR_A4, "split", "split_001.rds"))
if (!is.null(a1$galat)) stop("Pembagian 1 v25 gagal: ", a1$galat)
NS_1 <- a1$ragam$ns_pilih; MTRY_1 <- a1$ragam$mtry_pilih
cat("Pembagian 1 v25: nodesize", NS_1 * 100, "%, mtry", MTRY_1, "\n")

dir.create(DIR_KF, showWarnings = FALSE, recursive = TRUE)
cat("== kepentingan_F_PISA versi", VERSI_KF, "==\n")
r <- 1
set.seed(SEED_A4 + r)
g_S <- sample(SEKOLAH, floor(length(SEKOLAH) / 2))
D_S <- dat_A4[dat_A4$id_kelompok %in% g_S, ]
D_E <- dat_A4[!dat_A4$id_kelompok %in% g_S, ]
seed_r <- SEED_A4 + 1000 * r
f <- fit_kand(D_S, NS_1, MTRY_1, seed_r)$h
cat("mtry DRF1-DRF3:", f$settings$mtry, "\n")
F_E <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)

# Code 2. Kepentingan permutasi pada D_E (20 pengacakan per peubah)
N_ACAK <- 20
kep <- do.call(rbind, lapply(1:3, function(k) {
  h <- f$hutan[[k]]; v <- h$vars
  do.call(rbind, lapply(v, function(p) {
    set.seed(SEED_A4 + match(p, XZ_VAR))
    s <- replicate(N_ACAK, {
      d <- D_E[, v, drop = FALSE]; d[[p]] <- sample(d[[p]])
      mean((F_E[, k] - (pred_drf(h$model, d) - h$center))^2)
    })
    data.frame(komponen = paste0("F", k), peubah = p, tingkat = ifelse(p %in% X_VAR, "siswa", "sekolah"),
               kepentingan = mean(s) / var(F_E[, k]), sb = sd(s) / var(F_E[, k]))
  }))
}))
kep <- kep[order(kep$komponen, -kep$kepentingan), ]
kep$porsi <- ave(kep$kepentingan, kep$komponen, FUN = function(x) x / sum(x))
write.csv(kep, file.path(DIR_KF, "kepentingan_F1_F3.csv"), row.names = FALSE)

# Code 3. Pohon pengganti kedalaman 6
D_P <- cbind(D_E, setNames(as.data.frame(F_E), c("F1", "F2", "F3")))
dalam <- lapply(1:3, function(k) {
  v <- f$hutan[[k]]$vars
  rpart::rpart(as.formula(paste0("F", k, " ~ ", paste(v, collapse = " + "))), data = D_P,
               control = rpart::rpart.control(maxdepth = 6, cp = 0.005))
})
R2 <- sapply(1:3, function(k) 1 - mean((F_E[, k] - predict(dalam[[k]]))^2) / var(F_E[, k]))
saveRDS(list(kepentingan = kep, pengganti_dalam = dalam, R2 = R2), file.path(DIR_KF, "kepentingan_F_split1.rds"))

# Code 4. Keluaran
for (k in c("F1", "F2", "F3")) {
  cat("\n== Kepentingan permutasi", k, "(kenaikan MSE relatif terhadap ragam F) ==\n")
  print(kep[kep$komponen == k, c("peubah", "tingkat", "kepentingan", "sb", "porsi")], digits = 3, row.names = FALSE)
}
cat("\n== Porsi kepentingan menurut tingkat pada F3 ==\n")
print(round(tapply(kep$porsi[kep$komponen == "F3"], kep$tingkat[kep$komponen == "F3"], sum), 3))
cat("\n== R2 pohon pengganti kedalaman 6 ==\n"); print(round(setNames(R2, c("F1", "F2", "F3")), 3))
cat("\n== Kepentingan peubah pohon pengganti F3 (rpart) ==\n")
print(round(dalam[[3]]$variable.importance / sum(dalam[[3]]$variable.importance), 3))
cat("\n== Peubah sekolah yang menjadi pemisah pada pohon pengganti F3 ==\n")
pv <- unique(as.character(dalam[[3]]$frame$var)); print(intersect(pv, Z_VAR))

png(file.path(DIR_KF, "kepentingan_F3.png"), 1600, 1000, res = 150)
d3 <- kep[kep$komponen == "F3", ]; d3 <- d3[order(d3$kepentingan), ]
par(mar = c(4, 9, 2, 1))
barplot(d3$kepentingan, names.arg = d3$peubah, horiz = TRUE, las = 1, cex.names = 0.75,
        col = ifelse(d3$tingkat == "siswa", "grey40", "#1F5FAD"), border = NA,
        main = "Kepentingan permutasi peubah pada DRF3", xlab = "Kenaikan MSE relatif terhadap ragam F3")
legend("bottomright", c("siswa (X)", "sekolah (Z)"), fill = c("grey40", "#1F5FAD"), border = NA, bty = "n")
dev.off()
cat("\nSemua hasil di:", DIR_KF, "\n")
