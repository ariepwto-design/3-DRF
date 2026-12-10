# v25: uji LR F1-F3 dan pohon pengganti kedalaman 3 pada pembagian 1 (3-DRF, mtry floor(p_t / 3))
# 3Trees tidak dijalankan ulang: pohon dan uji 3Trees diambil dari PISA_3TREES/hasil_3trees_split1.rds (v24)
VERSI_3T <- "2026-12-08a"

# Code 1. Muat fungsi dan data dari algoritma4_PISA.R tanpa menjalankan pembagian
WORKER_A4 <- TRUE
source(path.expand("~/3-DRF/KODE/algoritma4_PISA_v25.R"))
DIR_3T <- file.path(BASIS, "HASIL", "PISA_3TREES_v25")
# v25: nodesize dan mtry = kandidat terpilih Algoritma 2 pada pembagian 1 run v25 (v24: 40%, akar)
a1 <- readRDS(file.path(DIR_A4, "split", "split_001.rds"))
if (!is.null(a1$galat)) stop("Pembagian 1 v25 gagal: ", a1$galat)
NS_1 <- a1$ragam$ns_pilih; MTRY_1 <- a1$ragam$mtry_pilih
cat("Pembagian 1 v25: nodesize", NS_1 * 100, "%, mtry", MTRY_1, "\n")

dir.create(DIR_3T, showWarnings = FALSE, recursive = TRUE)
CP_3TREES <- c(0.01, 0.01, 0.01)
cat("== tiga_trees_PISA versi", VERSI_3T, "==\n")

# Code 2. Pembagian 1 (seed sama dengan Algoritma 4)
r <- 1
set.seed(SEED_A4 + r)
g_S <- sample(SEKOLAH, floor(length(SEKOLAH) / 2))
D_S <- dat_A4[dat_A4$id_kelompok %in% g_S, ]
D_E <- dat_A4[!dat_A4$id_kelompok %in% g_S, ]
seed_r <- SEED_A4 + 1000 * r

# Code 3. 3-DRF dengan kandidat terpilih pembagian 1 v25, tanpa grid search
t0 <- Sys.time()
f <- fit_kand(D_S, NS_1, MTRY_1, seed_r)$h
cat("mtry DRF1-DRF3:", f$settings$mtry, "\n")
W <- sapply(f$hutan, function(h) pred_drf(h$model, D_E[, h$vars, drop = FALSE]) - h$center)
colnames(W) <- c("F1", "F2", "F3")
D_E <- cbind(D_E, W)
cat("3-DRF selesai:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "menit\n")

# Code 4. 3Trees pada D_S: diambil dari hasil v24 (tidak bergantung pada 3-DRF)
h24 <- readRDS(file.path(BASIS, "HASIL", "PISA_3TREES", "hasil_3trees_split1.rds"))
pohon <- h24$pohon_3T
n_daun <- h24$n_daun

# Code 5. Uji LR pada D_E (ML)
uji_lr <- function(D, komp) {
  f_full <- as.formula(paste("Y ~", istilah_L(), "+", paste(komp, collapse = " + "), "+ (1 | id_kelompok)"))
  m1 <- lme4::lmer(f_full, data = D, REML = FALSE)
  do.call(rbind, lapply(komp, function(k) {
    m0 <- lme4::lmer(update(f_full, as.formula(paste(". ~ . -", k))), data = D, REML = FALSE)
    a <- anova(m0, m1)
    data.frame(komponen = k, LR = a$Chisq[2], db = a$Df[2], p = a$`Pr(>Chisq)`[2])
  }))
}
uji_DRF <- uji_lr(D_E, c("F1", "F2", "F3"))

D <- D_E
tumbuh <- names(pohon)[n_daun > 1]
for (k in tumbuh) D[[k]] <- factor(round(predict(pohon[[k]], newdata = D_E), 8))
tumbuh <- tumbuh[vapply(tumbuh, function(k) nlevels(D[[k]]) > 1, logical(1))]
uji_3T <- h24$uji_3T

# Code 6. Pohon pengganti F1-F3
pengganti <- lapply(1:3, function(k) {
  v <- f$hutan[[k]]$vars
  rpart::rpart(as.formula(paste0("F", k, " ~ ", paste(v, collapse = " + "))), data = D_E,
               control = rpart::rpart.control(maxdepth = 3, cp = 0.01))
})
names(pengganti) <- c("S1", "S2", "S3")
R2 <- sapply(1:3, function(k) 1 - mean((W[, k] - predict(pengganti[[k]]))^2) / var(W[, k]))

# Code 7. Keluaran
saveRDS(list(pohon_3T = pohon, n_daun = n_daun, uji_3T = uji_3T, uji_DRF = uji_DRF,
             pengganti = pengganti, R2 = R2, D_E = D_E[, c("id_kelompok", "Y", "F1", "F2", "F3")]),
        file.path(DIR_3T, "hasil_3trees_split1.rds"))
cat("\n== Banyak daun pohon 3Trees (cp =", CP_3TREES[1], ") ==\n"); print(n_daun)
cat("\n== Uji LR F1-F3 3-DRF pada D_E ==\n"); print(uji_DRF, digits = 4, row.names = FALSE)
cat("\n== Uji LR pohon 3Trees pada D_E ==\n")
if (is.null(uji_3T)) cat("Tidak ada pohon yang tumbuh\n") else print(uji_3T, digits = 4, row.names = FALSE)
for (k in names(pohon)) if (n_daun[k] > 1) { cat("\n--", k, "3Trees --\n"); print(pohon[[k]]) }
cat("\n== R2 pohon pengganti F1-F3 ==\n"); print(round(setNames(R2, c("F1", "F2", "F3")), 3))
for (k in names(pengganti)) { cat("\n-- Pohon pengganti", k, "--\n"); print(pengganti[[k]]) }

gbr <- function(t, judul) if (nrow(t$frame) > 1) {
  plot(t, uniform = TRUE, margin = 0.1, main = judul); text(t, use.n = TRUE, cex = 0.7)
} else { plot.new(); title(paste(judul, "(hanya akar)")) }
png(file.path(DIR_3T, "pohon_3Trees_vs_pengganti.png"), 2400, 1600, res = 150)
par(mfrow = c(2, 3))
for (k in 1:3) gbr(pohon[[k]], paste0("3Trees: pohon ", k))
for (k in 1:3) gbr(pengganti[[k]], paste0("3-DRF: pengganti F", k))
dev.off()
cat("\nSemua hasil di:", DIR_3T, "\n")
