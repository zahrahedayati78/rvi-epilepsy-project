suppressPackageStartupMessages(library(CovBat))

base_dir <- if (dir.exists("../Data")) "../Data" else "Data"
out_dir  <- file.path(base_dir, "Harmonized Data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

demo <- read.csv(file.path(base_dir, "demo_combined.csv"), stringsAsFactors = FALSE)
ctx  <- read.csv(file.path(base_dir, "ctx_combined.csv"),  stringsAsFactors = FALSE)
sv   <- read.csv(file.path(base_dir, "sv_combined.csv"),   stringsAsFactors = FALSE)

stopifnot(nrow(demo) == nrow(ctx), nrow(demo) == nrow(sv))
if ("X" %in% names(demo) && "X" %in% names(ctx) && "X" %in% names(sv)) {
  stopifnot(identical(demo$X, ctx$X), identical(demo$X, sv$X))
}

to_mat <- function(df) {
  drop <- names(df) %in% c("SubjID", "X", "") | grepl("^X(\\.|$)", names(df))
  m <- as.matrix(df[, !drop, drop = FALSE]); storage.mode(m) <- "numeric"; m
}
ctx_m <- to_mat(ctx); sv_m <- to_mat(sv)

# QC check: drop duplicate feature rows, extreme low outliers, and site count < 20
dup_rows <- duplicated(ctx_m) | duplicated(sv_m)
low_ctx  <- rowMeans(ctx_m, na.rm = TRUE) < 1.5
low_sv   <- rowMeans(sv_m,  na.rm = TRUE) < 1100
keep     <- !(dup_rows | low_ctx | low_sv)

site_n <- table(demo$Site[keep])
keep   <- keep & (demo$Site %in% names(site_n[site_n >= 20]))

demo_f <- demo[keep, , drop = FALSE]
ctx_t  <- t(ctx_m[keep, , drop = FALSE])
sv_t   <- t(sv_m[keep,  , drop = FALSE])

dx_var <- factor(if (length(unique(na.omit(demo_f$SDx))) > 1) demo_f$SDx else demo_f$Dx)
mod    <- model.matrix(~ dx_var + Age + factor(Sex) + ICV, data = demo_f)
batch  <- factor(demo_f$Site)

ctx_h <- t(covbat(dat = ctx_t, bat = batch, mod = mod)$dat.covbat)
sv_h  <- t(covbat(dat = sv_t,  bat = batch, mod = mod)$dat.covbat)

# QC check: remove negative-value subjects, then refit both modalities on retained raw data
bad_rows <- rowSums(ctx_h < 0, na.rm = TRUE) > 0 | rowSums(sv_h < 0, na.rm = TRUE) > 0
while (any(bad_rows)) {
  cat("Removing", sum(bad_rows), "subjects with negative harmonized values; refitting CT and SV\n")
  keep2  <- !bad_rows
  demo_f <- demo_f[keep2, , drop = FALSE]
  ctx_t  <- ctx_t[, keep2, drop = FALSE]
  sv_t   <- sv_t[,  keep2, drop = FALSE]
  stopifnot(nrow(demo_f) > 0L)

  dx_var <- factor(if (length(unique(na.omit(demo_f$SDx))) > 1) demo_f$SDx else demo_f$Dx)
  mod    <- model.matrix(~ dx_var + Age + factor(Sex) + ICV, data = demo_f)
  batch  <- factor(demo_f$Site)
  ctx_h  <- t(covbat(dat = ctx_t, bat = batch, mod = mod)$dat.covbat)
  sv_h   <- t(covbat(dat = sv_t,  bat = batch, mod = mod)$dat.covbat)
  bad_rows <- rowSums(ctx_h < 0, na.rm = TRUE) > 0 | rowSums(sv_h < 0, na.rm = TRUE) > 0
}

write.csv(cbind(demo_f, as.data.frame(ctx_h)), file.path(out_dir, "ctx_demo_harmonized.csv"), row.names = FALSE)
write.csv(cbind(demo_f, as.data.frame(sv_h)),  file.path(out_dir, "sv_demo_harmonized.csv"),  row.names = FALSE)

sites <- sort(unique(demo_f$Site))
fac   <- factor(demo_f$Site, levels = sites)
cols  <- setNames(hcl(seq(15, 375, length.out = length(sites) + 1)[seq_along(sites)], 100, 65), sites)

save_qc <- function(pre, post, tag) {
  pca1 <- prcomp(pre, center = TRUE)$x[, 1:2]; pca2 <- prcomp(post, center = TRUE)$x[, 1:2]
  png(file.path(out_dir, paste0("qc_pca_", tag, ".png")), 1750, 750, res = 150)
  layout(matrix(1:3, 1), widths = c(1, 1, 0.28)); par(mar = c(5, 5, 4, 1.5))
  plot(pca1, col = cols[fac], pch = 16, cex = 0.7, xlab = "PC1", ylab = "PC2", main = "Before CovBat")
  plot(pca2, col = cols[fac], pch = 16, cex = 0.7, xlab = "PC1", ylab = "PC2", main = "After CovBat")
  par(mar = c(1, 0, 1, 0)); plot.new(); legend("left", sites, col = cols, pch = 16, pt.cex = 0.9, bty = "n", cex = 0.85)
  dev.off()
  
  m1 <- rowMeans(pre, na.rm = TRUE); m2 <- rowMeans(post, na.rm = TRUE)
  png(file.path(out_dir, paste0("qc_boxplot_", tag, ".png")), 1600, 700, res = 150)
  par(mfrow = c(1, 2), mar = c(7, 5, 4, 2))
  boxplot(m1 ~ fac, col = cols, las = 2, ylim = range(m1, m2), xlab = "", ylab = "Mean across ROIs", main = "Pre-CovBat",  pch = 16, cex = 0.5)
  boxplot(m2 ~ fac, col = cols, las = 2, ylim = range(m1, m2), xlab = "", ylab = "Mean across ROIs", main = "Post-CovBat", pch = 16, cex = 0.5)
  dev.off()
}

save_qc(t(ctx_t), ctx_h, "ctx")
save_qc(t(sv_t),  sv_h,  "sv")