demo_csv <- "demo_combined.csv"; cortex_csv <- "ctx_combined.csv"; out <- "results_covbat"
thr <- 20          
pc_var <- 0.95    
dir.create(out, showWarnings = FALSE)

na <- c("", "NA", "NaN")
demo <- read.csv(demo_csv, check.names = FALSE, na.strings = na)
ctx  <- read.csv(cortex_csv, check.names = FALSE, na.strings = na)
stopifnot(!anyDuplicated(demo[[1]]), !anyDuplicated(ctx[[1]]), setequal(demo[[1]], ctx[[1]]))
d <- cbind(demo, ctx[match(demo[[1]], ctx[[1]]), -1])                 
roi <- grep("^[LR]_", names(ctx)[-1], value = TRUE)

t2 <- table(d$Site, d$Dx)
tab <- cbind(t2, total = rowSums(t2)); print(tab)      
write.csv(tab, file.path(out, "site_audit.csv"))
d <- d[d$Site %in% rownames(tab)[tab[, "total"] > thr], ]
d <- d[complete.cases(d[c("Site", "Dx", "SDx", "Age", "Sex", "ICV", roi)]), ]

x <- as.matrix(d[roi])
z <- apply(x, 2, function(v) ave(v, d$Site, FUN = function(s) (s - mean(s)) / sd(s)))
bad <- rowSums(x < 1 | x > 5) > 0 | rowSums(abs(z) > 4, na.rm = TRUE) > 0
cat("Excluded:", sum(bad), "subjects\n"); print(table(d$Site[bad]))
d <- d[!bad, ]

roi <- roi[sapply(d[roi], sd) > 0]                        
cat("Final:", nrow(d), "subjects,", length(unique(d$Site)), "sites,", length(roi), "ROIs\n")

d$Site <- factor(d$Site); d$SDx <- factor(d$SDx); d$Sex <- factor(d$Sex)
mod  <- model.matrix(~ SDx + scale(Age) + Sex + scale(ICV), d)
full <- model.matrix(~ Site + SDx + Age + Sex + ICV, d)
stopifnot(qr(full)$rank == ncol(full))                    

before <- as.matrix(d[roi])
fit <- CovBat::covbat(dat = t(before), bat = d$Site, mod = mod,
                      percent.var = pc_var, n.pc = NULL, train = NULL,
                      mean.only = FALSE, std.var = TRUE, resid = FALSE,
                      eb = TRUE, parametric = TRUE, score.eb = FALSE,
                      score.parametric = TRUE, verbose = FALSE)
after <- t(fit$dat.covbat); dimnames(after) <- dimnames(before)
stopifnot(dim(after) == dim(before), is.finite(after))

red <- full[, !grepl("^Site", colnames(full))]
print(sapply(list(before = before, after = after), function(y)
  median(1 - colSums(lm.fit(full, y)$residuals^2) / colSums(lm.fit(red, y)$residuals^2))))


rb <- lm.fit(mod, before)$residuals; ra <- lm.fit(mod, after)$residuals
pca <- prcomp(rb, scale. = TRUE)
cols <- hcl.colors(nlevels(d$Site), "Dark 3")
png(file.path(out, "pca_by_site.png"), width = 1800, height = 900, res = 150); par(mfrow = c(1, 2))
for (i in 1:2) plot(predict(pca, list(rb, ra)[[i]])[, 1:2], col = cols[d$Site], pch = 16, cex = .5,
                    main = c("Before CovBat", "After CovBat")[i])
legend("topright", levels(d$Site), col = cols, pch = 16, cex = .6)
dev.off()

d[roi] <- as.data.frame(after)
write.csv(d, file.path(out, "ctx_covbat.csv"), row.names = FALSE, na = "")
