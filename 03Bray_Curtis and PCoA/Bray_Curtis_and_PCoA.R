desktop <- path.expand("~/Desktop")
otu <- read.csv(file.path(desktop, "OTU.csv"), row.names = 1,
                check.names = FALSE, fileEncoding = "UTF-8-BOM")
meta <- read.csv(file.path(desktop, "groups.csv"), colClasses = "character",
                 fileEncoding = "UTF-8-BOM")
stopifnot(all(c("SampleID", "Participant", "Group") %in% names(meta)),
          !anyDuplicated(meta$SampleID), !anyDuplicated(names(otu)))

colours <- c(GL = "#2878B5", SS = "#E68632", PP = "#479D56", PU = "#CC5356")
materials <- names(colours)

# Test material on the complete distance matrix; shuffle labels within participants.
permanova <- function(distance, material, participant) {
  d2 <- as.matrix(distance)^2
  n <- length(material)
  k <- nlevels(material)
  total <- sum(d2[upper.tri(d2)]) / n

  within_ss <- function(labels) {
    sum(vapply(split(seq_len(n), labels), function(i) {
      sum(d2[i, i, drop = FALSE]) / (2 * length(i))
    }, numeric(1)))
  }
  pseudo_f <- function(within) ((total - within) / (k - 1)) / (within / (n - k))

  residual <- within_ss(material)
  if (residual <= 0) stop("PERMANOVA residual sum of squares is zero.")
  observed <- pseudo_f(residual)
  blocks <- split(seq_len(n), participant)
  permutations <- 9999L
  set.seed(666, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  exceed <- 0L
  for (b in seq_len(permutations)) {
    labels <- material
    for (i in blocks) labels[i] <- material[i[sample.int(length(i))]]
    if (pseudo_f(within_ss(labels)) >= observed - 1e-12) exceed <- exceed + 1L
  }
  data.frame(N = n, df_material = k - 1L, df_residual = n - k,
             pseudo_F = observed, R2 = (total - residual) / total,
             P = (exceed + 1) / (permutations + 1), Permutations = permutations)
}

# 95% normal-theory data ellipse based on the plotted sample coordinates.
data_ellipse <- function(xy) {
  angle <- seq(0, 2 * pi, length.out = 241)
  shape <- eigen(cov(xy), symmetric = TRUE)
  radii <- sqrt(pmax(shape$values, 0) * qchisq(0.95, df = 2))
  outline <- cbind(cos(angle), sin(angle)) %*% diag(radii) %*% t(shape$vectors)
  sweep(outline, 2, colMeans(xy), "+")
}

for (contact in c(3, 9)) {
  condition <- paste0("Palm-", contact)
  group_names <- paste(materials, contact, sep = "-")
  samples <- meta[meta$Group %in% group_names, , drop = FALSE]
  stopifnot(all(samples$SampleID %in% names(otu)))
  ids <- names(otu)[names(otu) %in% samples$SampleID]
  samples <- samples[match(ids, samples$SampleID), , drop = FALSE]
  material <- factor(materials[match(samples$Group, group_names)], levels = materials)
  if (anyNA(samples$Participant) || any(!nzchar(trimws(samples$Participant))) ||
      length(unique(samples$Participant)) != 8L ||
      !all(table(samples$Participant, material) == 1L)) {
    stop(condition, ": expected one sample per participant and material (8 x 4).")
  }

  counts <- t(as.matrix(otu[, ids, drop = FALSE]))
  stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
            all(counts == floor(counts)), all(rowSums(counts) > 0))
  relative <- counts / rowSums(counts)
  distance <- dist(relative, method = "manhattan") / 2
  bray <- as.matrix(distance)
  stopifnot(identical(rownames(bray), ids), identical(colnames(bray), ids))
  write.csv(data.frame(SampleID = ids, bray, check.names = FALSE),
            file.path(desktop, paste0(condition, "_Bray_Curtis.csv")), row.names = FALSE)

  fit <- cmdscale(distance, k = 2, eig = TRUE, add = FALSE)
  tol <- max(abs(fit$eig)) * length(ids) * .Machine$double.eps
  if (fit$eig[2] <= tol) stop(condition, ": fewer than two positive PCoA axes.")
  pct <- 100 * fit$eig[1:2] / sum(fit$eig[fit$eig > tol])
  xy <- fit$points
  test <- permanova(distance, material, samples$Participant)

  scores <- data.frame(SampleID = ids, Participant = samples$Participant,
                       Material = material, PC1 = xy[, 1], PC2 = xy[, 2])
  stats <- data.frame(Condition = condition, PC1_pct = pct[1], PC2_pct = pct[2], test)
  write.csv(scores, file.path(desktop, paste0(condition, "_coordinates.csv")), row.names = FALSE)
  write.csv(stats, file.path(desktop, paste0(condition, "_summary.csv")), row.names = FALSE)

  outlines <- lapply(split(seq_along(ids), material), function(i) {
    data_ellipse(xy[i, , drop = FALSE])
  })
  limits <- rbind(xy, do.call(rbind, outlines))
  pdf(file.path(desktop, paste0(condition, "_PCoA.pdf")), width = 7, height = 5.5)
  par(mar = c(4.5, 4.5, 4.5, 1))
  plot(xy, type = "n", asp = 1, bty = "l",
       xlim = range(limits[, 1]), ylim = range(limits[, 2]),
       xlab = sprintf("PC1 (%.2f%%)", pct[1]), ylab = sprintf("PC2 (%.2f%%)", pct[2]))
  abline(h = 0, v = 0, col = "grey80", lty = 3)
  for (m in materials) {
    polygon(outlines[[m]], col = adjustcolor(colours[m], alpha.f = 0.12), border = colours[m])
  }
  points(xy, pch = 21, bg = colours[as.character(material)], col = "white", cex = 1.2)
  title(main = paste(condition, "PCoA"), line = 2.5)
  mtext(sprintf("PERMANOVA   pseudo-F = %.3f   R² = %.3f   P = %.4f",
                test$pseudo_F, test$R2, test$P), side = 3, line = 1.1)
  legend("topright", legend = materials, col = colours, pch = 16, bty = "n", horiz = TRUE)
  dev.off()
}
