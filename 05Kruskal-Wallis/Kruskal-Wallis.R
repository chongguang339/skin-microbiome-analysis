desktop <- path.expand("~/Desktop")
out <- file.path(desktop, "Species_rank_tests")
counts <- as.matrix(read.csv(file.path(desktop, "allsample.species.abundance.csv"),
                             row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM"))
meta <- read.csv(file.path(desktop, "groups.csv"), colClasses = "character", fileEncoding = "UTF-8-BOM")

sample_key <- function(x) sub("-[0-9]+$", "", trimws(x))
stopifnot(all(c("SampleID", "ContactGroup", "Material") %in% names(meta)))
ids <- sample_key(colnames(counts))
keys <- sample_key(meta$SampleID)
stopifnot(!anyNA(keys), all(nzchar(keys)), !anyDuplicated(ids), !anyDuplicated(keys),
          setequal(ids, keys), is.numeric(counts), all(is.finite(counts)), all(counts >= 0))
counts <- counts[rownames(counts) != "Unassigned", match(keys, ids), drop = FALSE]
stopifnot(all(colSums(counts) > 0))
relative <- sweep(counts, 2, colSums(counts), "/")
dir.create(out, showWarnings = FALSE)

analyse <- function(panel, x, group) {
  samples <- split(seq_along(group), group)
  stopifnot(!anyNA(group), all(lengths(samples) >= 2))
  x <- x[apply(x, 1, function(v) max(v) > min(v)), , drop = FALSE]
  if (!nrow(x)) stop(panel, ": no species vary among samples.")

  p <- apply(x, 1, function(v) kruskal.test(v, group)$p.value)
  rows <- order(p, rownames(x), method = "radix")
  x <- x[rows, , drop = FALSE]
  p <- unname(p[rows])
  result <- data.frame(Species = rownames(x), P_KW = p, Q_BH = p.adjust(p, "BH"),
                       Rank = seq_along(p), Shown_in_PDF = seq_along(p) <= 20)
  top <- which(result$Shown_in_PDF)
  means <- do.call(cbind, lapply(samples, function(i) rowMeans(x[, i, drop = FALSE])))
  sds <- do.call(cbind, lapply(samples, function(i) apply(x[, i, drop = FALSE], 1, sd)))
  for (g in names(samples)) {
    result[[paste0("N_", g)]] <- length(samples[[g]])
    result[[paste0("Mean_", g)]] <- means[, g]
    result[[paste0("SD_", g)]] <- sds[, g]
  }

  # Nemenyi chi-square comparisons using pooled midranks and their tie-adjusted variance.
  pairs <- combn(names(samples), 2)
  n <- lengths(samples)
  pair_p <- matrix(NA_real_, nrow(x), ncol(pairs))
  for (i in which(result$Q_BH < 0.05)) {
    ranks <- rank(x[i, ], ties.method = "average")
    avg <- tapply(ranks, group, mean)
    a <- pairs[1, ]
    b <- pairs[2, ]
    statistic <- (avg[a] - avg[b])^2 / (var(ranks) * (1 / n[a] + 1 / n[b]))
    pair_p[i, ] <- pchisq(statistic, df = length(samples) - 1, lower.tail = FALSE)
  }
  colnames(pair_p) <- paste("P_Nemenyi", pairs[1, ], "vs", pairs[2, ], sep = "_")
  prefix <- file.path(out, panel)
  write.csv(cbind(result, pair_p), paste0(prefix, "_results.csv"), row.names = FALSE, na = "")

  # barplot supplies the bar positions used for the SD bars and pairwise brackets.
  heights <- t(means[top, , drop = FALSE])
  errors <- t(sds[top, , drop = FALSE])
  upper <- heights + errors
  step <- 0.045 * max(upper)
  sig <- pair_p[top, , drop = FALSE] < 0.05
  ceiling_y <- apply(upper, 2, max)
  limit <- max(ceiling_y + step * (rowSums(sig, na.rm = TRUE) + 1))
  pdf(paste0(prefix, ".pdf"), width = 15, height = 8)
  on.exit(dev.off())
  par(mar = c(14, 5, 3, 1))
  mid <- barplot(heights, beside = TRUE, las = 2, cex.names = 0.68, border = NA,
                 names.arg = result$Species[top], col = c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728")[seq_along(samples)],
                 ylim = c(0, limit * 1.08), main = panel, ylab = "Relative abundance (mean ± SD)",
                 legend.text = names(samples), args.legend = list(x = "topright", horiz = TRUE, bty = "n"))
  segments(mid, pmax(heights - errors, 0), mid, upper)
  segments(mid - 0.15, upper, mid + 0.15, upper)
  for (i in seq_along(top)) {
    for (j in which(sig[i, ])) {
      ends <- mid[match(pairs[, j], names(samples)), i]
      ceiling_y[i] <- ceiling_y[i] + step
      y <- ceiling_y[i]
      lines(rep(ends, each = 2), c(y - step/5, y, y, y - step/5))
      text(mean(ends), y + step/5, if (pair_p[top[i], j] < 0.01) "**" else "*", cex = 0.65)
    }
  }
}

conditions <- c("Palm skin", "Palm-3", "Palm-9")
analyse("Overall", relative, factor(meta$ContactGroup, levels = conditions))
for (condition in conditions[-1]) {
  keep <- meta$ContactGroup == condition
  analyse(condition, relative[, keep, drop = FALSE], factor(meta$Material[keep], levels = c("GL", "SS", "PP", "PU")))
}
