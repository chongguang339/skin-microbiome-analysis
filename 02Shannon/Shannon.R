library(ggplot2)

desktop <- path.expand("~/Desktop")
otu <- read.csv(file.path(desktop, "OTU.csv"), row.names = 1,
                check.names = FALSE, fileEncoding = "UTF-8-BOM")
groups <- read.csv(file.path(desktop, "groups.csv"), colClasses = "character",
                   fileEncoding = "UTF-8-BOM")

# Match each sample to its OTU count column.
stopifnot(all(c("SampleID", "Group") %in% names(groups)))
ids <- groups$SampleID
stopifnot(!anyNA(ids), all(nzchar(ids)), !anyDuplicated(ids),
          !anyDuplicated(names(otu)), all(ids %in% names(otu)),
          !anyNA(groups$Group), all(nzchar(groups$Group)))
counts <- as.matrix(otu[, ids, drop = FALSE])
stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)), all(colSums(counts) > 0))

# Shannon index in bits, calculated separately for each sample.
shannon <- apply(counts, 2, function(x) {
  p <- x[x > 0] / sum(x)
  -sum(p * log2(p))
})
result <- data.frame(SampleID = ids, Group = factor(groups$Group, levels = unique(groups$Group)),
                     Shannon = unname(shannon))
write.csv(result, file.path(desktop, "shannon_results.csv"), row.names = FALSE)

# Reproduce the original exploratory, sample-level Welch comparisons.
values <- split(result$Shannon, result$Group)
pairs <- as.data.frame(t(combn(names(values), 2)), stringsAsFactors = FALSE)
names(pairs) <- c("Group1", "Group2")
pairs$P_unadjusted <- mapply(function(a, b) {
  t.test(values[[a]], values[[b]], paired = FALSE, var.equal = FALSE,
         alternative = "two.sided")$p.value
}, pairs$Group1, pairs$Group2)
write.csv(pairs, file.path(desktop, "shannon_welch_tests.csv"), row.names = FALSE)

# Use group positions for both the violins and the comparison brackets.
result$x <- as.integer(result$Group)
fig <- ggplot(result, aes(x, Shannon, group = Group)) +
  geom_violin(aes(fill = Group), scale = "width", trim = TRUE, width = 0.7) +
  geom_point(position = position_jitter(width = 0.07, height = 0, seed = 1),
             size = 1.2, alpha = 0.65) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "white", size = 2.3) +
  scale_fill_brewer(palette = "Set3", guide = "none") +
  scale_x_continuous(breaks = seq_along(values), labels = names(values)) +
  labs(x = NULL, y = "Shannon index (log2)",
       caption = "Small dots: samples. White circles: medians. Brackets: unadjusted Welch P < 0.05.") +
  theme_classic()

sig <- subset(pairs, P_unadjusted < 0.05)
if (nrow(sig) > 0) {
  left <- match(sig$Group1, names(values))
  right <- match(sig$Group2, names(values))
  step <- 0.12 * diff(range(result$Shannon))
  y <- max(result$Shannon) + step * seq_len(nrow(sig))
  fig <- fig +
    annotate("segment", x = left, xend = right, y = y, yend = y) +
    annotate("segment", x = c(left, right), xend = c(left, right),
             y = rep(y, 2), yend = rep(y - 0.18 * step, 2)) +
    annotate("text", x = (left + right) / 2, y = y + 0.28 * step,
             label = paste0("P = ", format.pval(sig$P_unadjusted, digits = 2)), size = 3)
}
ggsave(file.path(desktop, "shannon_violin.pdf"), plot = fig, width = 8,
       height = 4.5 + 0.18 * nrow(sig))
