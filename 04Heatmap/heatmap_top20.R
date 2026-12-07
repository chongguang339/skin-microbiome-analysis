# Optional: Rscript heatmap_top20.R /path/to/input_folder
args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1] else path.expand("~/Desktop")
out <- file.path(folder, "Heatmap_Top20")
if (!requireNamespace("pheatmap", quietly = TRUE)) stop("Install the R package 'pheatmap' first.")

counts <- as.matrix(read.csv(file.path(folder, "allsample.species.abundance.csv"),
                             row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM"))
meta <- read.csv(file.path(folder, "groups.csv"), colClasses = "character",
                 check.names = FALSE, fileEncoding = "UTF-8-BOM")
stopifnot(all(c("SampleID", "Material", "ContactGroup") %in% names(meta)),
          is.numeric(counts), all(is.finite(counts)), all(counts >= 0), all(colSums(counts) > 0))

# Match sample IDs in abundance-table order, allowing terminal replicate suffixes.
sample_key <- function(x) sub("-[0-9]+$", "", trimws(x))
ids <- sample_key(colnames(counts))
keys <- sample_key(meta$SampleID)
stopifnot(!anyNA(keys), all(nzchar(keys)), !anyDuplicated(ids), !anyDuplicated(keys),
          setequal(ids, keys))
meta <- meta[match(ids, keys), , drop = FALSE]
stopifnot(setequal(meta$ContactGroup, c("Palm skin", "Palm-3", "Palm-9")))
relative <- sweep(counts, 2, colSums(counts), "/")
dir.create(out, showWarnings = FALSE)

colours <- colorRampPalette(c("#4575B4", "#77A6CE", "#A4CCE2", "#D4EBF4",
                              "#EEF8DF", "#FFFFBF", "#FEEBA1", "#FECE84",
                              "#FC9A63", "#ED6343", "#D73027"))(100)

make_panel <- function(name, selected, group) {
  a <- relative[, selected, drop = FALSE]
  labels <- group[selected]
  if (name != "Overall") stopifnot(setequal(labels, c("GL", "SS", "PP", "PU")))

  # Rank on individual samples. Unassigned contributes to sample totals only.
  abundance <- rowMeans(a)
  ranking <- sort(abundance[names(abundance) != "Unassigned"], decreasing = TRUE)
  stopifnot(length(ranking) >= 20L)
  top <- names(ranking)[seq_len(20L)]
  means <- vapply(unique(labels), function(g) {
    rowMeans(a[top, labels == g, drop = FALSE]) * 100
  }, numeric(20))
  rownames(means) <- top
  z <- t(scale(t(means)))
  if (any(!is.finite(z))) stop(name, ": undefined row Z-score for ",
                               paste(top[rowSums(!is.finite(z)) > 0], collapse = ", "))

  row_tree <- hclust(dist(z), method = "complete")
  col_tree <- hclust(dist(t(z)), method = "complete")
  ordered <- z[row_tree$order, col_tree$order, drop = FALSE]
  prefix <- file.path(out, paste0(name, "_Top20"))
  write.csv(data.frame(Species = rownames(ordered), ordered, check.names = FALSE),
            paste0(prefix, "_Zscore.csv"), row.names = FALSE)

  pheatmap::pheatmap(z, scale = "none", cluster_rows = row_tree, cluster_cols = col_tree,
    color = colours, breaks = seq(min(z), max(z), length.out = 101), border_color = "white",
    cellwidth = 16, cellheight = 16, treeheight_row = 35, treeheight_col = 35,
    fontsize_row = 10, fontsize_col = 11, angle_col = "45",
    legend_breaks = seq(ceiling(min(z) * 2) / 2, floor(max(z) * 2) / 2, by = 0.5),
    main = name, filename = paste0(prefix, ".pdf"), silent = TRUE)
}

make_panel("Overall", rep(TRUE, ncol(relative)), meta$ContactGroup)
for (condition in c("Palm-3", "Palm-9")) {
  make_panel(condition, meta$ContactGroup == condition, meta$Material)
}
