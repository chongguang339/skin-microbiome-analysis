#pairwise Pearson correlations for each sampling visit.
desktop <- path.expand("~/Desktop")
features <- read.csv(file.path(desktop, "feature_tax_even.csv"), row.names = 1,
                     check.names = FALSE)
groups <- read.csv(file.path(desktop, "phone_palm_groups.csv"), stringsAsFactors = FALSE)
counts <- as.matrix(features)

stopifnot(!anyDuplicated(groups$SampleID), !anyDuplicated(colnames(counts)),
          setequal(groups$SampleID, colnames(counts)), is.numeric(counts),
          all(is.finite(counts)), all(counts >= 0), all(colSums(counts) > 0))

for (visit in c("Initial", "Second")) {
  g <- groups[groups$Sampling == visit, ]
  # Match the figure: phones first, then palms, each in participant order 1-10.
  types <- c("MpS", "PaS")
  g <- g[order(match(g$SampleType, types), g$Participant), ]
  stopifnot(identical(g$SampleType, rep(types, each = 10)),
            identical(as.integer(g$Participant), rep(1:10, 2)))

  x <- counts[, g$SampleID, drop = FALSE]
  pearson <- cor(x, method = "pearson")
  stopifnot(all(is.finite(pearson)))
  write.csv(pearson, file.path(desktop, paste0("Pearson_", visit, ".csv")))
}
