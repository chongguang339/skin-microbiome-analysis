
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
  totals <- colSums(x)
  # Bray-Curtis = sum of absolute count differences / sum of both sample totals.
  differences <- as.matrix(dist(t(x), method = "manhattan"))
  bray <- differences / outer(totals, totals, "+")
  write.csv(bray, file.path(desktop, paste0("Bray_Curtis_", visit, ".csv")))
}
