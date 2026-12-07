# The first worksheet contains OTU IDs in column 1 and raw counts in the sample columns.
input_file <- "OTU.csv"
output_file <- "OTU_clr_transformed.csv"

otu_table <- readxl::read_excel(input_file, sheet = 1)
if (nrow(otu_table) == 0L || ncol(otu_table) < 2L) {
  stop("The worksheet must contain at least one OTU and one sample.", call. = FALSE)
}

counts <- as.data.frame(otu_table[-1])
rownames(counts) <- as.character(otu_table[[1]])
counts <- as.matrix(counts)
counts[is.na(counts)] <- 0
if (!is.numeric(counts) || any(!is.finite(counts)) || any(counts < 0)) {
  stop("Sample columns must contain finite, non-negative counts.", call. = FALSE)
}
counts <- round(counts)

# Add 1 to every count and apply CLR across OTUs within each sample.
clr_values <- compositions::clr(t(counts + 1))
write.csv(clr_values, file = output_file, row.names = TRUE)
