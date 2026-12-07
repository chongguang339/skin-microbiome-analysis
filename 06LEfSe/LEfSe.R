desktop <- path.expand("~/Desktop")
out <- file.path(desktop, "LEfSe_results")

# Locate the Conda environment used by the original LEfSe engine.
conda <- c(Sys.getenv("CONDA_EXE"), unname(Sys.which("conda")),
           path.expand(c("~/miniforge3/bin/conda", "~/miniconda3/bin/conda",
                         "~/anaconda3/bin/conda", "/opt/miniconda3/bin/conda",
                         "/opt/anaconda3/bin/conda", "/opt/homebrew/bin/conda")))
conda <- conda[nzchar(conda) & file.access(conda, 1) == 0][1]
if (is.na(conda)) stop("Set CONDA_EXE to the full path to conda, then source this file again.")

# Read the OTU counts in exactly the sample order used by groups.csv.
read_input <- function(name, ...) {
  read.csv(file.path(desktop, name), check.names = FALSE, fileEncoding = "UTF-8-BOM", ...)
}
otu <- read_input("OTU_taxa_summary.csv")
meta <- read_input("groups.csv", colClasses = "character")
stopifnot(all(c("SampleID", "Material", "Contact", "ContactGroup") %in% names(meta)),
          !anyDuplicated(names(otu)), "OTU_ID" %in% names(otu),
          !anyNA(otu$OTU_ID), !anyDuplicated(otu$OTU_ID))
ids <- meta$SampleID
stopifnot(!anyNA(ids), all(nzchar(ids)), !anyDuplicated(ids))
if (!all(ids %in% names(otu))) {
  stop("Samples missing from the OTU table: ", paste(setdiff(ids, names(otu)), collapse = ", "))
}
tax_col <- which(!names(otu) %in% c("OTU_ID", ids))
if (length(tax_col) != 1L) stop("Expected one taxonomy column besides OTU_ID and sample counts.")
x <- as.matrix(otu[, ids, drop = FALSE])
stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), all(colSums(x) > 0))

# Sum counts by lineage at each rank. Each rank uses the original OTU library size.
tax <- strsplit(as.character(otu[[tax_col]]), ";", fixed = TRUE)
stopifnot(!anyNA(otu[[tax_col]]), all(lengths(tax) == 7L))
ranks <- do.call(rbind, lapply(tax, trimws))
path <- ranks[, 1]
blocks <- vector("list", 7)
for (i in seq_along(blocks)) {
  if (i > 1L) path <- paste(path, ranks[, i], sep = "|")
  summed <- rowsum(x, path, reorder = FALSE)
  blocks[[i]] <- summed[order(rownames(summed), method = "radix"), , drop = FALSE]
}
cpm <- sweep(do.call(rbind, blocks), 2, colSums(x), "/") * 1e6

# Use the Conda environment's R libraries when LEfSe calls R through rpy2.
run_lefse <- function(args) {
  cmd <- c("-u", "R_HOME", "-u", "R_LIBS", "-u", "R_LIBS_USER", "-u", "R_LIBS_SITE",
           "PYTHONHASHSEED=0", "OPENBLAS_NUM_THREADS=1", conda, "run", "-n", "lefse",
           "python", args)
  status <- system2("/usr/bin/env", shQuote(cmd))
  if (status != 0L) stop("LEfSe failed. See the Conda / LEfSe message above.")
}

analyse <- function(samples, group) {
  mat <- cpm[, samples, drop = FALSE]
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  features <- rownames(mat)
  keys <- sprintf("F%05d", seq_along(features) - 1L)
  job <- tempfile("lefse_")
  dir.create(job)
  on.exit(unlink(job, recursive = TRUE))
  input <- file.path(job, "abundance.tsv")
  formatted <- file.path(job, "formatted.in")
  raw <- file.path(job, "results.res")
  writeLines(c(paste(c("class", sub("Palm skin", "Palm_skin", group, fixed = TRUE)), collapse = "\t"),
               paste(c("sample_id", samples), collapse = "\t")), input)
  values <- matrix(sprintf("%.17g", mat), nrow = nrow(mat))
  write.table(cbind(keys, values), input, append = TRUE, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  run_lefse(c("-m", "lefse.lefse_format_input", input, formatted, "-c", "1", "-u", "2", "-o", "-1"))
  # Keep the rpy2 compatibility setting used by the supplied Python script.
  entry <- paste("import rpy2.robjects as ro", "ro.r._invisible = False",
                 "from lefse.lefse_run import lefse_run", "lefse_run()", sep = "; ")
  run_lefse(c("-c", entry, formatted, raw, "-a", "0.05", "-l", "4",
              "--wilc", "0", "-b", "30", "-f", "0.67"))

  res <- read.delim(raw, header = FALSE, quote = "", colClasses = "character",
                    col.names = c("id", "log_abundance", "group", "lda", "reported_p"))
  index <- match(res$id, keys)
  stopifnot(!anyNA(index))
  taxon <- sub("^.*\\|", "", features[index])
  keep <- !is.na(res$lda) & nzchar(res$lda) & grepl("^[pcofgs]__", taxon)
  idx <- index[keep]
  result <- data.frame(feature = features[idx], enrich_group = sub("Palm_skin", "Palm skin",
                       res$group[keep], fixed = TRUE), ef_lda = as.numeric(res$lda[keep]),
                       pvalue = vapply(idx, function(i) kruskal.test(mat[i, ], group)$p.value,
                                       numeric(1)), taxon = taxon[keep])
  stopifnot(all(is.finite(result$ef_lda)), all(result$enrich_group %in% group))
  result[order(result$enrich_group, -result$ef_lda, result$feature), , drop = FALSE]
}

colours <- c(GL = "#BD3D38", PU = "#4765AA", PP = "#8A54A2", SS = "#398452",
             "Palm skin" = "#BD3D38", "Palm-3" = "#398452", "Palm-9" = "#4765AA")

plot_result <- function(result, title, file) {
  labels <- result$taxon
  repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[repeated] <- result$feature[repeated]
  margin <- max(c(1.8, nchar(labels, type = "width") * 0.074 + 0.25))
  pdf(file, width = margin + 5.5, height = max(4, 1.8 + 0.22 * nrow(result)))
  on.exit(dev.off())
  if (!nrow(result)) {
    plot.new()
    title(main = title)
    text(0.5, 0.5, "No taxa met the reporting thresholds.")
    return(invisible(NULL))
  }
  par(mai = c(0.65, margin, 0.85, 0.25), las = 1)
  i <- rev(seq_len(nrow(result)))
  barplot(result$ef_lda[i], names.arg = labels[i], col = colours[result$enrich_group[i]],
          horiz = TRUE, border = NA, cex.names = 0.8, xlab = "LDA score (log10)",
          xlim = c(0, max(result$ef_lda) * 1.05))
  title(main = title, line = 2.4)
  groups <- unique(result$enrich_group)
  legend(par("usr")[1], par("usr")[4], xjust = 0, yjust = 0, xpd = NA,
         legend = groups, fill = colours[groups], border = NA, bty = "n",
         horiz = TRUE, cex = 0.84)
}

# One material comparison per contact condition, plus the overall contact-group comparison.
contacts <- c("Palm skin", "Palm-3", "Palm-9")
materials <- c("GL", "PU", "PP", "SS")
stopifnot(setequal(meta$ContactGroup, contacts), !anyNA(meta$ContactGroup))
dir.create(out, showWarnings = FALSE)
for (panel in c("Palm-3", "Palm-9", "Overall")) {
  if (panel == "Overall") {
    sel <- seq_along(ids)
    group <- meta$ContactGroup
  } else {
    sel <- which(meta$Contact == sub("Palm-", "", panel, fixed = TRUE))
    stopifnot(setequal(sel, which(meta$ContactGroup == panel)))
    group <- meta$Material[sel]
    stopifnot(setequal(group, materials))
  }
  result <- analyse(ids[sel], group)
  prefix <- file.path(out, paste0("LEfSe_", panel))
  write.csv(result, paste0(prefix, ".csv"), row.names = FALSE)
  plot_result(result, panel, paste0(prefix, ".pdf"))
}
