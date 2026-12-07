# SourceTracker v1.0.1 (Knights et al., 2011). Fit each material/contact group separately.
# Rscript run_sourcetracker.R [input.csv] [output.csv] [mapping.tsv or directory]

input_file <- "otu_counts.csv"
output_file <- "sourcetracker_proportions.csv"
mapping_path <- ""  # Empty: build separate mappings from the input sample IDs.
core_file <- "SourceTracker.r"

random_seed <- 666L
source_depth <- 1000L
sink_depth <- 1000L
burnin <- 100L
nrestarts <- 10L
alpha1 <- 0.001
alpha2 <- 0.1
beta <- 0.01

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript run_sourcetracker.R [input.csv] [output.csv] [mapping.tsv or directory]")
if (length(args) >= 1L) input_file <- args[[1L]]
if (length(args) >= 2L) output_file <- args[[2L]]
if (length(args) == 3L) mapping_path <- args[[3L]]
source(core_file, local = TRUE)

otu <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = c(OTU = "character"), row.names = NULL,
                fill = FALSE, fileEncoding = "UTF-8-BOM")
if (names(otu)[1L] != "OTU" || nrow(otu) < 2L) {
  stop("Expected an OTU column followed by sample counts, with at least two OTUs.")
}
if (anyNA(otu$OTU) || any(!nzchar(trimws(otu$OTU))) || anyDuplicated(otu$OTU)) {
  stop("OTU IDs must be present and unique.")
}
sample_ids <- names(otu)[-1L]
if (anyNA(sample_ids) || any(!nzchar(sample_ids)) || anyDuplicated(sample_ids)) {
  stop("Sample IDs must be present and unique.")
}
palm_ids <- paste0("P", 1:8)
group_key <- function(ids) paste(substr(ids, 1L, 2L), substr(ids, 4L, 4L), sep = "_")

if (!nzchar(mapping_path)) {
  cups <- setdiff(sample_ids, palm_ids)
  if (!length(cups)) stop("No cup samples found.")
  maps <- lapply(split(cups, group_key(cups)), function(ids) {
    samples <- c(palm_ids, ids)
    data.frame(sample = samples, Env = samples,
               SourceSink = c(rep("source", length(palm_ids)), rep("sink", length(ids))),
               stringsAsFactors = FALSE)
  })
} else {
  files <- if (dir.exists(mapping_path)) {
    list.files(mapping_path, pattern = "\\.tsv$", full.names = TRUE, ignore.case = TRUE)
  } else {
    mapping_path
  }
  if (!length(files) || !all(file.exists(files))) stop("No mapping TSV files found at ", mapping_path)
  maps <- lapply(files, function(path) {
    map <- read.delim(path, colClasses = "character", check.names = FALSE, comment.char = "",
                      fileEncoding = "UTF-8-BOM", fill = FALSE)
    if (names(map)[1L] %in% c("#SampleID", "SampleID")) names(map)[1L] <- "sample"
    if (!all(c("sample", "Env", "SourceSink") %in% names(map))) {
      stop("Expected sample, Env and SourceSink columns in ", path)
    }
    map[c("sample", "Env", "SourceSink")]
  })
  names(maps) <- basename(files)
}

# Validate every selected group before starting any model.
for (i in seq_along(maps)) {
  map <- maps[[i]]
  label <- names(maps)[i]
  if (nrow(map) != 16L || anyNA(map) || anyDuplicated(map$sample) ||
      !all(map$SourceSink %in% c("source", "sink")) || !identical(map$sample, map$Env)) {
    stop(label, ": expected 16 distinct sample IDs, Env equal to sample, and source/sink roles.")
  }
  sources <- map$sample[map$SourceSink == "source"]
  cups <- map$sample[map$SourceSink == "sink"]
  if (!setequal(sources, palm_ids) || length(cups) != 8L ||
      !all(grepl("^(GL|SS|PP|PU)[1-8][39](-[0-9]+)?$", cups)) ||
      length(unique(group_key(cups))) != 1L || anyDuplicated(substr(cups, 3L, 3L))) {
    stop(label, ": expected P1-P8 and one cup per participant for one GL, SS, PP or PU contact group.")
  }
  missing <- setdiff(map$sample, sample_ids)
  if (length(missing)) stop(label, ": IDs missing from the OTU table: ", paste(missing, collapse = ", "))
  cups <- cups[order(substr(cups, 3L, 3L))]
  maps[[i]] <- map[match(c(palm_ids, cups), map$sample), , drop = FALSE]
  names(maps)[i] <- group_key(cups[1L])
}
if (anyDuplicated(names(maps))) stop("Each material/contact group must have exactly one mapping.")

selected <- unique(unlist(lapply(maps, function(map) map$sample), use.names = FALSE))
counts <- t(as.matrix(otu[selected]))
colnames(counts) <- otu$OTU
if (!is.numeric(counts) || any(!is.finite(counts)) || any(counts < 0) ||
    any(counts != trunc(counts)) || any(counts > .Machine$integer.max)) {
  stop("Selected sample columns must contain nonnegative integer read counts.")
}
empty <- rownames(counts)[rowSums(counts) == 0]
if (length(empty)) stop("Samples with zero total reads: ", paste(empty, collapse = ", "))

# Use the original rarefy() one sample at a time for compatibility with modern R.
rarefy_samples <- function(x, depth) {
  if (depth == 0L) return(x)
  for (i in which(rowSums(x) > depth)) x[i, ] <- rarefy(x[i, ], maxdepth = depth)
  x
}

run_group <- function(map) {
  source_ids <- map$sample[map$SourceSink == "source"]
  cup_ids <- map$sample[map$SourceSink == "sink"]
  message("Fitting ", group_key(cup_ids[1L]), " with 8 palms and 8 cups.")
  # Resetting the seed makes a standalone group run reproducible within a batch.
  set.seed(random_seed)
  sources <- rarefy_samples(counts[source_ids, , drop = FALSE], source_depth)
  model <- sourcetracker(sources, envs = source_ids, rarefaction_depth = NULL)
  sinks <- rarefy_samples(counts[cup_ids, , drop = FALSE], sink_depth)
  fit <- predict(model, test = as.data.frame(sinks, optional = TRUE),
                 rarefaction_depth = NULL, burnin = burnin, nrestarts = nrestarts,
                 ndraws.per.restart = 1L, delay = 10L, alpha1 = alpha1,
                 alpha2 = alpha2, beta = beta, full.results = FALSE)
  fractions <- fit$proportions[cup_ids, c(source_ids, "Unknown"), drop = FALSE]
  if (any(!is.finite(fractions)) || any(fractions < 0) ||
      any(abs(rowSums(fractions) - 1) > 1e-6)) {
    stop("Invalid source proportions for ", group_key(cup_ids[1L]))
  }
  paired_palm <- paste0("P", substr(cup_ids, 3L, 3L))
  paired_column <- match(paired_palm, colnames(fractions))
  data.frame(sample_id = cup_ids, material = substr(cup_ids, 1L, 2L),
             condition = paste0("Palm-", substr(cup_ids, 4L, 4L)), paired_palm = paired_palm,
             fractions, paired_palm_fraction = fractions[cbind(seq_along(cup_ids), paired_column)],
             row.names = NULL, check.names = FALSE)
}

results <- lapply(maps, run_group)
group_dir <- paste0(tools::file_path_sans_ext(output_file), "_by_group")
for (key in names(maps)) {
  folder <- file.path(group_dir, key)
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
  write.table(maps[[key]], file.path(folder, "mapping.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
  write.csv(results[[key]], file.path(folder, "proportions.csv"), row.names = FALSE)
}
write.csv(do.call(rbind, unname(results)), output_file, row.names = FALSE)
message("Wrote ", length(results), " separately fitted groups to ", group_dir, " and ", output_file)
