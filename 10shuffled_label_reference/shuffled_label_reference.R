# Exact participant-level shuffled-label reference comparison.

input_file <- "cup_palm_distances.csv"
output_file <- "comparison_summary.csv"
details_file <- "sample_details.csv"

palm_ids <- paste0("P", 1:8)

rank_cup_samples <- function(sheet, palm_ids) {
  details <- list()
  for (header in c(1L, 10L, 19L, 28L)) {
    material <- substr(sheet[header, 2L], 1L, 2L)
    rows <- header + seq_along(palm_ids)

    for (contacts in c(3L, 9L)) {
      id_column <- if (contacts == 3L) 1L else 10L
      columns <- id_column + seq_along(palm_ids)
      sample_ids <- sheet[header, columns]
      row_ids <- sheet[rows, id_column]
      if (!identical(sort(row_ids), palm_ids)) {
        stop("Expected palm IDs P1-P8 in each distance block.")
      }

      pattern <- paste0("^", material, "[1-8]", contacts, "($|[-_.])")
      handlers <- paste0("P", substr(sample_ids, 3L, 3L))
      if (is.na(material) || !grepl("^[A-Z]{2}$", material) ||
          anyNA(sample_ids) || !all(grepl(pattern, sample_ids)) ||
          !identical(sort(handlers), palm_ids)) {
        stop("Invalid cup sample IDs at worksheet row ", header, ", Palm-", contacts, ".")
      }

      cells <- sheet[rows, columns, drop = FALSE]
      distances <- matrix(suppressWarnings(as.numeric(cells)), nrow = length(rows))
      if (any(!is.finite(distances)) || any(distances < 0 | distances > 1)) {
        stop("Expected eight Bray-Curtis distances in [0, 1] per cup sample.")
      }

      # An exact tie is resolved by the first palm in the corresponding block.
      first <- apply(distances, 2L, which.min)
      minimum <- distances[cbind(first, seq_along(first))]
      details[[length(details) + 1L]] <- data.frame(
        material = material, condition = paste0("Palm-", contacts), sample_id = sample_ids,
        handler = handlers, top_palm = row_ids[first], minimum_distance = minimum,
        palms_at_minimum = colSums(sweep(distances, 2L, minimum, "==")),
        concordant = row_ids[first] == handlers, stringsAsFactors = FALSE
      )
    }
  }
  samples <- do.call(rbind, details)
  if (length(unique(samples$material)) != 4L || anyDuplicated(samples$sample_id) > 0L) {
    stop("Expected four materials and unique cup sample IDs.")
  }
  samples
}

all_label_orders <- function(ids) {
  if (length(ids) == 1L) return(matrix(ids, nrow = 1L))
  blocks <- lapply(ids, function(first) {
    cbind(first, all_label_orders(ids[ids != first]))
  })
  do.call(rbind, blocks)
}

compare_labels <- function(details, palm_ids) {
  orders <- all_label_orders(palm_ids)
  top_index <- match(details$top_palm, palm_ids)
  palm3 <- details$condition == "Palm-3"
  palm9 <- details$condition == "Palm-9"

  # Apply the same participant label mapping to all materials and both conditions.
  count_matches <- function(labels) {
    hits <- labels[top_index] == details$handler
    c("Palm-3" = sum(hits[palm3]), "Palm-9" = sum(hits[palm9]), "Combined" = sum(hits))
  }
  observed <- count_matches(palm_ids)
  reference <- t(apply(orders, 1L, count_matches))
  tail_counts <- colSums(sweep(reference, 2L, observed, ">="))
  n_samples <- c(sum(palm3), sum(palm9), nrow(details))
  data.frame(
    group = names(observed), n_samples = n_samples, n_concordant = unname(observed),
    concordance_pct = 100 * unname(observed) / n_samples,
    n_at_least_observed = unname(tail_counts), n_assignments = nrow(orders),
    reference_p = unname(tail_counts) / nrow(orders), stringsAsFactors = FALSE
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one input file (CSV or Excel workbook).")
if (length(args) == 1L) input_file <- args[[1L]]
if (!file.exists(input_file) && interactive() && length(args) == 0L) input_file <- file.choose()
if (!file.exists(input_file)) stop("Input file not found: ", input_file)

if (tolower(tools::file_ext(input_file)) == "csv") {
  sheet <- read.csv(input_file, header = FALSE, colClasses = "character",
                    nrows = 36L, check.names = FALSE)
} else {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install the R package 'readxl'.")
  sheet <- readxl::read_excel(input_file, sheet = 1L, range = "A1:R36",
                              col_names = FALSE, col_types = "text", .name_repair = "minimal")
}
sheet <- as.matrix(sheet)
dimnames(sheet) <- NULL
sheet[] <- trimws(sheet)
sample_details <- rank_cup_samples(sheet, palm_ids)
comparison_summary <- compare_labels(sample_details, palm_ids)
print(comparison_summary, row.names = FALSE, digits = 8)
write.csv(comparison_summary, file = output_file, row.names = FALSE)
write.csv(sample_details, file = details_file, row.names = FALSE)
