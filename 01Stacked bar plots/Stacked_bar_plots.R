indir <- path.expand("~/Desktop")
outdir <- file.path(indir, 'Fig2A_Top20')
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
ranks <- c('phylum', 'family', 'genus', 'species')
materials <- c('GL', 'SS', 'PP', 'PU')
group_ids <- c('Palm skin', paste0('Palm-3_', materials), paste0('Palm-9_', materials))

read_counts <- function(rank) {
  d <- read.csv(
    file.path(indir, paste0('allsample.', rank, '.abundance.csv')),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  stopifnot(
    !anyDuplicated(d[[1]]),
    !anyDuplicated(names(d)[-1]),
    all(vapply(d[-1], is.numeric, logical(1)))
  )
  x <- as.matrix(d[-1])
  rownames(x) <- d[[1]]
  stopifnot(
    all(is.finite(x)),
    all(x >= 0),
    all(x == floor(x)),
    all(colSums(x) > 0)
  )
  x
}

make_groups <- function(samples) {
  g <- list('Palm skin' = paste0('P', 1:8))
  for (n in c(3, 9)) {
    for (mat in materials) {
      ids <- vapply(1:8, function(i) {
        id <- paste0(mat, i, n)
        hit <- samples[samples %in% c(id, paste0(id, '-2'))]
        if (length(hit) != 1L) stop('Missing or ambiguous sample: ', id)
        hit
      }, character(1))
      g[[paste0('Palm-', n, '_', mat)]] <- ids
    }
  }
  stopifnot(
    all(unlist(g) %in% samples),
    !anyDuplicated(unlist(g)),
    identical(names(g), group_ids)
  )
  g
}

counts <- setNames(lapply(ranks, read_counts), ranks)
groups <- make_groups(colnames(counts[[1]]))
ids <- unlist(groups, use.names = FALSE)
stopifnot(all(vapply(counts, function(x) setequal(colnames(x), ids), logical(1))))

summarize <- function(rank) {
  x <- counts[[rank]][, ids, drop = FALSE]
  pooled <- vapply(groups, function(g) rowSums(x[, g, drop = FALSE]), numeric(nrow(x)))
  rownames(pooled) <- rownames(x)
  percent <- sweep(pooled, 2, colSums(pooled), '/') * 100
  unknown <- tolower(rownames(percent)) %in% c('unassigned', 'unknown')
  eligible <- rownames(percent)[!unknown]

  scores <- rowMeans(percent[eligible, , drop = FALSE])
  ranking <- scores[order(-scores, names(scores), method = 'radix')]
  selected <- head(names(ranking), 20)
  stacked <- rbind(
    percent[selected, , drop = FALSE],
    Others = colSums(percent[setdiff(eligible, selected), , drop = FALSE]),
    Unknown = colSums(percent[unknown, , drop = FALSE])
  )
  stopifnot(all(abs(colSums(stacked) - 100) < 1e-8))

  write.csv(data.frame(Taxon = rownames(stacked), stacked, check.names = FALSE),
            file.path(outdir, paste0(rank, '_Top20_percent.csv')), row.names = FALSE)

  legend_taxa <- rev(rownames(stacked))
  data.frame(
    Group = factor(
      rep(colnames(stacked), each = nrow(stacked)),
      levels = colnames(stacked)
    ),
    Taxon = factor(
      rep(legend_taxa, times = ncol(stacked)),
      levels = legend_taxa
    ),
    Percent = as.numeric(stacked[legend_taxa, , drop = FALSE])
  )
}

library(ggplot2)
library(ggsci)

my_pal <- rev(c(
  pal_d3('category10')(10),
  pal_npg()(10),
  pal_aaas()(10)[1:2]
))

for (rank in ranks) {
  d <- summarize(rank)

  p <- ggplot(d, aes(x = Group, y = Percent, fill = Taxon)) +
    geom_col() +
    scale_fill_manual(values = my_pal) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(
      x = NULL,
      y = 'Relative abundance (%)',
      title = tools::toTitleCase(rank),
      fill = NULL
    ) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )

  ggsave(file.path(outdir, paste0(rank, '.pdf')), p)
}
