#read the geo matrix and prepare the common gene panel for the two er groups
prepare_tumor_data <- function() {
  connection <- gzfile("data/GSE7390_series_matrix.txt.gz", "rt")
  on.exit(close(connection))
  lines <- readLines(connection)
  header <- match("!series_matrix_table_begin", lines) + 1L
  last_probe <- match("!series_matrix_table_end", lines) - 1L
  probes <- as.matrix(utils::read.delim(text = lines[header:last_probe],
                                        row.names = 1, check.names = FALSE))

  #read each patient's er status and hospital in the same order as the matrix
  characteristic <- function(name) {
    prefix <- paste0("!Sample_characteristics_ch1\t\"", name, ": ")
    entry <- lines[startsWith(lines, prefix)]
    stopifnot(length(entry) == 1L)
    values <- scan(text = entry, what = "", sep = "\t", quiet = TRUE)[-1]
    substring(values, nchar(name) + 3L)
  }
  er_codes <- c("0" = "neg", "1" = "pos")
  er <- unname(er_codes[characteristic("er")])
  patients <- data.frame(sample_id = colnames(probes), ER = er, hospital = characteristic("hospital"))
  stopifnot(!anyNA(er), !anyDuplicated(patients$sample_id))

  #remove control probes and probes that map to multiple genes
  mapping <- utils::read.csv("data/gpl96_gene_mapping.csv", colClasses = "character")
  stopifnot(!anyDuplicated(mapping$probe_id), setequal(mapping$probe_id, rownames(probes)))
  mapping <- mapping[match(rownames(probes), mapping$probe_id), ]
  mapping <- subset(mapping, unambiguous == "TRUE" & !startsWith(probe_id, "AFFX-"))
  by_gene <- split(mapping$probe_id, mapping$entrez_gene_id)
  by_gene <- by_gene[order(as.integer(names(by_gene)))]

  #when several probes measure one gene, take their median within each tumor
  expression <- matrix(NA_real_, nrow = ncol(probes), ncol = length(by_gene))
  rownames(expression) <- patients$sample_id
  colnames(expression) <- names(by_gene)
  for (j in seq_along(by_gene)) {
    ids <- by_gene[[j]]
    if (length(ids) == 1) {
      expression[, j] <- probes[ids, ]
    } else {
      expression[, j] <- apply(probes[ids, ], 2, median)
    }
  }

  #the groups alternate picks until they have 1000 different genes
  positive <- apply(expression[er == "pos", ], 2, stats::var)
  negative <- apply(expression[er == "neg", ], 2, stats::var)
  ids <- colnames(expression)
  picks <- select_gene_panel(positive, negative, ids)
  picked_ids <- ids[picks]
  #keep each gene symbol once, even when several probes share it
  symbols <- split(mapping$gene_symbol, mapping$entrez_gene_id)
  gene_names <- vapply(symbols[picked_ids], function(x) {
    names_found <- x[!is.na(x) & nzchar(x)]
    paste(sort(unique(names_found)), collapse = "|")
  }, character(1))
  selected <- data.frame(
    selection_order = seq_along(picks),
    nominated_by = rep(c("ER_positive", "ER_negative"), length.out = length(picks)),
    entrez_id = picked_ids,
    gene_symbol = gene_names,
    n_probes = lengths(by_gene[picked_ids]),
    ER_positive_variance = positive[picks], ER_negative_variance = negative[picks],
    ER_positive_rank = rank(-positive, ties.method = "first")[picks],
    ER_negative_rank = rank(-negative, ties.method = "first")[picks],
    probe_sets = vapply(by_gene[picked_ids], paste, character(1), collapse = "|")
  )
  stopifnot(nrow(mapping) == 19923L, ncol(expression) == 12502L, length(picks) == 1000L,
            sum(er == "pos") == 134L, sum(er == "neg") == 64L)

  dir.create("inputs", showWarnings = FALSE)
  saveRDS(expression, "inputs/all_gene_expression.rds")
  utils::write.csv(selected, "inputs/alternating_1000_unique.csv", row.names = FALSE)
  panel_file <- gzfile("inputs/alternating_1000_expression.csv.gz", "wt")
  on.exit(close(panel_file), add = TRUE)
  panel <- data.frame(patients, expression[, picks], check.names = FALSE)
  utils::write.csv(panel, panel_file, row.names = FALSE)
  invisible(selected)
}

#return gene columns in the order the er groups pick them
select_gene_panel <- function(positive_variance, negative_variance, gene_ids, panel_size = 1000L) {
  gene_ids <- as.integer(as.character(gene_ids))
  gene_count <- length(gene_ids)
  stopifnot(length(positive_variance) == gene_count, length(negative_variance) == gene_count,
            all(is.finite(positive_variance)), all(is.finite(negative_variance)),
            !anyNA(gene_ids), !anyDuplicated(gene_ids),
            length(panel_size) == 1L, panel_size >= 1, panel_size <= gene_count,
            panel_size == floor(panel_size))

  #start with the most variable genes. break ties by entrez id
  rankings <- list(pos = order(-positive_variance, gene_ids),
                   neg = order(-negative_variance, gene_ids))
  turns <- rep(c("pos", "neg"), length.out = panel_size)
  next_rank <- c(pos = 1L, neg = 1L)
  already_picked <- rep(FALSE, gene_count)
  picks <- integer(panel_size)

  for (turn in seq_along(turns)) {
    group <- turns[turn]
    ranking <- rankings[[group]]
    rank <- next_rank[[group]]
    #skip genes already on the shared list, even if the other group picked them
    while (already_picked[ranking[rank]]) {
      rank <- rank + 1L
    }
    gene <- ranking[rank]
    picks[turn] <- gene
    already_picked[gene] <- TRUE
    next_rank[[group]] <- rank + 1L
  }
  picks
}
