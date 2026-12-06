#fit one welch test per gene and one two-sample farmtest per rank
fit_er_gene_panel <- function(expression, er, panel, ranks = c(0L, 5L, 10L, 20L, 50L)) {
  stopifnot(identical(as.character(utils::packageVersion("FarmTest")), "2.2.0"),
            identical(colnames(expression), as.character(panel$entrez_id)),
            !anyDuplicated(panel$entrez_id), all(er %in% c("pos", "neg")),
            nrow(expression) == length(er), all(is.finite(expression)))
  positive <- expression[er == "pos", , drop = FALSE]
  negative <- expression[er == "neg", , drop = FALSE]
  #test each gene once with welch, then adjust all the p-values together
  ordinary_difference <- colMeans(positive) - colMeans(negative)
  welch_p <- welch_t <- numeric(ncol(expression))
  for (j in seq_len(ncol(expression))) {
    test <- stats::t.test(positive[, j], negative[, j])
    welch_p[j] <- test$p.value
    welch_t[j] <- test$statistic
  }
  welch <- data.frame(panel, method = "Welch", rank = NA_integer_,
                      difference = unname(ordinary_difference), statistic = welch_t,
                      p_raw = welch_p, p_bh = stats::p.adjust(welch_p, "BH"), native_hit = NA)
  rows <- list()
  example <- NULL
  example_gene <- match("6278", panel$entrez_id)
  for (origin in c("deposited", "pooled")) {
    #subtracting the same number from both groups leaves the welch test unchanged
    x <- expression
    if (origin == "pooled") x <- scale(expression, center = TRUE, scale = FALSE)
    pos <- x[er == "pos", , drop = FALSE]
    neg <- x[er == "neg", , drop = FALSE]
    rows[[length(rows) + 1L]] <- data.frame(origin, welch)

    for (r in ranks) {
      #use native farmtest calls and ordinary bh on the same raw p-values
      fit <- FarmTest::farm.test(X = pos, Y = neg, KX = r, KY = r,
                                 alpha = 0.05, alternative = "two.sided", p.method = "normal")
      raw_p <- as.numeric(fit$pValues)
      rows[[length(rows) + 1L]] <- data.frame(
        origin, panel, method = "FarmTest", rank = r,
        difference = as.numeric(fit$means$X.means - fit$means$Y.means),
        statistic = as.numeric(fit$tStat), p_raw = raw_p, p_bh = stats::p.adjust(raw_p, "BH"),
        native_hit = as.logical(fit$significant)
      )
      if (origin == "deposited" && r == 5L && !is.na(example_gene)) {
        #s100a7 is the worked example in the report and slides
        j <- example_gene
        adjusted <- c(fit$means$X.means[j], fit$means$Y.means[j])
        huber <- c(FarmTest::huber.mean(pos[, j]), FarmTest::huber.mean(neg[, j]))
        example <- data.frame(group = c("pos", "neg"),
                              ordinary_mean = c(mean(pos[, j]), mean(neg[, j])),
                              huber_mean = huber, correction = huber - adjusted, adjusted_mean = adjusted)
      }
    }
  }
  genes <- dplyr::bind_rows(rows)
  rownames(genes) <- NULL
  attr(genes, "s100a7") <- example
  genes
}

run_er_gene_tests <- function() {
  tumors <- utils::read.csv("inputs/alternating_1000_expression.csv.gz", check.names = FALSE)
  selected <- utils::read.csv("inputs/alternating_1000_unique.csv", colClasses = c(entrez_id = "character"))
  genes <- fit_er_gene_panel(as.matrix(tumors[, -(1:3)]), tumors$ER, selected[c("entrez_id", "gene_symbol")])
  dir.create("results", showWarnings = FALSE)
  saveRDS(genes, "results/er_gene_tests.rds")
  print(attr(genes, "s100a7"), row.names = FALSE)
  invisible(genes)
}

summarize_er_tests <- function(genes) {
  #match the two tests by gene before comparing the direction of their calls
  welch <- subset(genes, method == "Welch" & origin == "deposited")
  farm <- subset(genes, method == "FarmTest")
  index <- match(farm$entrez_id, welch$entrez_id)
  stopifnot(!anyNA(index), !anyDuplicated(welch$entrez_id))
  farm$welch_hit <- welch$p_bh[index] <= 0.05
  farm$farm_hit <- farm$p_bh <= 0.05
  farm$same_direction <- sign(farm$difference) == sign(welch$difference[index])

  summary <- farm |>
    dplyr::group_by(reference = origin, factors_per_group = rank) |>
    dplyr::summarise(genes = dplyr::n(), Welch_BH = sum(welch_hit), FarmTest_BH = sum(farm_hit),
                     FarmTest_package = sum(native_hit),
                     both_same_direction = sum(farm_hit & welch_hit & same_direction),
                     both_opposite_direction = sum(farm_hit & welch_hit & !same_direction),
                     FarmTest_BH_only = sum(farm_hit & !welch_hit), .groups = "drop")
  counts <- as.data.frame(dplyr::select(summary, reference, factors_per_group, genes,
                                        Welch_BH, FarmTest_BH, FarmTest_package))
  agreement <- subset(summary, reference == "deposited" & factors_per_group > 0)

  #estimate how many equal-mean genes fall below the bh cutoff at each rank
  diagnostics <- farm |>
    dplyr::filter(origin == "deposited", rank > 0) |>
    dplyr::group_by(k = rank) |>
    dplyr::summarise(se = stats::median(abs(difference / statistic)), effect = stats::median(abs(difference)),
                     discoveries = sum(farm_hit), large_p = sum(p_raw > 0.05),
                     p_cutoff = if (any(farm_hit)) max(p_raw[farm_hit]) else 0,
                     estimated_false_discoveries = min(dplyr::n(), large_p / 0.95) * p_cutoff,
                     estimated_FDP_pct = 100 * min(1, estimated_false_discoveries / max(1, discoveries)),
                     .groups = "drop")
  list(counts = counts, agreement = as.data.frame(agreement), diagnostics = as.data.frame(diagnostics))
}

plot_er_agreement <- function(selected_ranks) {
  library(ggplot2)

  #one row per rank and type of agreement
  categories <- c("both_same_direction", "both_opposite_direction", "FarmTest_BH_only")
  ranks <- sort(unique(selected_ranks$factors_per_group), decreasing = TRUE)
  selected_ranks$factors <- factor(selected_ranks$factors_per_group, levels = ranks)
  selected_ranks$total <- rowSums(selected_ranks[categories])
  bars <- tidyr::pivot_longer(selected_ranks, cols = all_of(categories),
                              names_to = "agreement", values_to = "count")
  bars$agreement <- factor(bars$agreement, levels = categories,
                           labels = c("Same direction", "Opposite direction", "FarmTest only"))

  #ggplot stacks the counts and puts each label in the middle of its bar
  ggplot(bars, aes(x = count, y = factors, fill = agreement)) +
    geom_col(width = 0.65, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = count), position = position_stack(vjust = 0.5, reverse = TRUE),
              colour = "white", size = 5) +
    geom_text(data = selected_ranks, aes(x = total, y = factors, label = total),
              inherit.aes = FALSE, hjust = -0.3, size = 5) +
    scale_fill_manual(values = c("blue", "brown", "grey30")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.10))) +
    labs(title = "Which FarmTest discoveries agree with Welch?",
         subtitle = "Deposited expression, with ordinary BH at 5% applied to each method",
         x = "Genes in each FarmTest list", y = "Factors per ER group", fill = NULL,
         caption = sprintf("Welch flags %d genes. Direction refers to the sign of ER-positive minus ER-negative expression.", unique(selected_ranks$Welch_BH))) +
    theme_classic(base_size = 16) +
    theme(legend.position = "top")
}
