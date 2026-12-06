run_tumor_structure_analysis <- function() {
  panel <- read.csv("inputs/alternating_1000_expression.csv.gz", check.names = FALSE)
  genes <- read.csv("inputs/alternating_1000_unique.csv", colClasses = c(entrez_id = "character"))
  expression <- readRDS("inputs/all_gene_expression.rds")
  draws <- as.matrix(read.csv("data/equal_size_pca_patient_draws.csv"))
  folds <- read.csv("data/pca_patient_folds.csv")
  stopifnot(identical(names(panel)[-(1:3)], genes$entrez_id))
  dir.create("results", showWarnings = FALSE)

  #first describe the genes, then check the fitted loading spaces
  print(panel_correlations(panel, genes), row.names = FALSE)
  pca <- full_group_pca(expression, panel)
  equal_size <- equal_size_pca(panel, draws)
  held_out <- held_out_pca(expression, folds)
  spaces <- compare_loading_spaces(panel)
  print(equal_size[equal_size$PCs %in% c(5, 10, 20, 50), ], row.names = FALSE)
  print(spaces$sensitivity, row.names = FALSE)

  write.csv(pca, "results/er_gene_pca_variance.csv", row.names = FALSE)
  write.csv(held_out, "results/held_out_pca.csv", row.names = FALSE)
  write.csv(spaces$primary, "results/er_loading_space_wald.csv", row.names = FALSE, na = "")
  write.csv(spaces$overlap, "results/er_loading_space_overlap.csv", row.names = FALSE, na = "")
}

#show the two gene pairs used in the covariance slides
panel_correlations <- function(panel, genes) {
  pair_ids <- genes$entrez_id[match(c("S100A7", "S100A8", "ZNF682", "ZBTB6"), genes$gene_symbol)]
  stopifnot(!anyNA(pair_ids))
  rows <- lapply(c("pos", "neg"), function(er) {
    correlations <- stats::cor(panel[panel$ER == er, -(1:3)])
    all_pairs <- abs(correlations[lower.tri(correlations)])
    data.frame(ER = er, abs_s100a7_s100a8 = abs(correlations[pair_ids[1], pair_ids[2]]),
               abs_znf682_zbtb6 = abs(correlations[pair_ids[3], pair_ids[4]]),
               median_absolute = median(all_pairs), pct_at_least_030 = 100 * mean(all_pairs >= 0.30))
  })
  do.call(rbind, rows)
}

full_group_pca <- function(x, panel) {
  selected <- colnames(panel)[-(1:3)]
  stopifnot(identical(rownames(x), panel$sample_id), ncol(x) == 12502L, length(selected) == 1000L,
            max(abs(x[, selected] - as.matrix(panel[, -(1:3)]))) < 1e-10)

  rows <- list()
  for (er in c("pos", "neg")) {
    centered <- scale(x[panel$ER == er, , drop = FALSE], center = TRUE, scale = FALSE)
    all_variation <- sum(centered^2)
    for (name in c("all_genes", "alternating_1000")) {
      z <- if (name == "all_genes") centered else centered[, selected, drop = FALSE]
      total <- sum(z^2)
      #prcomp returns the standard deviation along each pc. square it to get variance
      pc_variance <- stats::prcomp(z, center = FALSE, scale. = FALSE, retx = FALSE)$sdev^2
      pct <- 100 * pc_variance / sum(pc_variance)
      cumulative <- cumsum(pct)
      rows[[length(rows) + 1L]] <- data.frame(
        ER = er, panel = name, patients = nrow(z), genes = ncol(z),
        pc1_pct = pct[1], pc2_pct = pct[2], pc3_pct = pct[3],
        first3_pct = cumulative[3], first5_pct = cumulative[5], first10_pct = cumulative[10],
        first20_pct = cumulative[20], first50_pct = cumulative[50],
        pcs_for_50_pct = which(cumulative >= 50)[1],
        pct_of_all_gene_variation = 100 * total / all_variation
      )
    }
  }
  do.call(rbind, rows)
}

equal_size_pca <- function(panel, draws) {
  gene_columns <- setdiff(names(panel), c("sample_id", "ER", "hospital"))
  expression <- as.matrix(panel[, gene_columns, drop = FALSE])
  rownames(expression) <- panel$sample_id
  positive <- expression[panel$ER == "pos", ]
  negative <- expression[panel$ER == "neg", ]

  #at each rank, divide the variance captured so far by the total variance in this group
  pca_curve <- function(patients) {
    fit <- stats::prcomp(patients, center = TRUE, scale. = FALSE, retx = FALSE)
    pc_variance <- fit$sdev^2
    100 * cumsum(pc_variance[1:50]) / sum(pc_variance)
  }
  positive_full <- pca_curve(positive)
  negative_full <- pca_curve(negative)

  #keep er- fixed and fit pca on 1,000 subsets of 64 er+ tumors
  stopifnot(nrow(draws) == 1000, ncol(draws) == nrow(negative),
            all(draws %in% rownames(positive)))
  curves <- matrix(NA_real_, nrow = nrow(draws), ncol = 50)
  for (i in seq_len(nrow(draws))) {
    patient_ids <- draws[i, ]
    stopifnot(!anyDuplicated(patient_ids))
    curves[i, ] <- pca_curve(positive[patient_ids, , drop = FALSE])
  }
  positive_equal_size <- apply(curves, 2, stats::median)

  data.frame(
    PCs = 1:50,
    ER_positive_full_pct = positive_full,
    ER_positive_equal_n_median_pct = positive_equal_size,
    ER_negative_full_pct = negative_full
  )
}

held_out_pca <- function(expression, patients) {
  source("01_prepare_tumor_data.R", local = TRUE)
  stopifnot(!anyDuplicated(patients$sample_id), !anyDuplicated(rownames(expression)),
            setequal(patients$sample_id, rownames(expression)),
            setequal(patients$fold, 1:10), setequal(patients$ER, c("pos", "neg")))
  expression <- expression[patients$sample_id, , drop = FALSE]

  #use the three training directions to reconstruct each held-out tumor
  reconstruct <- function(training, held_out) {
    pca <- stats::prcomp(training, center = FALSE, scale. = FALSE, rank. = 3, retx = FALSE)
    scores <- stats::predict(pca, newdata = held_out)
    scores %*% t(pca$rotation)
  }

  #score both fits on the same held-out tumors and genes
  groups <- c("pos", "neg")
  errors <- matrix(0, nrow = 2, ncol = 3,
                   dimnames = list(groups, c("baseline", "all_genes", "panel")))
  for (fold in 1:10) {
    train <- patients$fold != fold
    #choose the panel from training tumors only, then keep the original column order
    pos_variance <- apply(expression[train & patients$ER == "pos", , drop = FALSE], 2, stats::var)
    neg_variance <- apply(expression[train & patients$ER == "neg", , drop = FALSE], 2, stats::var)
    panel <- sort(select_gene_panel(pos_variance, neg_variance, colnames(expression)))
    for (group in groups) {
      training <- expression[train & patients$ER == group, , drop = FALSE]
      held_out <- expression[!train & patients$ER == group, , drop = FALSE]
      #the baseline predicts each gene's training average for every held-out tumor
      training_mean <- colMeans(training)
      training <- sweep(training, 2, training_mean, "-")
      held_out <- sweep(held_out, 2, training_mean, "-")

      target <- held_out[, panel, drop = FALSE]
      all_gene_fit <- reconstruct(training, held_out)[, panel, drop = FALSE]
      panel_fit <- reconstruct(training[, panel, drop = FALSE], target)
      #add this fold's squared errors to the three running totals
      fold_errors <- c(baseline = sum(target^2),
                       all_genes = sum((target - all_gene_fit)^2),
                       panel = sum((target - panel_fit)^2))
      errors[group, ] <- errors[group, ] + fold_errors
    }
  }

  #r-squared measures how much prediction error the three pcs remove across all folds
  baseline <- errors[, "baseline"]
  all_gene_r2 <- 100 * (1 - errors[, "all_genes"] / baseline)
  panel_r2 <- 100 * (1 - errors[, "panel"] / baseline)
  group_sizes <- table(patients$ER)
  data.frame(
    ER = groups, patients = as.integer(group_sizes[groups]),
    folds = 10, PCs = 3, selected_targets_per_fold = 1000,
    heldout_target_energy = baseline,
    all_gene_fit_captured_energy = baseline - errors[, "all_genes"],
    selected_fit_captured_energy = baseline - errors[, "panel"],
    all_gene_fit_r2_pct = all_gene_r2, selected_fit_r2_pct = panel_r2,
    gain_percentage_points = panel_r2 - all_gene_r2
  )
}

compare_loading_spaces <- function(panel) {
  source("loading_space_wald.R", local = TRUE)
  expression <- as.matrix(panel[, -(1:3)])
  negative <- which(panel$ER == "neg")
  positive <- which(panel$ER == "pos")
  groups <- list(negative, positive)
  hospital <- panel$hospital

  #each hospital contributes the same number of er- and er+ tumors
  counts <- table(hospital, panel$ER)
  sites <- rownames(counts)
  quotas <- pmin(counts[, "neg"], counts[, "pos"])
  n <- sum(quotas)

  #each er+ control group can take at most half the patients from each hospital
  capacity <- counts[, "pos"] %/% 2L
  target <- n * capacity / sum(capacity)
  control_quotas <- floor(target)
  #give leftover places to the hospitals with the largest fractional shares
  remaining <- n - sum(control_quotas)
  add <- order(target - control_quotas, decreasing = TRUE)[seq_len(remaining)]
  control_quotas[add] <- control_quotas[add] + 1L
  stopifnot(sum(control_quotas) == n, all(control_quotas <= capacity))
  print(data.frame(hospital = sites, ER_neg = counts[, "neg"], ER_pos = counts[, "pos"],
                   per_group_primary = quotas, per_group_ER_positive_control = control_quotas),
        row.names = FALSE)

  #recover the original hospital match and the order used in each half
  manifest <- read.csv("data/hospital_matched_patients.csv")
  stopifnot(!anyDuplicated(panel$sample_id), !anyDuplicated(manifest$accession),
            setequal(manifest$group, c("ER-negative", "ER-positive")))
  matched <- lapply(c("ER-negative", "ER-positive"), function(label) {
    rows <- manifest[manifest$group == label, ]
    rows <- rows[order(rows$within_group_order), ]
    ids <- match(rows$accession, panel$sample_id)
    stopifnot(!anyNA(ids), identical(rows$within_group_order, seq_along(ids)))
    ids
  })
  stopifnot(length(negative) == 64L, length(positive) == 134L, n == 62L,
            all(matched[[1]] %in% negative), all(matched[[2]] %in% positive))
  for (ids in matched) {
    matched_counts <- table(factor(hospital[ids], levels = sites))
    stopifnot(all(matched_counts == quotas))
  }

  #center each gene within er group and divide by its pooled within-group sd
  centered <- expression
  for (ids in groups) {
    centered[ids, ] <- scale(expression[ids, , drop = FALSE], scale = FALSE)
  }
  pooled_sd <- sqrt(colSums(centered^2) / (nrow(expression) - 2))
  stopifnot(all(is.finite(pooled_sd)), all(pooled_sd > 0))
  standardized <- sweep(centered, 2, pooled_sd, "/")

  settings <- wald_settings(n)
  fit_pair <- function(values, pair, rank) {
    fit_loading_spaces(values[pair[[1]], , drop = FALSE], values[pair[[2]], , drop = FALSE], rank)
  }
  test_pair <- function(fit, ranks, design, draw = 0L, scale_name = "common_SD",
                        order_in_fit = list(seq_len(n), seq_len(n))) {
    rows <- list()
    for (rank in ranks) {
      for (group in 1:2) {
        test <- loading_space_wald(fit, group, rank, settings, order_in_fit[[group]], verify = draw == 0L)
        rows[[length(rows) + 1L]] <- data.frame(
          design = design, scale = scale_name, draw = draw,
          split_panel = paste0("panel_", group), test
        )
      }
    }
    do.call(rbind, rows)
  }

  #check the original sample on both scales at the four ranks in the report
  ranks <- c(5, 10, 20, 50)
  fixed_fit <- fit_pair(standardized, matched, max(ranks))
  raw_fit <- fit_pair(centered, matched, max(ranks))
  primary <- rbind(test_pair(fixed_fit, ranks, "frozen_matched_ER"),
                   test_pair(raw_fit, ranks, "frozen_matched_ER", scale_name = "expression_units"))

  #the first five directions in each fit give the overlap shown in the slides
  overlap <- function(fit) sum(crossprod(fit$first[, 1:5], fit$second[, 1:5])^2) / 5
  fixed_overlap <- overlap(fixed_fit)

  #give each half the same hospital mix, with any odd patients assigned at random
  half_quotas <- function(counts) {
    halves <- counts %/% 2L
    odd <- which(counts %% 2L == 1L)
    extra <- sum(counts) / 2 - sum(halves)
    if (extra > 0) {
      give <- odd[sample.int(length(odd), extra)]
      halves[give] <- halves[give] + 1L
    }
    halves
  }
  draw_pair <- function(pools, counts, first_half) {
    lapply(pools, function(pool) {
      first <- last <- integer(0)
      for (j in seq_along(sites)) {
        available <- pool[hospital[pool] == sites[j]]
        chosen <- available[sample.int(length(available), counts[j])]
        in_first_half <- seq_along(chosen) <= first_half[j]
        first <- c(first, chosen[in_first_half])
        last <- c(last, chosen[!in_first_half])
      }
      c(first[sample.int(length(first))], last[sample.int(length(last))])
    })
  }

  #use the same seed and draw order as the original analysis
  set.seed(29301)
  redraws <- vector("list", 500)
  scores <- data.frame(cross_ER = numeric(500), within_positive = numeric(500))
  for (i in seq_along(redraws)) {
    reordered <- draw_pair(matched, quotas, half_quotas(quotas))
    cross_halves <- half_quotas(quotas)
    cross_er <- draw_pair(groups, quotas, cross_halves)

    #sample both er+ groups at once so no patient appears in both
    first <- second <- integer(0)
    for (j in seq_along(sites)) {
      available <- positive[hospital[positive] == sites[j]]
      count <- control_quotas[j]
      chosen <- available[sample.int(length(available), 2L * count)]
      first <- c(first, chosen[seq_len(count)])
      second <- c(second, chosen[count + seq_len(count)])
    }
    stopifnot(!length(intersect(first, second)))
    positive_pair <- draw_pair(list(first, second), control_quotas, half_quotas(control_quotas))

    #the order check keeps its fitted loadings. the other two comparisons refit pca
    cross_fit <- fit_pair(standardized, cross_er, 10)
    control_fit <- fit_pair(standardized, positive_pair, 10)
    scores$cross_ER[i] <- overlap(cross_fit)
    scores$within_positive[i] <- overlap(control_fit)
    redraws[[i]] <- rbind(
      test_pair(fixed_fit, c(5, 10), "same_patients_new_order", i,
                order_in_fit = Map(match, reordered, matched)),
      test_pair(cross_fit, c(5, 10), "new_matched_ER", i),
      test_pair(control_fit, c(5, 10), "disjoint_ER_positive", i)
    )
  }
  results <- data.frame(
    design = c("fixed_matched_ER", "new_matched_ER", "disjoint_ER_positive"),
    patients_per_group = n, factors = 5,
    draws = c(1, nrow(scores), nrow(scores)), observed = c(fixed_overlap, NA, NA),
    median = c(NA, vapply(scores, median, numeric(1))),
    p10 = c(NA, vapply(scores, quantile, numeric(1), probs = 0.10)),
    p90 = c(NA, vapply(scores, quantile, numeric(1), probs = 0.90))
  )

  #compare each redraw with the original test for that group and rank
  reference <- primary |>
    dplyr::filter(scale == "common_SD") |>
    dplyr::select(split_panel, rank, original_p = nominal_p)
  sensitivity <- dplyr::bind_rows(redraws) |>
    dplyr::left_join(reference, by = c("split_panel", "rank")) |>
    dplyr::summarise(
      repetitions = dplyr::n(), feasible = sum(feasible),
      below_05 = sum(nominal_p < 0.05), pct_below_05 = 100 * mean(nominal_p < 0.05),
      at_least_as_small_as_primary = sum(nominal_p <= original_p),
      min_p = min(nominal_p), median_p = median(nominal_p), max_p = max(nominal_p),
      min_condition = min(condition_number), median_condition = median(condition_number),
      max_condition = max(condition_number),
      .by = c(design, split_panel, rank)
    ) |>
    dplyr::arrange(rank, split_panel, design)
  rownames(sensitivity) <- with(sensitivity, paste(design, split_panel, rank, sep = "."))
  list(primary = primary, overlap = results, sensitivity = sensitivity)
}
