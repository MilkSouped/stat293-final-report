#run the 500-gene study using the same welch and farmtest code as the pilot
source("02_simulate_farmtest_pilot.R", local = TRUE)

run_gene_mean_simulation <- function(n_replicates = 1000L, seed = 7390293L) {
  stopifnot(length(n_replicates) == 1L, is.finite(n_replicates), n_replicates >= 2L,
            n_replicates == floor(n_replicates), length(seed) == 1L, is.finite(seed),
            seed == as.integer(seed))
  version <- as.character(utils::packageVersion("FarmTest"))
  if (version != "2.2.0") stop("this study uses FarmTest 2.2.0")

  ranks <- c(0L, 5L, 10L, 20L, 50L)
  design <- make_calibrated_design("inputs")
  #two contamination cases use the same true effects as the low-alignment baseline
  plan <- design$scenarios
  baseline <- which(plan$scenario == "low_alignment")
  stopifnot(length(baseline) == 1L)
  extra <- plan[c(baseline, baseline), ]
  extra$scenario <- c("two_outliers", "six_outliers")
  plan$outliers_in_negative <- 0L
  extra$outliers_in_negative <- c(2L, 6L)
  plan <- rbind(plan, extra)

  #use the same independent seed for a repeat even if an earlier one was already saved
  set.seed(seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  streams <- vector("list", n_replicates)
  streams[[1]] <- .Random.seed
  for (i in seq.int(2L, n_replicates)) streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])

  #resume finished repeats only when the data, code, ranks and seed match
  sources <- c("02_simulate_farmtest_pilot.R", "03_simulate_farmtest_gene_means.R")
  signature <- digest::digest(list(unname(tools::md5sum(sources)), design, seed, ranks, version))
  cache <- file.path("results", "checkpoints", signature)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(cache, sprintf("repeat_%04d.rds", seq_len(n_replicates)))
  for (i in which(!file.exists(files))) {
    message("running repeat ", i, " of ", n_replicates)
    scores <- calibrated_replicate(i, design, plan, streams[[i]], ranks)
    save_completed_run(scores, files[i])
    message("saved repeat ", i, " of ", n_replicates)
  }
  rows <- as.data.frame(dplyr::bind_rows(lapply(files, readRDS)))
  summary <- calibrated_summary(rows)
  stopifnot(!anyDuplicated(rows[c("scenario","replicate","method","rank")]),
            nrow(rows) == n_replicates * nrow(plan) * (1L + 2L * length(ranks)),
            all(summary$datasets == n_replicates))
  first <- calibrated_patients(design, streams[[1]])
  baseline <- gene_mean_scenario(first, design, plan[plan$scenario == "low_alignment", ])
  settings <- list(seed = seed, n_replicates = n_replicates, ranks = ranks, alpha = .05,
                   covariance_backend = paste("FarmTest", version), active_group = "pos", farmtest = version)
  result <- list(complete = TRUE, settings = settings, design = design, scenarios = plan,
                 example = baseline[c("positive", "negative", "truth")], replicates = rows, summary = summary)
  #keep short practice runs separate from the files used in the final report
  out <- "results"
  if (n_replicates != 1000L || seed != 7390293L) {
    out <- file.path(out, sprintf("gene_simulation_%drep_seed%d", n_replicates, seed))
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_completed_run(result, file.path(out, "farmtest_gene_mean_simulation.rds"))
  write_simulation_checks(result, streams, out)
  invisible(result)
}

#fit five factors to one er group
calibrate_er_group <- function(x) {
  fit <- stats::prcomp(x, center = TRUE, scale. = FALSE, rank. = 5, retx = FALSE)
  first_five <- 1:5
  loadings <- sweep(fit$rotation, 2, fit$sdev[first_five], "*")
  gene_variance <- apply(x, 2, stats::var)
  shared_variance <- rowSums(loadings^2)
  residual_variance <- gene_variance - shared_variance
  stopifnot(all(is.finite(residual_variance)), all(residual_variance > 0))

  #give each gene its leftover variance as independent noise
  covariance <- tcrossprod(loadings) + diag(residual_variance)
  population <- eigen(covariance, symmetric = TRUE)
  stopifnot(isTRUE(all.equal(unname(diag(covariance)), unname(gene_variance))))
  list(n = nrow(x), basis = fit$rotation, loadings = loadings,
       residual_sd = sqrt(residual_variance), marginal_variance = gene_variance,
       population_pc_basis = population$vectors[, first_five, drop = FALSE],
       empirical_pc5_pct = 100 * sum(fit$sdev[first_five]^2) / sum(gene_variance),
       generator_pc5_pct = 100 * sum(population$values[first_five]) / sum(gene_variance))
}

make_calibrated_design <- function(input_dir = "inputs") {
  panel <- read.csv(file.path(input_dir, "alternating_1000_unique.csv"),
                    colClasses = c(entrez_id = "character"))
  tumors <- read.csv(file.path(input_dir, "alternating_1000_expression.csv.gz"),
                     check.names = FALSE)
  #the simulation uses the first 500 picks from the real 1,000-gene panel
  first_picks <- head(order(panel$selection_order), 500)
  genes <- panel[first_picks, c("selection_order", "entrez_id", "gene_symbol", "nominated_by")]
  stopifnot(!anyDuplicated(genes$entrez_id), all(genes$entrez_id %in% names(tumors)),
            all(table(genes$nominated_by) == 250), !anyDuplicated(tumors$sample_id),
            sum(tumors$ER == "pos") == 134, sum(tumors$ER == "neg") == 64)
  x <- as.matrix(tumors[, genes$entrez_id])
  pos <- x[tumors$ER == "pos", , drop = FALSE]
  neg <- x[tumors$ER == "neg", , drop = FALSE]
  #one shift unit is one pooled within-group standard deviation for that gene
  within_group_ss <- function(group) colSums(scale(group, center = TRUE, scale = FALSE)^2)
  pooled_sd <- sqrt((within_group_ss(pos) + within_group_ss(neg)) / (nrow(x) - 2))
  stopifnot(all(is.finite(pooled_sd)), all(pooled_sd > 0))
  groups <- list(pos = calibrate_er_group(sweep(pos, 2, pooled_sd, "/")),
                 neg = calibrate_er_group(sweep(neg, 2, pooled_sd, "/")))

  #find the closest pair of directions across the two five-factor spaces
  pos_basis <- groups$pos$basis
  neg_basis <- groups$neg$basis
  closest_pair <- svd(crossprod(pos_basis, neg_basis), nu = 1, nv = 1)
  direction <- as.vector(pos_basis %*% closest_pair$u + neg_basis %*% closest_pair$v)
  #give the largest weight a positive sign so a flipped pca axis picks the same genes
  direction <- direction * sign(direction[which.max(abs(direction))])
  ranked <- order(direction, genes$entrez_id)
  support <- c(head(ranked, 25), tail(ranked, 25))
  stopifnot(all(direction[head(support, 25)] < 0), all(direction[tail(support, 25)] > 0))

  #only the er+ mean moves. keep the same 50 genes and change the signs of their shifts
  cases <- c("null", "low_alignment", "high_alignment",
             "fewer_signals", "weaker_signal", "stronger_signal")
  contrasts <- matrix(0, nrow = 500, ncol = length(cases), dimnames = list(genes$entrez_id, cases))
  contrasts[support, "high_alignment"] <- 0.6 * sign(direction[support])
  contrasts[support, "low_alignment"] <- 0.6 * rep(c(1, -1), 25)

  #keep five pairs for a smaller setting with ten shifted genes
  pairs_to_keep <- c(1, 7, 13, 19, 25)
  smaller_support <- support[c(2 * pairs_to_keep - 1, 2 * pairs_to_keep)]
  contrasts[smaller_support, "fewer_signals"] <- contrasts[smaller_support, "low_alignment"]
  contrasts[, "weaker_signal"] <- 0.5 * contrasts[, "low_alignment"]
  contrasts[, "stronger_signal"] <- 1.5 * contrasts[, "low_alignment"]
  genes$pooled_sd <- unname(pooled_sd)
  genes$shifted_in_alternatives <- rowSums(abs(contrasts)) > 0

  #measure how much of the mean shift lies in a group's five directions
  projection_share <- function(basis, delta) {
    if (all(delta == 0)) return(NA_real_)
    sum(crossprod(basis, delta)^2) / sum(delta^2)
  }
  scenarios <- data.frame(scenario = colnames(contrasts), n_nonzero = as.integer(colSums(contrasts != 0)))
  calibration <- data.frame(group = names(groups), n = c(nrow(pos), nrow(neg)),
                            empirical_pc5_pct = NA_real_, generator_pc5_pct = NA_real_)
  for (i in seq_along(groups)) {
    group <- groups[[i]]
    name <- names(groups)[i]
    scenarios[[paste0("factor_alignment_", name)]] <- apply(
      contrasts, 2, function(delta) projection_share(group$basis, delta))
    scenarios[[paste0("pc_alignment_", name)]] <- apply(
      contrasts, 2, function(delta) projection_share(group$population_pc_basis, delta))
    calibration$empirical_pc5_pct[i] <- group$empirical_pc5_pct
    calibration$generator_pc5_pct[i] <- group$generator_pc5_pct
  }
  scenarios$n_positive <- as.integer(colSums(contrasts > 0))
  scenarios$n_negative <- as.integer(colSums(contrasts < 0))
  scenarios$shift_size <- apply(abs(contrasts), 2, max)
  alignment_columns <- c("factor_alignment_pos", "factor_alignment_neg",
                         "pc_alignment_pos", "pc_alignment_neg")
  high <- scenarios[scenarios$scenario == "high_alignment", alignment_columns]
  low <- scenarios[scenarios$scenario == "low_alignment", alignment_columns]
  stopifnot(all(abs(contrasts[, "low_alignment"]) == abs(contrasts[, "high_alignment"])),
            all(scenarios$n_positive == c(0, 25, 25, 5, 25, 25)),
            identical(scenarios$n_negative, scenarios$n_positive),
            all(high > low))
  list(groups = groups, contrasts = contrasts, scenarios = scenarios, genes = genes,
       calibration = calibration)
}

calibrated_patients <- function(design, stream) {
  #use a separate seed for each repeat so it can be recreated later
  assign(".Random.seed", stream, envir = .GlobalEnv)
  groups <- lapply(design$groups[c("pos", "neg")], function(group) {
    scores <- matrix(rnorm(group$n * ncol(group$loadings)), nrow = group$n)
    noise <- matrix(rnorm(group$n * nrow(group$loadings)), nrow = group$n)
    expression <- scores %*% t(group$loadings) + sweep(noise, 2, group$residual_sd, "*")
    colnames(expression) <- design$genes$entrez_id
    expression
  })
  x <- groups$pos
  y <- groups$neg
  patients <- sample.int(nrow(y), 6)
  spikes <- matrix(sample(c(-6, 6), 6 * ncol(y), replace = TRUE), nrow = 6)
  list(x = x, y = y, patients = patients, spikes = spikes)
}

gene_mean_scenario <- function(draw, design, setting) {
  #the outlier settings keep the baseline mean shifts and change only the smaller group
  mean_case <- if (setting$outliers_in_negative > 0) "low_alignment" else setting$scenario
  truth <- design$contrasts[, mean_case]
  positive <- sweep(draw$x, 2, truth, "+")
  negative <- draw$y
  spikes <- seq_len(setting$outliers_in_negative)
  outlier_rows <- draw$patients[spikes]
  if (length(outlier_rows) > 0L) {
    negative[outlier_rows, ] <- negative[outlier_rows, , drop = FALSE] +
      draw$spikes[spikes, , drop = FALSE]
  }
  list(positive = positive, negative = negative, truth = truth, outlier_rows_negative = outlier_rows)
}

calibrated_replicate <- function(id, design, plan, stream, ranks) {
  #draw the patients once so all eight scenarios use the same starting point
  draw <- calibrated_patients(design, stream)
  rows <- vector("list", nrow(plan))
  for (i in seq_len(nrow(plan))) {
    dataset <- gene_mean_scenario(draw, design, plan[i, ])
    tests <- fit_simulated_gene_tests(dataset$positive, dataset$negative, ranks)
    scores <- score_simulated_genes(tests, dataset$truth) |>
      dplyr::arrange(method, rank)
    scores$scenario <- plan$scenario[i]
    scores$replicate <- id
    rows[[i]] <- scores
  }
  as.data.frame(dplyr::bind_rows(rows))
}

calibrated_summary <- function(rows) {
  rows |>
    dplyr::group_by(scenario, method, rank) |>
    dplyr::summarise(
      datasets = dplyr::n(), mean_calls = mean(discoveries), mean_false = mean(false),
      mean_true = mean(true), mean_fdp = mean(fdp), sd_fdp = stats::sd(fdp),
      mcse_fdp = sd_fdp / sqrt(datasets),
      mean_power = if (all(is.na(power))) NA_real_ else mean(power),
      mcse_power = stats::sd(power) / sqrt(datasets),
      mean_retained = if (all(is.na(retained))) NA_real_ else mean(retained),
      .groups = "drop"
    ) |>
    as.data.frame()
}

write_simulation_checks <- function(result, streams, out) {
  #check how much variance five pcs capture in each simulated patient sample
  share <- function(x) {
    centered <- scale(x, center = TRUE, scale = FALSE)
    #the smaller patient-by-patient matrix gives the same nonzero eigenvalues
    eigenvalues <- eigen(tcrossprod(centered), symmetric = TRUE, only.values = TRUE)$values
    100 * sum(eigenvalues[1:5]) / sum(eigenvalues)
  }
  sampled <- vapply(streams, function(stream) {
    patients <- calibrated_patients(result$design, stream)
    c(pos = share(patients$x), neg = share(patients$y))
  }, numeric(2))
  pca <- result$design$calibration
  sampled <- sampled[pca$group, , drop = FALSE]
  pca$mean_sample_pc5_pct <- rowMeans(sampled)
  pca$sd_sample_pc5_pp <- apply(sampled, 1, stats::sd)
  utils::write.csv(pca, file.path(out, "simulated_pca_variance.csv"), row.names = FALSE)

  #compare standard errors and false calls in the first baseline draw
  example <- result$example
  tests <- fit_simulated_gene_tests(example$positive, example$negative, ranks = c(5L, 50L))
  #the fits use all genes. this table counts only genes with equal population means
  null_rows <- tests[example$truth[tests$gene] == 0 & tests$method == "FarmTest + BH", ]
  null_summary <- null_rows |>
    dplyr::group_by(method, rank) |>
    dplyr::summarise(
      null_genes = dplyr::n(), median_abs_difference = stats::median(abs(difference)),
      median_se = stats::median(std_error), null_p_below_05 = sum(p_value < 0.05),
      false_bh = sum(called), .groups = "drop"
    ) |>
    as.data.frame()
  utils::write.csv(null_summary, file.path(out, "simulated_null_gene_summary.csv"), row.names = FALSE)
}
