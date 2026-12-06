#run_pilot_simulation() runs the 80-gene study. step 03 uses the same tests and scoring.

run_pilot_simulation <- function(n_replicates = 100L, ranks = c(0L, 3L, 8L),
                                 seed = 293L, output_file = NULL) {
  #each dataset has three true factors
  p <- 80L
  n_x <- 50L
  n_y <- 40L
  true_rank <- 3L
  alpha <- 0.05
  stopifnot(length(n_replicates) == 1L, is.finite(n_replicates), n_replicates >= 2L,
            n_replicates == as.integer(n_replicates), length(ranks) > 0L,
            all(is.finite(ranks)), all(ranks == as.integer(ranks)), !anyDuplicated(ranks),
            all(ranks >= 0 & ranks < min(n_x, n_y, p)), length(seed) == 1L,
            is.finite(seed), seed == as.integer(seed))
  n_replicates <- as.integer(n_replicates)
  ranks <- sort(as.integer(ranks))
  seed <- as.integer(seed)
  for (package in c("FarmTest", "dplyr", "fs")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("install the R package ", package)
  }

  if (is.null(output_file)) {
    filename <- "farmtest_pilot.rds"
    if (n_replicates != 100L || !identical(ranks, c(0L, 3L, 8L)) || seed != 293L) {
      filename <- sprintf("farmtest_pilot_%drep_r%s_seed%d.rds",
                          n_replicates, paste(ranks, collapse = "-"), seed)
    }
    output_file <- file.path("results", filename)
  }

  set.seed(seed)
  #keep the loadings fixed and draw new patients each time
  base_loadings <- matrix(runif(p * true_rank, -1, 1), nrow = p)
  scenarios <- simulation_scenarios()
  rows <- vector("list", nrow(scenarios) * n_replicates)
  next_row <- 1L
  for (i in seq_len(nrow(scenarios))) {
    setting <- scenarios[i, ]
    loadings <- setting$loading_scale * base_loadings
    #alternate positive and negative shifts in the first few genes
    mu <- numeric(p)
    shifted <- seq_len(setting$n_nonzero)
    mu[shifted] <- setting$signal * rep(c(1, -1), length.out = length(shifted))
    message(setting$scenario, ": ", n_replicates, " datasets")
    for (replicate in seq_len(n_replicates)) {
      x <- simulate_group(n_x, mu, loadings, setting$outliers_per_group)
      y <- simulate_group(n_y, numeric(p), loadings, setting$outliers_per_group)
      tests <- tryCatch(
        fit_simulated_gene_tests(x, y, ranks, alpha),
        error = function(e) stop(setting$scenario, ", replicate ", replicate, ": ", conditionMessage(e),
                                 call. = FALSE)
      )
      scores <- score_simulated_genes(tests, mu)
      scores <- scores[c("method", "rank", "discoveries", "false", "true", "fdp", "power")]
      rows[[next_row]] <- data.frame(scenario = setting$scenario, replicate = replicate, scores)
      next_row <- next_row + 1L
    }
  }

  replicates <- dplyr::bind_rows(rows)
  #average the fdp across datasets and measure how much it varied
  summary <- replicates |>
    dplyr::group_by(scenario, method, rank) |>
    dplyr::summarise(
      n_replicates = dplyr::n(),
      mean_discoveries = mean(discoveries),
      mean_false = mean(false),
      mean_true = mean(true),
      mean_fdp = mean(fdp),
      sd_fdp = stats::sd(fdp),
      mcse_fdp = sd_fdp / sqrt(n_replicates),
      mean_power = mean(power),
      .groups = "drop"
    )
  stopifnot(nrow(summary) == nrow(scenarios) * (1L + 2L * length(ranks)),
            all(summary$n_replicates == n_replicates))
  result <- list(
    complete = TRUE,
    settings = list(n_replicates = n_replicates, ranks = ranks, seed = seed, alpha = alpha,
                    p = p, n_x = n_x, n_y = n_y, true_rank = true_rank,
                    farmtest_version = as.character(utils::packageVersion("FarmTest"))),
    scenarios = scenarios, base_loadings = base_loadings, replicates = replicates,
    summary = as.data.frame(summary)
  )
  #save only after every repeat finishes
  fs::dir_create(dirname(output_file))
  save_completed_run(result, output_file)
  message("saved ", output_file)
  invisible(result)
}

simulation_scenarios <- function() {
  #each row changes one part of the baseline
  dplyr::tribble(
    ~scenario,         ~n_nonzero, ~signal, ~outliers_per_group, ~loading_scale,
    "strong_baseline",         20,     1.0,                   0,            2.0,
    "fewer_signals",            5,     1.0,                   0,            2.0,
    "global_null",              0,     1.0,                   0,            2.0,
    "weaker_signal",           20,     0.6,                   0,            2.0,
    "stronger_signal",         20,     1.4,                   0,            2.0,
    "two_outliers",            20,     1.0,                   2,            2.0,
    "six_outliers",            20,     1.0,                   6,            2.0,
    "weak_factors",            20,     1.0,                   0,            0.4
  ) |>
    as.data.frame()
}

simulate_group <- function(n, mu, loadings, n_outliers) {
  p <- length(mu)
  factors <- matrix(rnorm(n * ncol(loadings)), nrow = n)
  noise <- matrix(rt(n * p, df = 3), nrow = n)
  x <- sweep(factors %*% t(loadings) + noise, 2, mu, "+")

  #random signs make each added spike average zero across repetitions
  if (n_outliers > 0) {
    patients <- sample.int(n, n_outliers)
    spikes <- matrix(sample(c(-8, 8), n_outliers * p, replace = TRUE), nrow = n_outliers)
    x[patients, ] <- x[patients, , drop = FALSE] + spikes
  }
  x
}

#fit the three methods on the same simulated patient groups
fit_simulated_gene_tests <- function(x, y, ranks, alpha = 0.05) {
  p <- ncol(x)
  stopifnot(is.matrix(x), is.matrix(y), ncol(y) == p, all(is.finite(x)), all(is.finite(y)),
            length(ranks) > 0L, !anyDuplicated(ranks), all(ranks == floor(ranks)),
            all(ranks >= 0 & ranks < min(nrow(x), nrow(y), p)),
            length(alpha) == 1L, alpha > 0, alpha < 1)

  gene_results <- function(method, rank, difference, se, raw_p, adjusted_p, called) {
    data.frame(method = method, rank = rank, gene = seq_len(p), difference = as.numeric(difference),
               std_error = as.numeric(se), p_value = as.numeric(raw_p),
               adjusted_p = as.numeric(adjusted_p), called = as.logical(called))
  }

  #welch uses ordinary group means and a separate variance for each group
  welch_p <- welch_se <- numeric(p)
  for (j in seq_len(p)) {
    test <- stats::t.test(x[, j], y[, j], var.equal = FALSE)
    welch_p[j] <- test$p.value
    welch_se[j] <- test$stderr
  }
  welch_bh <- stats::p.adjust(welch_p, method = "BH")
  welch <- gene_results("Welch + BH", NA_integer_, colMeans(x) - colMeans(y),
                        welch_se, welch_p, welch_bh, welch_bh <= alpha)
  rows <- list(welch)

  for (r in ranks) {
    fit <- tryCatch(
      FarmTest::farm.test(X = x, Y = y, KX = r, KY = r, alpha = alpha,
                          alternative = "two.sided", p.method = "normal"),
      error = function(e) stop("farmtest rank ", r, ": ", conditionMessage(e), call. = FALSE)
    )
    difference <- fit$means$X.means - fit$means$Y.means
    #the package returns a standard error for each group mean
    se <- sqrt(fit$stdDev$X.stdDev^2 + fit$stdDev$Y.stdDev^2)
    raw_p <- as.numeric(fit$pValues)
    stopifnot(length(raw_p) == p, all(is.finite(raw_p)), all(is.finite(difference)),
              all(raw_p >= 0 & raw_p <= 1), all(is.finite(se)),
              length(fit$significant) == p, all(fit$significant %in% c(0, 1)))

    #both rules use the same fit. only the adjusted p-values and calls change
    native <- gene_results("FarmTest", r, difference, se, raw_p, fit$pAdjust, fit$significant)
    bh <- native
    bh$method <- "FarmTest + BH"
    bh$adjusted_p <- stats::p.adjust(raw_p, method = "BH")
    bh$called <- bh$adjusted_p <= alpha
    rows <- c(rows, list(native, bh))
  }
  dplyr::bind_rows(rows)
}

score_simulated_genes <- function(tests, truth) {
  #count mistakes separately for each method and rank on this dataset
  tests$truth <- truth[tests$gene]
  tests |>
    dplyr::summarise(
      discoveries = sum(called),
      false = sum(called & truth == 0),
      true = sum(called & truth != 0),
      signals = sum(truth != 0),
      fdp = false / max(discoveries, 1),
      power = if (signals > 0) true / signals else NA_real_,
      #one means the fitted difference keeps the full effect along the planted shift
      retained = if (signals > 0) sum(difference * truth) / sum(truth^2) else NA_real_,
      .by = c(method, rank)
    )
}

save_completed_run <- function(object, path) {
  #finish writing the file before making it available to the next run
  staged <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(staged))
  saveRDS(object, staged)
  fs::file_move(staged, path)
}
