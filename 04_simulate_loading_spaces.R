#source this file, then call run_loading_space_simulation()

structural_scenarios <- function() {
  cases <- data.frame(
    scenario = c("rotated_null", "near_tilt", "partial", "perpendicular"),
    label = c("Same space, rotated basis", "One direction tilted 10 degrees",
              "Two of three shared", "All directions perpendicular"),
    common_space = c(TRUE, FALSE, FALSE, FALSE),
    angle_1 = c(0, 0, 0, 90), angle_2 = c(0, 0, 0, 90), angle_3 = c(0, 10, 90, 90)
  )
  angles <- as.matrix(cases[, c("angle_1", "angle_2", "angle_3")])
  cases$overlap <- rowMeans(cospi(angles / 180)^2)
  cases
}

structural_loadings <- function(scenario, p = 80L) {
  #six fixed cosine columns give us two perpendicular sets of three gene directions
  stopifnot(length(p) == 1L, is.finite(p), p >= 7L, p == as.integer(p))
  cases <- structural_scenarios()
  i <- match(scenario, cases$scenario)
  stopifnot(length(i) == 1L, !is.na(i))
  directions <- sqrt(2 / p) * cospi(outer(seq_len(p) - 0.5, 1:6) / p)
  first <- directions[, 1:3]
  extra <- directions[, 4:6]
  #keep the three factor eigenvalues distinct and the same in every case
  strength <- sqrt(p) * c(1.2, 1, 0.8)
  b1 <- sweep(first, 2, strength, "*")
  if (cases$common_space[i]) {
    #turn the first two axes inside the same space and leave the third in place
    rotation <- cbind(c(0, 1, 0), c(-1, 0, 0), c(0, 0, 1))
    b2 <- b1 %*% rotation
  } else {
    angles <- as.numeric(unlist(cases[i, c("angle_1", "angle_2", "angle_3")]))
    second <- sweep(first, 2, cospi(angles / 180), "*") +
      sweep(extra, 2, sinpi(angles / 180), "*")
    b2 <- sweep(second, 2, strength, "*")
  }
  list(B1 = b1, B2 = b2)
}

structural_sample <- function(n, loadings) {
  scores <- matrix(rnorm(n * ncol(loadings)), nrow = n)
  errors <- matrix(rnorm(n * nrow(loadings)), nrow = n)
  scores %*% t(loadings) + errors
}

run_loading_space_simulation <- function(n_replicates = 100L, seed = 294L, output_file = NULL) {
  n <- 100L
  p <- 80L
  rank <- 3L
  alpha <- 0.05
  stopifnot(length(n_replicates) == 1L, is.finite(n_replicates), n_replicates >= 2L,
            n_replicates == as.integer(n_replicates), length(seed) == 1L,
            is.finite(seed), seed == as.integer(seed))
  n_replicates <- as.integer(n_replicates)
  seed <- as.integer(seed)
  for (pkg in c("aod", "fs")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("install the R package ", pkg)
  }
  source("loading_space_wald.R", local = TRUE)
  if (is.null(output_file)) {
    filename <- if (n_replicates == 100L && seed == 294L) "loading_space_simulation.rds" else
      sprintf("loading_space_simulation_%drep_seed%d.rds", n_replicates, seed)
    output_file <- file.path("results", filename)
  }

  cases <- structural_scenarios()
  settings <- wald_settings(n)
  by_case <- vector("list", nrow(cases))
  set.seed(seed)
  for (i in seq_len(nrow(cases))) {
    case <- cases$scenario[i]
    b <- structural_loadings(case, p)
    message(case, ": ", n_replicates, " datasets")
    draws <- vector("list", n_replicates)
    for (j in seq_len(n_replicates)) {
      x <- structural_sample(n, b$B1)
      y <- structural_sample(n, b$B2)
      fit <- fit_loading_spaces(x, y, rank)
      test <- loading_space_wald(fit, split_group = 1L, rank = rank, settings = settings)
      overlap <- sum(crossprod(fit$first, fit$second)^2) / rank
      if (!is.finite(test$nominal_p)) {
        stop("wald test unavailable in ", case, ", replicate ", j)
      }
      draws[[j]] <- data.frame(
        scenario = case, replicate = j, W = test$W, p_value = test$nominal_p,
        reject = test$nominal_p < alpha, fitted_overlap = overlap
      )
    }
    by_case[[i]] <- do.call(rbind, draws)
  }
  replicates <- do.call(rbind, by_case)

  #count rejections and give an exact binomial interval for each scenario
  case_results <- lapply(by_case, function(draws) {
    rejections <- sum(draws$reject)
    rate <- mean(draws$reject)
    interval <- stats::binom.test(rejections, n_replicates)$conf.int
    data.frame(n_replicates = n_replicates, rejections = rejections, rejection_rate = rate,
               mcse = sqrt(rate * (1 - rate) / n_replicates),
               ci_low = interval[1], ci_high = interval[2],
               mean_fitted_overlap = mean(draws$fitted_overlap))
  })
  summary <- cbind(cases, do.call(rbind, case_results))
  result <- list(
    complete = TRUE, settings = list(n_replicates = n_replicates, seed = seed,
                                      p = p, n = n, rank = rank, alpha = alpha,
                                      aod_version = as.character(utils::packageVersion("aod"))),
    scenarios = cases, replicates = replicates, summary = summary
  )
  #save only after every dataset has a result
  fs::dir_create(dirname(output_file))
  staged <- tempfile(pattern = ".structural-", tmpdir = dirname(output_file))
  on.exit(unlink(staged), add = TRUE)
  saveRDS(result, staged)
  fs::file_move(staged, output_file)
  message("saved ", output_file)
  invisible(result)
}
