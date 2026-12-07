#each row gives the angles between the three pairs of loading directions
structural_scenarios <- function() {
  cases <- dplyr::tribble(
    ~scenario,       ~label,                           ~common_space, ~angle_1, ~angle_2, ~angle_3,
    "rotated_null",  "Same space, rotated basis",      TRUE,                 0,        0,        0,
    "near_tilt",     "One direction tilted 10 degrees", FALSE,                0,        0,       10,
    "partial",       "Two of three shared",            FALSE,                0,        0,       90,
    "perpendicular", "All directions perpendicular",   FALSE,               90,       90,       90
  )
  cases <- as.data.frame(cases)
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
  positions <- (seq_len(p) - 0.5)
  directions <- sqrt(2 / p) * cospi(outer(positions, 1:6) / p)
  first <- directions[, 1:3]
  extra <- directions[, 4:6]
  #keep the three factor eigenvalues distinct and the same in every case
  strength <- sqrt(p) * c(1.2, 1, 0.8)
  b1 <- sweep(first, 2, strength, "*")
  if (cases$common_space[i]) {
    #turn the first two axes inside the same space and leave the third in place
    b2 <- cbind(b1[, 2], -b1[, 1], b1[, 3])
  } else {
    #tilt each column toward its own perpendicular direction
    angles <- c(cases$angle_1[i], cases$angle_2[i], cases$angle_3[i])
    second <- first
    for (j in 1:3) {
      angle <- angles[j] / 180
      second[, j] <- first[, j] * cospi(angle) + extra[, j] * sinpi(angle)
    }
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
  for (pkg in c("aod", "dplyr", "fs")) {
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
    by_case[[i]] <- dplyr::bind_rows(draws)
  }
  replicates <- dplyr::bind_rows(by_case)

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
  summary <- cbind(cases, dplyr::bind_rows(case_results))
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

