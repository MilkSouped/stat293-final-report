#fit pca separately so each group has its own center and loading directions
fit_loading_spaces <- function(x, y, rank) {
  first <- stats::prcomp(x, rank. = rank, retx = FALSE)
  second <- stats::prcomp(y, rank. = rank, retx = FALSE)
  x <- sweep(x, 2, first$center, "-")
  y <- sweep(y, 2, second$center, "-")
  list(centered = list(x, y), first = first$rotation, second = second$rotation)
}

#the two halves use opposite signs. nearby rows share more weight in the covariance
wald_settings <- function(n) {
  stopifnot(n >= 2L, n %% 2L == 0L)
  bandwidth <- n^(1/3)
  lag <- seq_len(n) - 1L
  bartlett <- pmax(1 - lag / bandwidth, 0)
  weights <- stats::toeplitz(bartlett)
  signs <- rep(c(1, -1), each = n / 2)
  #this upper bound tells us whether rejection is even possible
  maximum <- drop(crossprod(signs, solve(weights, signs)))
  list(n = n, signs = signs, bandwidth = bandwidth, root_weights = chol(weights),
       maximum = maximum)
}

#use the same group for both halves and a different projection in each half
loading_space_wald <- function(fit, split_group, rank, settings,
                               patients = seq_len(settings$n), verify = FALSE) {
  n <- settings$n
  half <- seq_len(n / 2)
  keep <- seq_len(rank)
  x <- fit$centered[[split_group]][patients, , drop = FALSE]
  first <- x[half, , drop = FALSE]
  last <- x[n / 2 + half, , drop = FALSE]
  first_space <- fit$first[, keep, drop = FALSE]
  last_space <- fit$second[, keep, drop = FALSE]

  #average each profile with its projection onto the chosen space
  first <- (first + first %*% first_space %*% t(first_space)) / 2
  last <- (last + last %*% last_space %*% t(last_space)) / 2
  transformed <- rbind(first, last)

  #refit the scores using the smaller patient-by-patient matrix
  directions <- eigen(tcrossprod(transformed), symmetric = TRUE)$vectors
  scores <- sqrt(n) * directions[, keep, drop = FALSE]

  #keep each pair once. squared scores average one and cross-products average zero
  pairs <- which(lower.tri(diag(rank), diag = TRUE), arr.ind = TRUE)
  products <- scores[, pairs[, 1], drop = FALSE] * scores[, pairs[, 2], drop = FALSE]
  squares <- pairs[, 1] == pairs[, 2]
  products[, squares] <- products[, squares, drop = FALSE] - 1
  stopifnot(max(abs(colSums(products))) < 1e-9)

  #count independent terms before asking aod to invert the covariance
  weighted <- settings$root_weights %*% products / sqrt(n)
  eigenvalues <- svd(weighted, nu = 0L, nv = 0L)$d^2
  df <- ncol(products)
  tolerance <- max(df, n) * .Machine$double.eps * eigenvalues[1]
  covariance_rank <- sum(eigenvalues > tolerance)
  feasible <- covariance_rank == df
  condition <- Inf
  statistic <- p_value <- NA_real_
  if (feasible) {
    #compare the two halves, accounting for how the score products vary together
    condition <- eigenvalues[1] / eigenvalues[df]
    difference <- as.numeric(crossprod(products, settings$signs)) / sqrt(n)
    covariance <- crossprod(weighted)
    test <- aod::wald.test(b = difference, Sigma = covariance, Terms = seq_len(df))
    statistic <- unname(test$result$chi2["chi2"])
    p_value <- unname(test$result$chi2["P"])
    stopifnot(statistic >= -1e-8, statistic <= settings$maximum + 1e-6)
    if (verify) check_wald(products, settings$bandwidth, covariance, statistic)
  }
  data.frame(n = n, rank = rank, df = df, covariance_rank = covariance_rank,
             condition_number = condition, feasible = feasible,
             W = statistic, nominal_p = p_value, bandwidth = settings$bandwidth,
             max_possible_W = settings$maximum, cutoff_05 = qchisq(.95, df),
             min_p_if_invertible = if (feasible) pchisq(settings$maximum, df, lower.tail = FALSE) else NA_real_)
}

#check the original match a second way, using the covariance at each lag
check_wald <- function(products, bandwidth, covariance, statistic) {
  last_lag <- ceiling(bandwidth) - 1
  by_lag <- stats::acf(products, lag.max = last_lag, type = "covariance",
                       demean = FALSE, plot = FALSE)$acf
  reference <- matrix(by_lag[1, , ], nrow = ncol(products))
  for (lag in seq_len(last_lag)) {
    weight <- 1 - lag / bandwidth
    current <- matrix(by_lag[lag + 1, , ], nrow = ncol(products))
    reference <- reference + weight * (current + t(current))
  }
  n <- nrow(products)
  half <- seq_len(n / 2)
  first <- colSums(products[half, , drop = FALSE])
  last <- colSums(products[n / 2 + half, , drop = FALSE])
  difference <- (first - last) / sqrt(n)
  check <- stats::mahalanobis(difference, center = FALSE, cov = reference)
  stopifnot(max(abs(covariance - reference)) < 1e-8, abs(statistic - check) < 1e-6)
}
