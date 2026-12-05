#fit one pca per group and keep the directions used in both halves of the test
fit_loading_spaces <- function(x, y, rank) {
  groups <- list(x, y)
  fits <- lapply(groups, stats::prcomp, rank. = rank, retx = FALSE)
  centered <- Map(function(values, fit) sweep(values, 2, fit$center, "-"), groups, fits)
  list(centered = centered, first = fits[[1]]$rotation, second = fits[[2]]$rotation)
}

#the two halves use opposite signs. nearby rows share more weight in the covariance
wald_settings <- function(n) {
  stopifnot(n >= 2L, n %% 2L == 0L)
  bandwidth <- n^(1/3)
  lag <- seq_len(n) - 1L
  weights <- stats::toeplitz(pmax(1 - lag / bandwidth, 0))
  signs <- rep(c(1, -1), each = n / 2)
  maximum <- drop(crossprod(signs, solve(weights, signs)))
  list(n = n, signs = signs, bandwidth = bandwidth, root_weights = chol(weights),
       maximum = maximum)
}

#apply the first group's space to the first half and the second group's to the last half
loading_space_wald <- function(fit, split_group, rank, settings,
                               patients = seq_len(settings$n), verify = FALSE) {
  n <- settings$n
  half <- seq_len(n / 2)
  x <- fit$centered[[split_group]][patients, , drop = FALSE]
  first <- x[half, , drop = FALSE]
  last <- x[n / 2 + half, , drop = FALSE]
  first_space <- fit$first[, seq_len(rank), drop = FALSE]
  last_space <- fit$second[, seq_len(rank), drop = FALSE]
  first <- (first + first %*% first_space %*% t(first_space)) / 2
  last <- (last + last %*% last_space %*% t(last_space)) / 2
  gram <- tcrossprod(rbind(first, last))

  #compare the squared factor scores and all pairs of factor scores
  scores <- sqrt(n) * eigen(gram, symmetric = TRUE)$vectors[, seq_len(rank), drop = FALSE]
  pairs <- which(lower.tri(diag(rank), diag = TRUE), arr.ind = TRUE)
  products <- scores[, pairs[, 1], drop = FALSE] * scores[, pairs[, 2], drop = FALSE]
  products <- sweep(products, 2, as.numeric(pairs[, 1] == pairs[, 2]))
  stopifnot(max(abs(colSums(products))) < 1e-9)

  #the wald test needs an invertible covariance for the factor-score products
  weighted <- settings$root_weights %*% products / sqrt(n)
  eigenvalues <- svd(weighted, nu = 0L, nv = 0L)$d^2
  df <- ncol(products)
  tolerance <- max(df, n) * .Machine$double.eps * eigenvalues[1]
  covariance_rank <- sum(eigenvalues > tolerance)
  feasible <- covariance_rank == df
  condition <- Inf
  statistic <- p_value <- NA_real_
  if (feasible) {
    condition <- eigenvalues[1] / eigenvalues[df]
    difference <- as.numeric(crossprod(products, settings$signs)) / sqrt(n)
    covariance <- crossprod(weighted)
    test <- aod::wald.test(b = difference, Sigma = covariance, Terms = seq_len(df))
    statistic <- unname(test$result$chi2["chi2"])
    p_value <- unname(test$result$chi2["P"])
    stopifnot(statistic >= -1e-8, statistic <= settings$maximum + 1e-6)
    if (verify) {
      #check the original match against the lag-by-lag bartlett covariance
      last_lag <- ceiling(settings$bandwidth) - 1L
      cov_by_lag <- stats::acf(products, lag.max = last_lag, type = "covariance",
                               demean = FALSE, plot = FALSE)$acf
      reference <- matrix(cov_by_lag[1, , ], nrow = df)
      for (lag in seq_len(last_lag)) {
        both <- matrix(cov_by_lag[lag + 1L, , ], nrow = df)
        reference <- reference + (1 - lag / settings$bandwidth) * (both + t(both))
      }
      direct_difference <- (colSums(products[half, , drop = FALSE]) -
                            colSums(products[n / 2 + half, , drop = FALSE])) / sqrt(n)
      independent <- stats::mahalanobis(direct_difference, center = FALSE, cov = reference)
      stopifnot(max(abs(covariance - reference)) < 1e-8, abs(statistic - independent) < 1e-6)
    }
  }
  data.frame(n = n, rank = rank, df = df, covariance_rank = covariance_rank,
             condition_number = condition, feasible = feasible,
             W = statistic, nominal_p = p_value, bandwidth = settings$bandwidth,
             max_possible_W = settings$maximum, cutoff_05 = qchisq(.95, df),
             min_p_if_invertible = if (feasible) pchisq(settings$maximum, df, lower.tail = FALSE) else NA_real_)
}
