#' FDR estimator with automatic threshold selection
#'
#' Estimates the FDR using a sequence of psi thresholds and selects the
#' optimal threshold based on minimum MSE between lambda.min and lambda.1se.
#'
#' @param X n-by-p matrix of explanatory variables.
#' @param y response vector of length n.
#' @param model specifies the model assumption. See \code{hFDR} for details.
#' @param select variable selection procedure. See \code{hFDR} for details.
#' @param lambda regularity parameter sequence.
#' @param glmnet.cv a cv.glmnet object used to determine lambda.min and lambda.1se.
#' @param thresholds sequence of thresholds for psi function.
#' @param se logical. Estimate the standard error or not (default).
#' @param n_sample.se number of Bootstrap samples for SE estimation.
#' @param n_cores number of cores for parallel computation.
#'
#' @return An object of class \code{hFDR} with an additional item:
#'  \item{optimal_threshold}{the single optimal threshold selected.}
#'  \item{all_results}{hFDR results for all thresholds.}
#'
#' @export
hFDR.custom <- function(X, y,
                        model       = "gausslinear",
                        select      = "lasso",
                        lambda,
                        glmnet.cv,
                        thresholds  = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
                        se          = TRUE,
                        n_sample.se = 10,
                        n_cores     = 1) {

  # ── Step 1: make psi function for each threshold ───────────────────────────
  make_psi <- function(thresh) {
    function(X, y, variables, threshold = thresh) {
      X <- scale(X, center = TRUE, scale = FALSE)
      y <- scale(y, center = TRUE, scale = FALSE)

      Precision <- solve(t(X) %*% X)
      Xy        <- t(X) %*% y
      df        <- NROW(X) - NCOL(X) - 1

      zvals    <- Precision %*% Xy
      sigmahat <- as.numeric(sqrt((sum(y^2) - t(Xy) %*% zvals) / df))
      tvals    <- zvals / sqrt(diag(Precision)) / sigmahat

      pvals      <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)
      pvals      <- pvals[variables]
      psi        <- (pvals > threshold)
      normalizer <- rep(1 - threshold, length(variables))

      return(list(psi = psi, normalizer = normalizer))
    }
  }

  psi_functions <- lapply(thresholds, make_psi)
  names(psi_functions) <- as.character(thresholds)

  # ── Step 2: run hFDR for each threshold ───────────────────────────────────
  message("Running hFDR for each threshold...")
  hFDR_results <- lapply(seq_along(thresholds), function(i) {
    message("  threshold = ", thresholds[i])
    hFDR(X, y,
         model       = model,
         select      = select,
         lambda      = lambda,
         psi         = psi_functions[[i]],
         se          = se,
         n_sample.se = n_sample.se,
         n_cores     = n_cores)
  })
  names(hFDR_results) <- as.character(thresholds)

  # ── Step 3: compute MSE table for each lambda and threshold ───────────────
  message("Computing MSE table...")
  n_lambda    <- length(lambda)
  result_list <- list()

  for (i in seq_along(lambda)) {
    # collect estimates across all thresholds at this lambda
    ests <- sapply(thresholds, function(tau) {
      hFDR_results[[as.character(tau)]]$hFDR[i]
    })
    ses <- sapply(thresholds, function(tau) {
      hFDR_results[[as.character(tau)]]$hFDR.se[i]
    })

    # reference = 20th percentile across thresholds
    ref      <- quantile(ests, 0.20)
    bias_sq  <- (ests - ref)^2
    variance <- ses^2
    MSE      <- variance + bias_sq

    for (j in seq_along(thresholds)) {
      result_list[[length(result_list) + 1]] <- data.frame(
        lambda    = lambda[i],
        threshold = thresholds[j],
        hFDR_est  = ests[j],
        hFDR_se   = ses[j],
        MSE       = MSE[j]
      )
    }
  }

  mse_table <- do.call(rbind, result_list)

  # ── Step 4: pick best threshold per lambda ────────────────────────────────
  best_rows_list <- list()
  for (lambda_val in unique(mse_table$lambda)) {
    lambda_rows <- mse_table[mse_table$lambda == lambda_val, ]
    min_mse_idx <- which.min(lambda_rows$MSE)
    best_rows_list[[length(best_rows_list) + 1]] <- lambda_rows[min_mse_idx, ]
  }
  best_mse_table <- do.call(rbind, best_rows_list)

  # ── Step 5: pick optimal threshold as MODE between lambda.min and lambda.1se
  lambda_min <- glmnet.cv$lambda.min
  lambda_1se <- glmnet.cv$lambda.1se

  filtered_table <- best_mse_table[
    best_mse_table$lambda >= min(lambda_min, lambda_1se) &
      best_mse_table$lambda <= max(lambda_min, lambda_1se), ]

  threshold_freq        <- table(filtered_table$threshold)
  optimal_threshold     <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])

  message("Optimal threshold selected: ", optimal_threshold)

  # ── Step 6: return hFDR object at optimal threshold ───────────────────────
  res_optimal <- hFDR_results[[as.character(optimal_threshold)]]

  hFDR.obj <- structure(
    list(
      call              = match.call(),
      lambda            = lambda,
      hFDR              = res_optimal$hFDR,
      hFDR.decompose    = res_optimal$hFDR.decompose,
      hFDR.se           = res_optimal$hFDR.se,
      optimal_threshold = optimal_threshold,
      all_results       = hFDR_results,
      mse_table         = mse_table,
      best_mse_table    = best_mse_table
    ),
    class = 'hFDR.custom'
  )

  return(hFDR.obj)
}











