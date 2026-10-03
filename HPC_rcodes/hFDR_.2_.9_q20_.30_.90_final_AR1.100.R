#####
# Get the SLURM array task ID
# options(error=traceback)
env <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(env)) {
  stop("This script must be run as a SLURM array job")
}

# Start timing
pm1 <- proc.time()

# Load required libraries
library(hFDR)
library(glmnet)

# Define parameter combinations
rho_vec <- c(0.00, 0.30, 0.60, 0.90)
amplitude_vec <- c(3)
seed_vec <- 1:100

# CHANGED: Map env (1-400) to rho and seed
# env   1-100 -> rho_vec[1], seeds 1-100
# env 101-200 -> rho_vec[2], seeds 1-100
# env 201-300 -> rho_vec[3], seeds 1-100
# env 301-400 -> rho_vec[4], seeds 1-100
# CHANGE 1 & 2: 16 → 100 in both lines
rho_index    <- (env - 1) %/% 100 + 1
current_seed <- (env - 1) %%  100 + 1
current_rho  <- rho_vec[rho_index]

print(paste("Running seed", current_seed, "for rho =", current_rho))

# Create results directory if it doesn't exist
results_dir <- sprintf("hFDR_results_quantile.20_rho%.2f", current_rho)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Define all custom thresholds
thresholds <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)

# Generic custom psi function that takes a threshold
make_psi_custom <- function(thresh) {
  function(X, y, variables, threshold = thresh) {
    X <- scale(X, center = TRUE, scale = FALSE)
    y <- scale(y, center = TRUE, scale = FALSE)
    
    Precision <- solve(t(X) %*% X)
    Xy <- t(X) %*% y
    df <- NROW(X) - NCOL(X) - 1
    
    zvals <- Precision %*% Xy
    sigmahat <- as.numeric(sqrt((sum(y^2) - t(Xy) %*% zvals) / df))
    tvals <- zvals / sqrt(diag(Precision)) / sigmahat
    
    pvals <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)
    pvals <- pvals[variables]
    
    psi <- (pvals > threshold)
    normalizer <- rep(1 - threshold, length(variables))
    
    return(list(psi = psi, normalizer = normalizer))
  }
}

# Pre-create all psi functions
psi_functions <- lapply(thresholds, make_psi_custom)
names(psi_functions) <- paste0("psi.custom.", as.integer(thresholds * 10))

# Loop through amplitude (only 1 value here)
for (amplitude in amplitude_vec) {

  # CHANGED: one PDF per seed (no mfrow)
  pdf_name <- sprintf("%s/hFDR_plot_quantile.20_rho_%.2f_seed_%d.pdf",
                      results_dir, current_rho, current_seed)
  pdf(pdf_name, width = 8, height = 6)
  # CHANGED: removed par(mfrow = c(4, 4))

  # Error bars function
  error.bars <- function(x, upper, lower, width = 0.02, lwd = 1, ...) {
    barw <- diff(range(x)) * width
    segments(x, upper, x, lower, lwd = lwd, ...)
    segments(x - barw, upper, x + barw, upper, lwd = lwd, ...)
    segments(x - barw, lower, x + barw, lower, lwd = lwd, ...)
  }

  # CHANGED: no seed loop; current_seed already set above
  print(paste("  Running seed", current_seed,
              "rho =", current_rho, "amplitude =", amplitude))

  # Set seed based on parameters
  set.seed(current_seed * 1000 + amplitude * 100 + current_rho * 10000)

  # Problem parameters (fixed)
  p <- 300           # number of variables
  n <- 500           # number of observations
  k <- 75            # number of variables with nonzero coefficients

  # Generate the variables from a multivariate normal distribution
  mu <- rep(0, p)
  Sigma <- toeplitz(current_rho^(0:(p-1)))
  X <- matrix(rnorm(n*p), n) %*% chol(Sigma)

  # Generate the response from a linear model
  nonzero <- sample(p, k)
  beta <- amplitude * (1:p %in% nonzero) / sqrt(n)
  y.sample <- function() X %*% beta + rnorm(n) + 100
  y <- y.sample()

  # Fit glmnet
  glmnet.cv <- glmnet::cv.glmnet(X, y, alpha = 1, nfolds = 10,
                                 intercept = T, standardize = T, family = "gaussian")

  # generate lambda sequence
  lambda.lower <- max(which(glmnet.cv$cvm <= glmnet.cv$cvup[which.min(glmnet.cv$cvm)]))
  lambda <- glmnet.cv$lambda[1:lambda.lower]

  # compute FDR estimators with s.e. estimation by Bootstrap (original)
  hFDR.original <- hFDR::hFDR(X, y, model = "gausslinear", select = "lasso", lambda = lambda,
                   psi = "pval", se = T, n_sample.se = 10, n_cores = 2)

  # Compare with FDR and FDP in the simulation setting
  calc_FDP <- function(selected, nonzero){
    p <- NROW(selected)
    nonzero <- (1:p) %in% nonzero
    colSums(selected * !nonzero) / pmax(colSums(selected), 1)
  }

  FDP <- calc_FDP(select.lasso(X, y, lambda), nonzero)
  FDR <- sapply(1:100, function(mc_i){
    y.mc <- y.sample()
    calc_FDP(select.lasso(X, y.mc, lambda), nonzero)
  })
  FDR <- rowMeans(FDR)

  # Calculate p-values for all variables
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  y_centered <- scale(y, center = TRUE, scale = FALSE)
  Precision <- solve(t(X_centered) %*% X_centered)
  Xy <- t(X_centered) %*% y_centered
  df <- NROW(X_centered) - NCOL(X_centered) - 1
  zvals <- Precision %*% Xy
  sigmahat <- as.numeric(sqrt((sum(y_centered^2) - t(Xy) %*% zvals) / df))
  tvals <- zvals / sqrt(diag(Precision)) / sigmahat
  pvals_all <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)

  # Run hFDR for all custom thresholds and store in a named list
  hFDR_custom_results <- list()
  for (i in seq_along(thresholds)) {
    name <- paste0("hFDR.custom.", as.integer(thresholds[i] * 10))
    print(paste("    Running", name))
    hFDR_custom_results[[name]] <- hFDR::hFDR(
      X, y,
      model = "gausslinear",
      select = "lasso",
      lambda = lambda,
      psi = psi_functions[[i]],
      se = TRUE,
      n_sample.se = 10,
      n_cores = 2
    )
  }

  ##### NEW: Compute MSE table and optimal threshold #####
  print("Computing MSE table and optimal threshold...")

  lambda_vals <- lambda

  result_list <- list()

  for (i in seq_along(lambda_vals)) {
    for (j in seq_along(thresholds)) {

      name <- paste0("hFDR.custom.", as.integer(thresholds[j] * 10))
      hFDR_est <- hFDR_custom_results[[name]]$hFDR[i]
      hFDR_se_val <- hFDR_custom_results[[name]]$hFDR.se[i]

      all_hFDR_for_lambda <- sapply(thresholds, function(t) {
        n <- paste0("hFDR.custom.", as.integer(t * 10))
        hFDR_custom_results[[n]]$hFDR[i]
      })
      Expected_FDR <- quantile(all_hFDR_for_lambda, 0.20)

      variance <- hFDR_se_val^2
      bias_squared <- (hFDR_est - Expected_FDR)^2
      MSE <- variance + bias_squared

      result_list[[length(result_list) + 1]] <- data.frame(
        lambda = lambda_vals[i],
        threshold = thresholds[j],
        FDR = FDR[i],
        FDP = FDP[i],
        hFDR_estimate = hFDR_est,
        Expected_FDR = Expected_FDR,
        hFDR_se = hFDR_se_val,
        MSE = MSE
      )
    }
  }

  mse_table <- do.call(rbind, result_list)
  rownames(mse_table) <- NULL

  best_rows_list <- list()
  unique_lambdas <- unique(mse_table$lambda)

  for (lambda_val in unique_lambdas) {
    lambda_rows <- mse_table[mse_table$lambda == lambda_val, ]
    min_mse_idx <- which.min(lambda_rows$MSE)
    best_rows_list[[length(best_rows_list) + 1]] <- lambda_rows[min_mse_idx, ]
  }

  best_mse_table <- do.call(rbind, best_rows_list)
  rownames(best_mse_table) <- NULL

  mse_table_file <- sprintf("%s/mse_table_quantile.20_rho_%s_amp_%d_seed_%d_task_%d.rds",
                            results_dir,
                            format(current_rho, nsmall = 2),
                            amplitude,
                            current_seed,
                            env)
  saveRDS(best_mse_table, mse_table_file)
  print(paste("Saved MSE table to", mse_table_file))

  lambda_min <- glmnet.cv$lambda.min
  lambda_1se <- glmnet.cv$lambda.1se

  filtered_table <- best_mse_table[best_mse_table$lambda >= lambda_min &
                                     best_mse_table$lambda <= lambda_1se, ]

  optimal_thresholds <- filtered_table$threshold
  threshold_freq <- table(optimal_thresholds)
  optimal_threshold_mode <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])

  print(paste("Optimal threshold (mode between lambda.min and lambda.1se):", optimal_threshold_mode))

  ##### Plot panel for this seed #####
  plot(hFDR.original, glmnet.cv)

  optimal_color <- "#006400"
  optimal_pch <- 17

  optimal_name <- paste0("hFDR.custom.", as.integer(optimal_threshold_mode * 10))
  res_optimal <- hFDR_custom_results[[optimal_name]]

  error.bars(x = -log(res_optimal$lambda),
             upper = res_optimal$hFDR + res_optimal$hFDR.se,
             lower = res_optimal$hFDR - res_optimal$hFDR.se,
             width = 0.01, lwd = 0.7,
             col = paste0(optimal_color, as.hexmode(round(0.30*255))))

  points(x = -log(res_optimal$lambda),
         y = res_optimal$hFDR,
         pch = optimal_pch, col = optimal_color, cex = 0.7)

  lines(x = -log(lambda), y = FDP, col = "black", lty = 2, lwd = 1.5)
  lines(x = -log(lambda), y = FDR, col = "black", lty = 1, lwd = 1.5)

legend("bottomright",
       legend = c(paste0("hFDR.custom.optimal (τ = ", optimal_threshold_mode, ")"),
                  "FDP",
                  "FDR"),
       col = c(optimal_color, "black", "black"),
       pch = c(optimal_pch, NA, NA),
       lty = c(NA, 2, 1),
       cex = 0.7,
       bg = "white")
       
#text(x = par("usr")[1] + 0.02 * diff(par("usr")[1:2]),
#     y = par("usr")[4] - 0.02 * diff(par("usr")[3:4]),
#     labels = paste("seed =", current_seed, "| Optimal τ =", optimal_threshold_mode),
#     pos = 4, cex = 0.5, col = "black")

  dev.off()                                                       # CHANGED: close PDF right after the single plot
  print(paste("Saved plot to", pdf_name))

  # Save individual RDS results
  result <- c(
    list(
      scenario_id = env,
      rho = current_rho,
      amplitude = amplitude,
      seed_offset = current_seed,
      k = k,
      X = X,
      y = y,
      beta = beta,
      nonzero = nonzero,
      pvals = pvals_all,
      hFDR.original = hFDR.original,
      FDR = FDR,
      FDP = FDP,
      glmnet.cv = glmnet.cv,
      lambda = lambda,
      mse_table = mse_table,
      best_mse_table = best_mse_table,
      optimal_threshold = optimal_threshold_mode
    ),
    hFDR_custom_results
  )

  result_file <- sprintf("%s/results_quantile.20_rho_%s_amp_%d_seed_%d_task_%d.rds",
                         results_dir,
                         format(current_rho, nsmall = 2),
                         amplitude,
                         current_seed,
                         env)
  saveRDS(result, result_file)
  print(paste("Saved results to", result_file))

} # end amplitude loop

# Print timing
print(proc.time() - pm1)