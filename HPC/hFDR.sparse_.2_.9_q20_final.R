# ── Setup: Source FS internal functions ───────────────────────────────────────
original_wd <- getwd()
setwd("../hFDR_expr-main")
source("R/utils.R")
source("R/methods.R")
setwd(original_wd)
# ── Load required libraries ───────────────────────────────────────────────────
library(hFDR)
library(glmnet)
library(tictoc)

# ── Cluster Job Setup ─────────────────────────────────────────────────────────
env <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(env)) {
  env <- 1  # Default for local testing
  cat("Not running as SLURM array, using env = 1\n")
}

# Start timing
pm1 <- proc.time()

# Define parameter combinations (25 seeds per job)
seed_vec <- ((env - 1) * 25 + 1):(env * 25)
print(paste("Running seeds", min(seed_vec), "to", max(seed_vec), "for sparse X design"))

# ── Target Results Directory ──────────────────────────────────────────────────
results_dir <- "hFDR_results_sparse_X_individual"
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

# Define dimensions
d  <- 500   # number of variables (p)
n  <- 1500  # number of observations
d1 <- 30    # number of signal variables

# ── Calibrate theta* once using random X ──────────────────────────────────────
calib_set <- list(
  n = n, p = d, pi1 = d1/d, posit_type = "random",
  calib_method = "lasso", scaling = FALSE, scaling_X = FALSE,
  model_X = FALSE, X_mismodel = FALSE,
  random_X = TRUE,
  X_type = "Sparse",
  X_seed = NA,
  cov_seed = -2023,
  noise = quote(rnorm(n)), random_cov = FALSE,
  sel_method = "lasso", model = "gausslinear"
)

print("Calibrating theta*...")
tic("Theta calibration")
theta_star <- signal_calib(
  set = calib_set,
  X = NULL,
  nreps = 30,
  alpha = 0.2,
  target = 0.8,
  n_cores = 2
)
toc()
print(paste("Calibrated theta* =", round(theta_star, 3)))

# Error bars function
error.bars <- function(x, upper, lower, width = 0.02, lwd = 1, ...) {
  barw <- diff(range(x)) * width
  segments(x, upper, x, lower, lwd = lwd, ...)
  segments(x - barw, upper, x + barw, upper, lwd = lwd, ...)
  segments(x - barw, lower, x + barw, lower, lwd = lwd, ...)
}

# ── Loop through seeds ────────────────────────────────────────────────────────
for (current_seed in seed_vec) {

  print(paste("  Running seed", current_seed))

  p <- d    
  n <- 1500 
  k <- d1   

  # OPEN INDIVIDUAL CANVAS: Creates a single PDF for every separate seed run
  indiv_pdf_name <- sprintf("%s/hFDR_plot_sparse_X_seed_%d.pdf", results_dir, current_seed)
  pdf(indiv_pdf_name, width = 8, height = 6) 

  set.seed(current_seed)

  # Generate unique X matrix per iteration
  X_result <- gene_X(
    X_type = "Sparse",
    n = n,
    p = d,
    X_seed = current_seed,  
    scaling = FALSE,
    model_X = FALSE,
    mis_model = FALSE
  )
  X <- X_result$X
  print(paste("X sparsity:", mean(X == 0), "zeros,", mean(X == 1), "ones"))

  # Generate beta parameters
  beta <- genmu(n = p, pi1 = k/p, mu1 = theta_star,
                posit_type = "random", mu_type = 1)
  nonzero <- which(beta != 0)

  print(paste("    Number of nonzero signals:", length(nonzero)))
  print(paste("    Signal strength range:", round(range(beta[nonzero]), 4)))

  # Generate response outcome vector
  y <- X %*% beta + rnorm(n)

  # Fit glmnet regularization model
  glmnet.cv <- glmnet::cv.glmnet(X, y, alpha = 1, nfolds = 10,
                                 intercept = TRUE, standardize = TRUE, family = "gaussian")

  # Extract tracking lambda sequence
  lambda.lower <- max(which(glmnet.cv$cvm <= glmnet.cv$cvup[which.min(glmnet.cv$cvm)]))
  lambda <- glmnet.cv$lambda[1:lambda.lower]

  # Run original hFDR baseline
  hFDR.original <- hFDR::hFDR(X, y, model = "gausslinear", select = "lasso", lambda = lambda,
                               psi = "pval", se = TRUE, n_sample.se = 10, n_cores = 2)

  # Simulation tracking parameters
  calc_FDP <- function(selected, nonzero){
    p <- NROW(selected)
    nonzero <- (1:p) %in% nonzero
    colSums(selected * !nonzero) / pmax(colSums(selected), 1)
  }

  y.sample <- function() X %*% beta + rnorm(n)

  FDP <- calc_FDP(select.lasso(X, y, lambda), nonzero)
  FDR <- sapply(1:100, function(mc_i){
    y.mc <- y.sample()
    calc_FDP(select.lasso(X, y.mc, lambda), nonzero)
  })
  FDR <- rowMeans(FDR)

  # Compute foundational parameters
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  y_centered <- scale(y, center = TRUE, scale = FALSE)
  Precision <- solve(t(X_centered) %*% X_centered)
  Xy <- t(X_centered) %*% y_centered
  df <- NROW(X_centered) - NCOL(X_centered) - 1
  zvals <- Precision %*% Xy
  sigmahat <- as.numeric(sqrt((sum(y_centered^2) - t(Xy) %*% zvals) / df))
  tvals <- zvals / sqrt(diag(Precision)) / sigmahat
  pvals_all <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)

  # Evaluate alternative thresholds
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

  ##### Compute MSE Optimization Table #####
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

  mse_table_file <- sprintf("%s/mse_table_sparse_X_seed_%d.rds", results_dir, current_seed)
  saveRDS(best_mse_table, mse_table_file)
  print(paste("Saved MSE table to", mse_table_file))

  # Mode verification limits
  lambda_min <- glmnet.cv$lambda.min
  lambda_1se <- glmnet.cv$lambda.1se

  filtered_table <- best_mse_table[best_mse_table$lambda >= lambda_min &
                                     best_mse_table$lambda <= lambda_1se, ]

  optimal_thresholds <- filtered_table$threshold
  threshold_freq <- table(optimal_thresholds)
  optimal_threshold_mode <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])
  print(paste("Optimal threshold (mode between lambda.min and lambda.1se):", optimal_threshold_mode))

  ##### Plot single panel with custom isolated legend #####
  plot(hFDR.original, glmnet.cv)   # FIX: removed unsupported legend = FALSE argument

  optimal_color <- "#006400"
  optimal_pch <- 17
  optimal_name <- paste0("hFDR.custom.", as.integer(optimal_threshold_mode * 10))
  res_optimal <- hFDR_custom_results[[optimal_name]]

  error.bars(x = -log(res_optimal$lambda),
             upper = res_optimal$hFDR + res_optimal$hFDR.se,
             lower = res_optimal$hFDR - res_optimal$hFDR.se,
             width = 0.008, lwd = 0.7,
             col = paste0(optimal_color, as.hexmode(round(0.10*255))))

  points(x = -log(res_optimal$lambda),
         y = res_optimal$hFDR,
         pch = optimal_pch, col = optimal_color, cex = 0.7)

  lines(x = -log(lambda), y = FDP, col = "black", lty = 2, lwd = 1.5)
  lines(x = -log(lambda), y = FDR, col = "black", lty = 1, lwd = 1.5)

  # FIX: legend now labels all plotted elements (hFDR.original, optimal custom, FDP, FDR)
  legend("bottomright",
         legend = c("hFDR.original",
                    paste0("hFDR.custom.optimal (τ = ", optimal_threshold_mode, ")"),
                    "FDP",
                    "FDR"),
         col = c("red", optimal_color, "black", "black"),
         pch = c(NA, optimal_pch, NA, NA),
         lty = c(NA, NA, 2, 1),
         cex = 0.5,
         bg = "white")

 # text(x = par("usr")[1] + 0.02 * diff(par("usr")[1:2]),
 #     y = par("usr")[4] - 0.02 * diff(par("usr")[3:4]),
 #     labels = paste("seed =", current_seed, "| Optimal τ =", optimal_threshold_mode),
 #     pos = 4, cex = 0.5, col = "black")

  # Save raw execution datasets
  result <- c(
    list(
      seed = current_seed,
      n = n, p = p, k = k, X = X, y = y, beta = beta, nonzero = nonzero,
      theta_star = theta_star, pvals = pvals_all, hFDR.original = hFDR.original,
      FDR = FDR, FDP = FDP, glmnet.cv = glmnet.cv, lambda = lambda,
      mse_table = mse_table, best_mse_table = best_mse_table, optimal_threshold = optimal_threshold_mode
    ),
    hFDR_custom_results
  )

  result_file <- sprintf("%s/results_sparse_X_seed_%d.rds", results_dir, current_seed)
  saveRDS(result, result_file)
  print(paste("Saved results to", result_file))

  # Close data stream and save this individual PDF cleanly
  dev.off()
  print(paste("Saved individual plot to", indiv_pdf_name))

} # end seed loop

# Final Execution Output metric tracking
print(proc.time() - pm1)