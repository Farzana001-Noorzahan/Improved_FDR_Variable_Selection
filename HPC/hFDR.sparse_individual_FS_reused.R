# ── Setup: Source FS internal functions ───────────────────────────────────────
original_wd <- getwd()
setwd("../hFDR_expr-main")     # one level up, not two
source("R/utils.R")
source("R/methods.R")

# MINIMAL OVERRIDE FIX: Intercept package legends during file sourcing safely
real_legend <- graphics::legend
legend <- function(...) { return(NULL) }  # Forces internal package legends to draw nothing
source("R/plot.R")

legend <- real_legend                     # <── MINIMAL FIX 1: Restores native layout engine

setwd(original_wd)

# ── Load required libraries ───────────────────────────────────────────────────
library(hFDR)
library(glmnet)
library(tictoc)

# ── Cluster Job Setup ─────────────────────────────────────────────────────────
env <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(env)) {
  env <- 1
  cat("Not running as SLURM array, using env = 1\n")
}

pm1 <- proc.time()
seed_vec <- ((env - 1) * 25 + 1):(env * 25)
seed_vec <- 26   # TEMP OVERRIDE — same as before

print(paste("Running seeds", min(seed_vec), "to", max(seed_vec),
            "for sparse X design (FS selection, REUSING lasso X/y/beta)"))
flush(stdout())

# lasso .rds files are in the subfolder, one level down from this script
lasso_results_dir = "hFDR_results_sparse_X_individual"

# save FS output right here, next to the script
results_dir <- "."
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

psi_functions <- lapply(thresholds, make_psi_custom)
names(psi_functions) <- paste0("psi.custom.", as.integer(thresholds * 10))

# Error bars function
error.bars <- function(x, upper, lower, width = 0.02, lwd = 1, ...) {
  barw <- diff(range(x)) * width
  segments(x, upper, x, lower, lwd = lwd, ...)
  segments(x - barw, upper, x + barw, upper, lwd = lwd, ...)
  segments(x - barw, lower, x + barw, lower, lwd = lwd, ...)
}

method <- "fs"

# ── Loop through seeds ────────────────────────────────────────────────────────
for (current_seed in seed_vec) {

  print(paste("  Running seed", current_seed)); flush(stdout())
  tic(paste("TOTAL seed", current_seed))

  # ── Load precomputed X, y, beta, nonzero from the lasso run ─────────────────
  lasso_file <- sprintf("%s/results_sparse_X_seed_%d.rds", lasso_results_dir, current_seed)

  if (!file.exists(lasso_file)) {
    print(paste("    SKIPPING seed", current_seed, "- lasso result file not found:", lasso_file))
    flush(stdout())
    next
  }

  lasso_result <- readRDS(lasso_file)
  X          <- lasso_result$X
  y          <- lasso_result$y
  beta       <- lasso_result$beta
  nonzero    <- lasso_result$nonzero
  theta_star <- lasso_result$theta_star
  
  # ── MINIMAL FIX 2: Set absolute reproducible loop seed to sync outputs ─────
  set.seed(26 * 1000 + 3 * 100)
  
  p <- ncol(X); n <- nrow(X); k <- length(nonzero)
  H0 <- !(1:p %in% nonzero)

  print(paste("    Loaded X:", nrow(X), "x", ncol(X), "| nonzero signals:", length(nonzero)))
  flush(stdout())

  # OPEN INDIVIDUAL CANVAS
  indiv_pdf_name <- sprintf("%s/hFDR_plot_sparse_X_FS_reused_seed_%d.pdf", results_dir, current_seed)
  pdf(indiv_pdf_name, width = 8, height = 6)

  y.sample <- function() X %*% beta + rnorm(n)

  # ── FS tune sequence + CV ─────────────────────────────────────────────────
  tune_seq <- 1:round(0.75 * p)

  select_fn <- function(X, y, lambda) select_variables(X, y, lambda, method = method)
  pred_fit  <- function(X.new, X, y, lambda) model_predict(X.new, X, y, lambda, method = method, use_mle = F)

  print("    Starting cv.model() (FS tuning)..."); flush(stdout())
  tic("cv.model")
  cv.obj <- cv.model(X, y, tune_seq, pred_fit, select_fn, nfold = 10)
  toc(); flush(stdout())

  lambda.hFDR <- subset_lambda(cv.obj, n_tune = 60)

  print("    Starting hFDR baseline..."); flush(stdout())
  tic("hFDR baseline")
  hFDR.original <- hFDR::hFDR(X, y, model = "gausslinear", select = "fs", lambda = lambda.hFDR,
                               psi = "pval", se = TRUE, n_sample.se = 10, n_cores = 2)
  toc(); flush(stdout())

  # ── FDP / FDR via Monte Carlo ──────────────────────────────────────────────
  selected <- select_variables(X, y, tune_seq, method)
  FDP <- calc_sel_FDP(selected, H0)

  print("    Starting 100 MC reps for FDR..."); flush(stdout())
  tic("100 MC reps")
  error.samples <- sapply(1:100, function(mc_i){
    y.mc <- y.sample()
    sel  <- select_variables(X, y.mc, tune_seq, method)
    calc_sel_FDP(sel, H0)
  })
  toc(); flush(stdout())

  FDR <- rowMeans(error.samples)
  errors <- list(FDP = FDP, FDR = FDR)

  # ── p-values ──────────────────────────────────────────────────────────────
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  y_centered <- scale(y, center = TRUE, scale = FALSE)
  Precision  <- solve(t(X_centered) %*% X_centered)
  Xy         <- t(X_centered) %*% y_centered
  df         <- NROW(X_centered) - NCOL(X_centered) - 1
  zvals      <- Precision %*% Xy
  sigmahat   <- as.numeric(sqrt((sum(y_centered^2) - t(Xy) %*% zvals) / df))
  tvals      <- zvals / sqrt(diag(Precision)) / sigmahat
  pvals_all  <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)

  # ── Custom psi hFDR ───────────────────────────────────────────────────────
  hFDR_custom_results <- list()
  tic("all 8 custom-threshold hFDR calls")
  for (i in seq_along(thresholds)) {
    name <- paste0("hFDR.custom.", as.integer(thresholds[i] * 10))
    print(paste("    Running", name)); flush(stdout())
    hFDR_custom_results[[name]] <- hFDR::hFDR(
      X, y,
      model = "gausslinear",
      select = "fs",
      lambda = lambda.hFDR,
      psi = psi_functions[[i]],
      se = TRUE,
      n_sample.se = 10,
      n_cores = 2
    )
  }
  toc(); flush(stdout())

  # ── MSE table ─────────────────────────────────────────────────────────────
  print("Computing MSE table and optimal threshold..."); flush(stdout())
  lambda_vals <- lambda.hFDR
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

  mse_table_file <- sprintf("%s/mse_table_sparse_X_FS_reused_seed_%d.rds", results_dir, current_seed)
  saveRDS(best_mse_table, mse_table_file)
  print(paste("Saved MSE table to", mse_table_file)); flush(stdout())

  # Mode verification limits
  step_min <- cv.obj$lambda[cv.obj$index[1]]
  step_1se <- cv.obj$lambda[cv.obj$index[2]]

  filtered_table <- best_mse_table[best_mse_table$lambda >= min(step_min, step_1se) &
                                     best_mse_table$lambda <= max(step_min, step_1se), ]

  optimal_thresholds <- filtered_table$threshold
  threshold_freq <- table(optimal_thresholds)
  optimal_threshold_mode <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])
  print(paste("Optimal threshold (mode between step_min and step_1se):", optimal_threshold_mode))
  flush(stdout())

  ##### Plot #####
  plot(hFDR.original, cv.obj, errors,
       sign.tune = 1,
       xlab      = "number of steps",
       show_cv   = TRUE,
       log_cv    = FALSE,
       log_x     = FALSE)

  # ── MINIMAL FIX 3: Re-add Baseline original Red Error Bars ──────────────────
  error.bars(x = hFDR.original$lambda,
             upper = hFDR.original$hFDR + hFDR.original$hFDR.se,
             lower = hFDR.original$hFDR - hFDR.original$hFDR.se,
             width = 0.015, lwd = 0.7,
             col = paste0("#FF0000", as.hexmode(round(0.35*255))))

  optimal_color <- "#006400"
  optimal_pch <- 17
  optimal_name <- paste0("hFDR.custom.", as.integer(optimal_threshold_mode * 10))
  res_optimal <- hFDR_custom_results[[optimal_name]]

  error.bars(x = res_optimal$lambda,
             upper = res_optimal$hFDR + res_optimal$hFDR.se,
             lower = res_optimal$hFDR - res_optimal$hFDR.se,
             width = 0.015, lwd = 0.7,
             col = paste0(optimal_color, as.hexmode(round(0.35*255))))

  points(x = res_optimal$lambda,
         y = res_optimal$hFDR,
         pch = optimal_pch, col = optimal_color, cex = 0.7)

  lines(x = tune_seq, y = FDP, col = "black", lty = 2, lwd = 1.5)
  lines(x = tune_seq, y = FDR, col = "black", lty = 1, lwd = 1.5)

  # ── MINIMAL FIX 4: Reverted back to naked loop-safe legend() call ───────────
  graphics::legend("bottomright",
         legend = paste0("hFDR.custom.optimal (τ = ", optimal_threshold_mode, ")"),
         col = optimal_color,
         pch = optimal_pch,
         lty = 0,
         cex = 0.7,
         bg = "white")

  # ── Save RDS ──────────────────────────────────────────────────────────────
  result <- c(
    list(
      seed = current_seed,
      n = n, p = p, k = k, X = X, y = y, beta = beta, nonzero = nonzero,
      theta_star = theta_star, pvals = pvals_all, hFDR.original = hFDR.original,
      FDR = FDR, FDP = FDP, cv.obj = cv.obj, lambda = lambda.hFDR,
      mse_table = mse_table, best_mse_table = best_mse_table, optimal_threshold = optimal_threshold_mode
    ),
    hFDR_custom_results
  )

  result_file <- sprintf("%s/results_sparse_X_FS_reused_seed_%d.rds", results_dir, current_seed)
  saveRDS(result, result_file)
  print(paste("Saved results to", result_file)); flush(stdout())

  dev.off()
  print(paste("Saved individual plot to", indiv_pdf_name))
  toc(); flush(stdout())  # closes TOTAL seed timer

} # end seed loop

print(proc.time() - pm1)