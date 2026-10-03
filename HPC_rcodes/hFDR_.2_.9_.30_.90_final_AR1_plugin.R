#####
# Get the SLURM array task ID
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
rho_vec       <- c(0.00, 0.30, 0.60, 0.90)
amplitude_vec <- c(3)
seed_vec      <- 1:100

# Map env (1-400) to rho and seed
rho_index    <- (env - 1) %/% 100 + 1
current_seed <- (env - 1) %%  100 + 1
current_rho  <- rho_vec[rho_index]

print(paste("Running seed", current_seed, "for rho =", current_rho))

# Create results directory if it doesn't exist
results_dir <- sprintf("hFDR_results_3panel_rho%.2f", current_rho)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Define all custom thresholds
thresholds <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)

# Colors and pch symbols for threshold points (matching standard hFDR visual style)
thresh_cols <- c("#006400", "#008000", "#0000FF", "#4B0082", 
                 "#8B0000", "#FF4500", "#FFA500", "#800080")
thresh_pchs <- c(17, 18, 15, 16, 17, 18, 15, 16)

# Generic custom psi function generator
make_psi_custom <- function(thresh) {
  function(X, y, variables, threshold = thresh) {
    X <- scale(X, center = TRUE, scale = FALSE)
    y <- scale(y, center = TRUE, scale = FALSE)
    
    Precision <- solve(t(X) %*% X)
    Xy        <- t(X) %*% y
    df        <- NROW(X) - NCOL(X) - 1
    
    zvals    <- Precision %*% Xy
    sigmahat <- as.numeric(sqrt((sum(y^2) - t(Xy) %*% zvals) / df))
    tvals    <- zvals / sqrt(diag(Precision)) / sigmahat
    
    pvals <- 2 * pt(abs(tvals), df = df, lower.tail = FALSE)
    pvals <- pvals[variables]
    
    psi        <- (pvals > threshold)
    normalizer <- rep(1 - threshold, length(variables))
    
    return(list(psi = psi, normalizer = normalizer))
  }
}

# Pre-create all psi functions
psi_functions <- lapply(thresholds, make_psi_custom)
names(psi_functions) <- paste0("psi.custom.", as.integer(thresholds * 10))

# Error bars helper function (native hFDR style)
error.bars <- function(x, upper, lower, width = 0.01, ...) {
  barw <- diff(range(x, na.rm = TRUE)) * width
  segments(x, upper, x, lower, ...)
  segments(x - barw, upper, x + barw, upper, ...)
  segments(x - barw, lower, x + barw, lower, ...)
}

for (amplitude in amplitude_vec) {

  pdf_name <- sprintf("%s/hFDR_3panel_rho_%.2f_seed_%d.pdf",
                      results_dir, current_rho, current_seed)
  pdf(pdf_name, width = 24, height = 5)

  print(paste("  Running seed", current_seed, "rho =", current_rho, "amplitude =", amplitude))

  # Set seed using your exact formula to reproduce identical dataset
  set.seed(current_seed * 1000 + amplitude * 100 + current_rho * 10000)

  # Data parameters
  p <- 300
  n <- 500
  k <- 75

  # Generate full data
  mu     <- rep(0, p)
  Sigma  <- toeplitz(current_rho^(0:(p-1)))
  X      <- matrix(rnorm(n*p), n) %*% chol(Sigma)

  # Generate response
  nonzero  <- sample(p, k)
  beta     <- amplitude * (1:p %in% nonzero) / sqrt(n)
  y.sample <- function() X %*% beta + rnorm(n) + 100
  y        <- y.sample()

  # Fit glmnet
  glmnet.cv <- glmnet::cv.glmnet(X, y, alpha = 1, nfolds = 10,
                                 intercept = TRUE, standardize = TRUE,
                                 family = "gaussian")

  # Generate lambda sequence
  lambda.lower <- max(which(glmnet.cv$cvm <= glmnet.cv$cvup[which.min(glmnet.cv$cvm)]))
  lambda       <- glmnet.cv$lambda[1:lambda.lower]

  # Compute hFDR.original
  hFDR.original <- hFDR::hFDR(X, y,
                               model = "gausslinear", select = "lasso",
                               lambda = lambda, psi = "pval",
                               se = TRUE, n_sample.se = 10, n_cores = 2)

  # Calculate true FDP and FDR
  calc_FDP <- function(selected, nonzero){
    p       <- NROW(selected)
    nonzero <- (1:p) %in% nonzero
    colSums(selected * !nonzero) / pmax(colSums(selected), 1)
  }

  FDP <- calc_FDP(select.lasso(X, y, lambda), nonzero)
  FDR <- sapply(1:100, function(mc_i){
    y.mc <- y.sample()
    calc_FDP(select.lasso(X, y.mc, lambda), nonzero)
  })
  FDR <- rowMeans(FDR)

  # Run hFDR for all custom thresholds
  hFDR_custom_results <- list()
  for (i in seq_along(thresholds)) {
    name <- paste0("hFDR.custom.", as.integer(thresholds[i] * 10))
    hFDR_custom_results[[name]] <- hFDR::hFDR(
      X, y,
      model       = "gausslinear",
      select      = "lasso",
      lambda      = lambda,
      psi         = psi_functions[[i]],
      se          = TRUE,
      n_sample.se = 10,
      n_cores     = 2
    )
  }

  # Build matrix of all threshold estimates across lambdas
  hFDR_matrix <- sapply(thresholds, function(t) {
    name <- paste0("hFDR.custom.", as.integer(t * 10))
    hFDR_custom_results[[name]]$hFDR
  })

  mean_hFDR   <- rowMeans(hFDR_matrix)
  median_hFDR <- apply(hFDR_matrix, 1, median)

  # Setup 1-row, 3-column plot layout
  par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 3.8))
  x_axis <- -log(lambda)

  # ============================================================================
  # Plot 1: All Individual Threshold Estimates with Original SE Bars & Base
  # ============================================================================
  plot(hFDR.original, glmnet.cv)

  for (j in seq_along(thresholds)) {
    name <- paste0("hFDR.custom.", as.integer(thresholds[j] * 10))
    est <- hFDR_custom_results[[name]]$hFDR
    se  <- hFDR_custom_results[[name]]$hFDR.se

    error.bars(x = x_axis, upper = est + se, lower = est - se, 
               width = 0.01, col = paste0(thresh_cols[j], as.hexmode(round(0.3 * 255))))
    points(x_axis, est, pch = thresh_pchs[j], col = thresh_cols[j], cex = 1.1)
  }

  lines(x_axis, FDP, col = "black", lty = 2, lwd = 2.5)
  lines(x_axis, FDR, col = "black", lty = 1, lwd = 2.5)

  legend_labels <- c(paste0("hFDR.custom.", as.integer(thresholds * 10)), "FDP", "FDR")
  legend_cols   <- c(thresh_cols, "black", "black")
  legend_pchs   <- c(thresh_pchs, NA, NA)
  legend_ltys   <- c(rep(NA, length(thresholds)), 2, 1)

  legend("bottomright", legend = legend_labels, col = legend_cols, 
         pch = legend_pchs, lty = legend_ltys, lwd = c(rep(NA, 8), 2.5, 2.5), 
         cex = 0.65, bg = "white")


  # ============================================================================
  # Plot 2: Mean Plug-in Estimator Line
  # ============================================================================
  plot(hFDR.original, glmnet.cv)

  lines(x_axis, FDP, col = "black", lty = 2, lwd = 2.5)
  lines(x_axis, FDR, col = "black", lty = 1, lwd = 2.5)
  lines(x_axis, mean_hFDR, col = "blue", lwd = 2.5)

  legend("bottomright", 
         legend = c("FDR", "FDP", "Mean hFDR Estimator"),
         col    = c("black", "black", "blue"),
         lty    = c(1, 2, 1), lwd = c(2.5, 2.5, 2.5), cex = 0.8, bg = "white")


  # ============================================================================
  # Plot 3: 50th Percentile (Median) Plug-in Estimator Line
  # ============================================================================
  plot(hFDR.original, glmnet.cv)

  lines(x_axis, FDP, col = "black", lty = 2, lwd = 2.5)
  lines(x_axis, FDR, col = "black", lty = 1, lwd = 2.5)
  lines(x_axis, median_hFDR, col = "darkgreen", lwd = 2.5)

  legend("bottomright", 
         legend = c("FDR", "FDP", "Median hFDR Estimator"),
         col    = c("black", "black", "darkgreen"),
         lty    = c(1, 2, 1), lwd = c(2.5, 2.5, 2.5), cex = 0.8, bg = "white")

  dev.off()
  print(paste("Saved 3-panel plot to", pdf_name))

} # end amplitude loop

print(proc.time() - pm1)