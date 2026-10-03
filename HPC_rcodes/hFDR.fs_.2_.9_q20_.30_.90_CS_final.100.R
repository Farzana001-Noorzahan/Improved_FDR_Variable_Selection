# Get the SLURM array task ID
env <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(env)) {
  stop("This script must be run as a SLURM array job")
}
pm1 <- proc.time()
print(paste("Working directory at launch:", getwd()))

# ── Libraries ─────────────────────────────────────────────────────────────────
library(hFDR)
library(glmnet)
library(tictoc)

# ── Target Workspace Directory ────────────────────────────────────────────────
script_dir <- "."

# ── Source FS internal functions ──────────────────────────────────────────────
original_wd <- getwd()
setwd("../hFDR_expr-main")
source("R/utils.R")
source("R/methods.R")

# MINIMAL OVERRIDE FIX: Intercept package legends during file sourcing safely
real_legend <- graphics::legend
legend <- function(...) { return(NULL) }  # Forces internal package legends to draw nothing
source("R/plot.R")

legend <- real_legend                     # <── ADD THIS EXACT LINE HERE

setwd(original_wd)

# ── Parameter combinations ────────────────────────────────────────────────────
rho_vec       <- c(0.30, 0.60, 0.90)
amplitude_vec <- c(3)

# ── New Lighter Batch Mapping (5 Seeds Per Task) ──────────────────────────────
rho_index      <- (env - 1) %/% 20 + 1
batch_index    <- (env - 1) %%  20 + 1
current_rho    <- rho_vec[rho_index]
seeds_in_batch <- ((batch_index - 1) * 5 + 1):(batch_index * 5)

print(paste("Running batch", batch_index,
            "(seeds", min(seeds_in_batch), "-", max(seeds_in_batch),
            ") for rho =", current_rho))

# ── Results directory ─────────────────────────────────────────────────────────
results_dir <- sprintf("%s/hFDR_results_fs_quantile.20_rho%.2f", script_dir, current_rho)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# ── Custom psi functions ──────────────────────────────────────────────────────
thresholds <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)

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

psi_functions <- lapply(thresholds, make_psi_custom)
names(psi_functions) <- paste0("psi.custom.", as.integer(thresholds * 10))

# ── Error bars function ───────────────────────────────────────────────────────
error.bars <- function(x, upper, lower, width = 0.02, lwd = 1, ...) {
  barw <- diff(range(x)) * width
  segments(x, upper, x, lower, lwd = lwd, ...)
  segments(x - barw, upper, x + barw, upper, lwd = lwd, ...)
  segments(x - barw, lower, x + barw, lower, lwd = lwd, ...)
}

# ── Main loop ─────────────────────────────────────────────────────────────────
for (amplitude in amplitude_vec) {

  for (current_seed in seeds_in_batch) {

    print(paste("  Running seed", current_seed,
                "rho =", current_rho, "amplitude =", amplitude))

    pdf_name <- sprintf("%s/hFDR_fs_plot_quantile.20_rho_%.2f_seed_%d.pdf",
                        results_dir, current_rho, current_seed)
    pdf(pdf_name, width = 8, height = 6)

    set.seed(rho_index * 100000 + current_seed * 1000 + amplitude * 100)

    # ── Data ──────────────────────────────────────────────────────────────────
    p <- 300; n <- 500; k <- 75
    Sigma <- (1 - current_rho) * diag(p) + current_rho * matrix(1, p, p)  
    X     <- matrix(rnorm(n*p), n) %*% chol(Sigma)

  # Generate the response from a linear model
  nonzero  <- sample(p, k)
  beta     <- amplitude * (1:p %in% nonzero) / sqrt(n)
  y.sample <- function() X %*% beta + rnorm(n) + 100
  y        <- y.sample()
    H0      <- !(1:p %in% nonzero)

    # ── FS tune sequence + CV ─────────────────────────────────────────────────
    method   <- "fs"
    tune_seq <- 1:round(0.75*p)

    select_fn <- function(X, y, lambda){
      select_variables(X, y, lambda, method = method)
    }
    pred_fit <- function(X.new, X, y, lambda){
      model_predict(X.new, X, y, lambda, method = method, use_mle = F)
    }

    cv.obj      <- cv.model(X, y, tune_seq, pred_fit, select_fn, nfold = 10)
    lambda.hFDR <- subset_lambda(cv.obj, n_tune = 60)

    # ── hFDR original ─────────────────────────────────────────────────────────
    hFDR.original <- hFDR::hFDR(X, y,
                                 model       = "gausslinear",
                                 select      = "fs",
                                 lambda      = lambda.hFDR,
                                 psi         = "pval",
                                 se          = TRUE,
                                 n_sample.se = 10,
                                 n_cores     = 2)

    # ── FDP, FPP, FDR, FPR ────────────────────────────────────────────────────
    calc_FDP <- function(selected, nonzero){
      p       <- NROW(selected)
      nonzero <- (1:p) %in% nonzero
      colSums(selected * !nonzero) / pmax(colSums(selected), 1)
    }

    selected <- select_variables(X, y, tune_seq, method)
    FDP      <- calc_sel_FDP(selected, H0)
    FPP      <- 1 - calc_sel_power(selected, H0)

    error.samples <- sapply(1:100, function(mc_i){
      y.mc <- y.sample()
      sel  <- select_variables(X, y.mc, tune_seq, method)
      FDP  <- calc_sel_FDP(sel, H0)
      FPP  <- 1 - calc_sel_power(sel, H0)
      return(c(FDP, FPP))
    })
    n_tune <- length(tune_seq)
    FDR    <- rowMeans(error.samples[1:n_tune, ])
    FPR    <- rowMeans(error.samples[(n_tune+1):(2*n_tune), ])
    errors <- list(FDP = FDP, FPP = FPP, FDR = FDR, FPR = FPR)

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
    for (i in seq_along(thresholds)) {
      name <- paste0("hFDR.custom.", as.integer(thresholds[i] * 10))
      hFDR_custom_results[[name]] <- hFDR::hFDR(
        X, y,
        model       = "gausslinear",
        select      = "fs",
        lambda      = lambda.hFDR,
        psi         = psi_functions[[i]],
        se          = TRUE,
        n_sample.se = 10,
        n_cores     = 2
      )
    }

    # ── MSE table ─────────────────────────────────────────────────────────────
    lambda_vals <- lambda.hFDR
    result_list <- list()

    for (i in seq_along(lambda_vals)) {
      for (j in seq_along(thresholds)) {
        name         <- paste0("hFDR.custom.", as.integer(thresholds[j] * 10))
        hFDR_est     <- hFDR_custom_results[[name]]$hFDR[i]
        hFDR_se_val  <- hFDR_custom_results[[name]]$hFDR.se[i]

        all_hFDR_for_lambda <- sapply(thresholds, function(t) {
          n <- paste0("hFDR.custom.", as.integer(t * 10))
          hFDR_custom_results[[n]]$hFDR[i]
        })
        Expected_FDR  <- quantile(all_hFDR_for_lambda, 0.20)
        variance      <- hFDR_se_val^2
        bias_squared  <- (hFDR_est - Expected_FDR)^2
        MSE           <- variance + bias_squared

        result_list[[length(result_list) + 1]] <- data.frame(
          lambda        = lambda_vals[i],
          threshold     = thresholds[j],
          FDR           = FDR[i],
          FDP           = FDP[i],
          hFDR_estimate = hFDR_est,
          Expected_FDR  = Expected_FDR,
          hFDR_se       = hFDR_se_val,
          MSE           = MSE
        )
      }
    }

    mse_table <- do.call(rbind, result_list)
    rownames(mse_table) <- NULL

    best_rows_list <- list()
    for (lambda_val in unique(mse_table$lambda)) {
      lambda_rows <- mse_table[mse_table$lambda == lambda_val, ]
      min_mse_idx <- which.min(lambda_rows$MSE)
      best_rows_list[[length(best_rows_list) + 1]] <- lambda_rows[min_mse_idx, ]
    }
    best_mse_table <- do.call(rbind, best_rows_list)
    rownames(best_mse_table) <- NULL

    mse_table_file <- sprintf("%s/mse_table_fs_quantile.20_rho_%s_amp_%d_seed_%d_task_%d.rds",
                              results_dir, format(current_rho, nsmall = 2), amplitude, current_seed, env)
    saveRDS(best_mse_table, mse_table_file)

    # ── Optimal threshold ─────────────────────────────────────────────────────
    step_min <- cv.obj$lambda[cv.obj$index[1]]
    step_1se <- cv.obj$lambda[cv.obj$index[2]]

    filtered_table     <- best_mse_table[best_mse_table$lambda >= min(step_min, step_1se) &
                                           best_mse_table$lambda <= max(step_min, step_1se), ]
    optimal_thresholds <- filtered_table$threshold
    threshold_freq      <- table(optimal_thresholds)
    optimal_threshold_mode <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])

    # ── Plot ──────────────────────────────────────────────────────────────────
    plot(hFDR.original, cv.obj, errors,
         sign.tune = 1,
         xlab      = "number of steps",
         show_cv   = TRUE,
         log_cv    = FALSE,
         log_x     = FALSE)

    error.bars(x      = hFDR.original$lambda,
               upper = hFDR.original$hFDR + hFDR.original$hFDR.se,
               lower = hFDR.original$hFDR - hFDR.original$hFDR.se,
               width = 0.01, lwd = 0.7,
               col   = paste0("#FF0000", as.hexmode(round(0.25*255))))

    optimal_color <- "#006400"
    optimal_pch   <- 17
    optimal_name  <- paste0("hFDR.custom.", as.integer(optimal_threshold_mode * 10))
    res_optimal   <- hFDR_custom_results[[optimal_name]]

    error.bars(x      = res_optimal$lambda,
               upper = res_optimal$hFDR + res_optimal$hFDR.se,
               lower = res_optimal$hFDR - res_optimal$hFDR.se,
               width = 0.01, lwd = 0.7,
               col   = paste0(optimal_color, as.hexmode(round(0.30*255))))

    points(x   = res_optimal$lambda,
           y   = res_optimal$hFDR,
           pch = optimal_pch, col = optimal_color, cex = 0.7)

    lines(x = tune_seq, y = FDP, col = "black", lty = 2, lwd = 1.5)
    lines(x = tune_seq, y = FDR, col = "black", lty = 1, lwd = 1.5)

    graphics::legend("bottomright",
           legend = paste0("hFDR.custom.optimal (τ = ", optimal_threshold_mode, ")"),
           col    = optimal_color,
           pch    = optimal_pch,
           lty    = 0,            
           merge  = FALSE,        
           cex    = 0.7,
           bg     = "white")

   # text(x      = par("usr")[1] + 0.02 * diff(par("usr")[1:2]),
    #     y      = par("usr")[4] - 0.02 * diff(par("usr")[3:4]),
    #     labels = paste("seed =", current_seed, "| Optimal τ =", optimal_threshold_mode),
    #     pos = 4, cex = 0.5, col = "black")

    # ── Save RDS ──────────────────────────────────────────────────────────────
    result <- c(
      list(
        scenario_id       = env,
        rho               = current_rho,
        amplitude         = amplitude,
        seed_offset       = current_seed,
        k                 = k,
        X                 = X,
        y                 = y,
        beta              = beta,
        nonzero           = nonzero,
        pvals             = pvals_all,
        hFDR.original     = hFDR.original,
        hFDR.optimal      = res_optimal,
        FDR               = FDR,
        FDP               = FDP,
        cv.obj            = cv.obj,
        lambda            = lambda.hFDR,
        mse_table         = mse_table,
        best_mse_table    = best_mse_table,
        optimal_threshold = optimal_threshold_mode
      ),
      hFDR_custom_results
    )

    result_file <- sprintf("%s/results_fs_quantile.20_rho_%s_amp_%d_seed_%d_task_%d.rds",
                           results_dir, format(current_rho, nsmall = 2), amplitude, current_seed, env)
    saveRDS(result, result_file)

    dev.off()
  }
}
print(proc.time() - pm1)