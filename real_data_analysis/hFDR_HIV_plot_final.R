#!/usr/bin/env Rscript
setwd(".")
env <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if(is.na(env)) stop("This script must be run as a SLURM array job")
pm1 <- proc.time()
library(here)
library(tidyverse)
library(tictoc)
library(hFDR)
source(here("R", "methods.R"))
source(here("R", "HIV", "utils.R"))
source(here("R", "plot.R"))
method <- "lasso"
indeces <- list("1" = 1:7, "2" = 1:6, "3" = 1:3)
all_combos <- do.call(rbind, lapply(names(indeces), function(x_idx){
  data.frame(drugClass_X_index = as.integer(x_idx),
             drug_y_index      = indeces[[x_idx]])
}))
drugClass_X_index <- all_combos$drugClass_X_index[env]
drug_y_index      <- all_combos$drug_y_index[env]
cat("Task ID:", env, "-> drugClass_X_index:", drugClass_X_index,
    "drug_y_index:", drug_y_index, "\n")
load(here("data", "HIV", "HIV_data.RData"))


# build signal_genes
signal_genes <- list()
for (drug_class in c("PI", "NRTI", "NNRTI")){
  base_url <- 'http://hivdb.stanford.edu/pages/published_analysis/genophenoPNAS2006'
  tsm_url <- paste(base_url, 'MUTATIONLISTS', 'NP_TSM', drug_class, sep = '/')
  tsm_df <- read.delim(tsm_url, header = FALSE, stringsAsFactors = FALSE)
  signals <- unlist(sapply(1:NROW(tsm_df), function(row){
    paste(tsm_df[row, 1], unlist(strsplit(tsm_df[row, 2], " ")), sep = ".")
  }))
  signal_genes[[paste0(drug_class, 1)]] <- paste0("P", signals)
}

data <- get_X_y(drugClass_X_index, drug_y_index)
X <- data$X
y <- data$y
n <- NROW(X)
p <- NCOL(X)
tune_seq <- gene_lambda(X, y)
select   <- function(X, y, lambda) select_variables(X, y, lambda, method = method)
pred_fit <- function(X.new, X, y, lambda) model_predict(X.new, X, y, lambda, method = method, use_mle = F)
cv.obj      <- cv.model(X, y, tune_seq, pred_fit, select, nfold = 10)
lambda.hFDR <- subset_lambda(cv.obj, n_tune = 40)
tic()
hFDR.obj <- hFDR(X, y, model = "gausslinear", select = method, lambda = lambda.hFDR,
                 psi = "pval", se = T, n_sample.se = 10, n_cores = 2)
toc()
tvals        <- lm_to_t(y, X)
pvals        <- pvals_t(tvals$tvals, tvals$df, side = "two")
stat_signals <- which(pvals < 0.01 / p)
selected <- select_variables(X, y, tune_seq, method)
FDP <- sapply(1:length(tune_seq), function(tune_i){
  sel <- which(selected[, tune_i])
  get_FDP(sel, data$genes, data$drug_class, stat_signals)
})
errors <- list(FDP = FDP)
expr_name <- paste0(drugClass_X_index, "_", drug_y_index, "-", data$drug_name)

# Scale once only
hFDR.obj$lambda <- hFDR.obj$lambda * n
cv.obj$lambda   <- cv.obj$lambda * n

# Compute lambda.min and lambda.1se after single scaling
cv.obj$lambda.min <- cv.obj$lambda[which.min(cv.obj$cvm)]
cv_se_at_min      <- (cv.obj$cvup - cv.obj$cvm)[which.min(cv.obj$cvm)]
cv.obj$lambda.1se <- cv.obj$lambda[min(which(cv.obj$cvm <= min(cv.obj$cvm) + cv_se_at_min))]

# ---- custom psi functions for thresholds 0.2 to 0.9 ----
thresholds <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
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

# ---- run hFDR for each custom threshold ----
hFDR_custom_results <- list()
for (i in seq_along(thresholds)) {
  name <- paste0("hFDR.custom.", as.integer(thresholds[i] * 10))
  cat("Running", name, "\n")
  hFDR_custom_results[[name]] <- hFDR(
    X, y, model = "gausslinear", select = method,
    lambda = lambda.hFDR,
    psi = psi_functions[[i]],
    se = TRUE, n_sample.se = 10, n_cores = 2
  )
  hFDR_custom_results[[name]]$lambda <- hFDR_custom_results[[name]]$lambda * n
}

# ---- compute MSE table and optimal threshold ----
lambda_vals <- hFDR.obj$lambda   # already scaled
result_list <- list()
for (i in seq_along(lambda_vals)) {
  all_hFDR_for_lambda <- sapply(thresholds, function(t) {
    nm <- paste0("hFDR.custom.", as.integer(t * 10))
    hFDR_custom_results[[nm]]$hFDR[i]
  })
  Expected_FDR <- quantile(all_hFDR_for_lambda, 0.20)
  for (j in seq_along(thresholds)) {
    nm <- paste0("hFDR.custom.", as.integer(thresholds[j] * 10))
    hFDR_est    <- hFDR_custom_results[[nm]]$hFDR[i]
    hFDR_se_val <- hFDR_custom_results[[nm]]$hFDR.se[i]
    MSE <- hFDR_se_val^2 + (hFDR_est - Expected_FDR)^2
    result_list[[length(result_list) + 1]] <- data.frame(
      lambda = lambda_vals[i], threshold = thresholds[j],
      hFDR_estimate = hFDR_est, Expected_FDR = Expected_FDR,
      hFDR_se = hFDR_se_val, MSE = MSE
    )
  }
}
mse_table <- do.call(rbind, result_list)

# best threshold per lambda
best_mse_table <- do.call(rbind, lapply(unique(mse_table$lambda), function(lv){
  rows <- mse_table[mse_table$lambda == lv, ]
  rows[which.min(rows$MSE), ]
}))

# optimal threshold = mode between lambda.min and lambda.1se
filtered_table <- best_mse_table[best_mse_table$lambda >= cv.obj$lambda.1se &
                                   best_mse_table$lambda <= cv.obj$lambda.min, ]

# CHANGE 1: fallback if filtered_table is empty
if(nrow(filtered_table) == 0){
  cat("Warning: no lambdas between lambda.1se and lambda.min, using full range\n")
  filtered_table <- best_mse_table
}

threshold_freq        <- table(filtered_table$threshold)
optimal_threshold     <- as.numeric(names(threshold_freq)[which.max(threshold_freq)])
cat("Optimal threshold:", optimal_threshold, "\n")

optimal_name <- paste0("hFDR.custom.", as.integer(optimal_threshold * 10))
res_optimal  <- hFDR_custom_results[[optimal_name]]

dir.create(here("figs", "HIV"), recursive = TRUE, showWarnings = FALSE)

# CHANGE 2: new filename to avoid overwriting originals
pdf(file = here("figs", "HIV", paste0(expr_name, "_custom_optimal.pdf")), width = 5, height = 3.8)
par(mar = c(4,4,3,4), cex = 1, cex.axis = 1, cex.lab = 1)
plot(hFDR.obj, cv.obj, errors, sign.tune = -1,
     show_cv = T, show_hFDR = T, show_FPR = F, log_cv = F, log_x = T,
     xlab = "-log(lambda)", FDP.leg = expression(paste("TSM ", widehat(FDP))))

# ---- green triangle overlay for optimal threshold ----
error.bars(-log(res_optimal$lambda),
           res_optimal$hFDR + res_optimal$hFDR.se,
           res_optimal$hFDR - res_optimal$hFDR.se,
           width = 0.008, lwd = 0.7,
           col = paste0("#006400", as.hexmode(round(0.10 * 255))))
points(-log(res_optimal$lambda), res_optimal$hFDR,
       pch = 17, col = "#006400", cex = 0.7)
legend("topleft", inset = 0.05,
       legend = paste0("hFDR.custom (τ=", optimal_threshold, ")"),
       pch = 17, col = "#006400", cex = 0.7, bg = "white")

dev.off()

# ---- save results to RDS ----
result <- list(
  expr_name         = expr_name,
  drugClass_X_index = drugClass_X_index,
  drug_y_index      = drug_y_index,
  drug_name         = data$drug_name,
  hFDR.original     = hFDR.obj,
  hFDR.custom       = hFDR_custom_results,
  cv.obj            = cv.obj,
  FDP               = errors$FDP,
  mse_table         = mse_table,
  best_mse_table    = best_mse_table,
  optimal_threshold = optimal_threshold
)
dir.create(here("data", "HIV", "expr_custom"), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, file = here("data", "HIV", "expr_custom", paste0(expr_name, ".rds")))
cat("Saved RDS to", here("data", "HIV", "expr_custom", paste0(expr_name, ".rds")), "\n")

cat("Total time:\n")
print(proc.time() - pm1)