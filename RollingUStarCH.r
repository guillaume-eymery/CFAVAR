library(readxl)
library(cforecast)
library(vars)
FILE_XLSX <- "large_favar_dataset.xlsx"
DATA_SHEET <- "raw"
VAR_DESC_SHEET <- "variable_description"
n_latent_factors <- 3
data <- read_excel(FILE_XLSX, sheet = DATA_SHEET)
transf_codes <- read_excel(FILE_XLSX, sheet = VAR_DESC_SHEET)
slow_vars <- c("CPIAUCSL","CPILFESL","CUSR0000SEHA","CUUR0000SETA01",
"CUSR0000SETA02","CUSR0000SAF11","CPIENGSL","CUSR0000SAM2","CHNCPIALLMINMEI",
  "PPIACO","WPU0911","PCU325211325211","WPU101707","PCUOMFGOMFG","PCU325325","WPUSI012011","PCU311311",
  "PCU325412325412","PCU483111483111","PPIIDC","WPU012","PCU482111482111","WPU0561","HOUST","TOTALSL",
  "RETAILIMSA",
  "BUSINV",
  "PCEDG",
  "PCEPI",
  "PCE",
  "PCES",
  "USTRADE",
  "TTLCONS",
  "ALTSALES",
  "AUINSA",
  "UNDCONTSA",
  "CES4300000001",
  "CES4348400001",
  "USFIRE",
  "RMFSL",
  "MSPNHSUS", 
  "UStarCH", 
  "GSPCI")
transform_data <- function(data_raw, transf_codes) {
  trans_data <- data.frame(matrix(nrow = nrow(data_raw), ncol = 0))
  for (i in seq_len(nrow(transf_codes))) {
    var  <- transf_codes$Variable[i]
    code <- as.numeric(transf_codes$Transfer_Code[i])
    x <- data_raw[[var]]
    if (code == 1) {
      trans_data[[var]] <- c(NA, diff(x))
    } else {
      lx <- suppressWarnings(log(x))
      lx[!is.finite(lx)] <- NA
      trans_data[[var]] <- c(NA, diff(lx))
    }
  }
  return(trans_data)
}

inverse_transform <- function(forecast_std, means_vec, sds_vec, transf_codes, last_level_values) {
  result <- forecast_std
  for (i in seq_len(nrow(transf_codes))) {
    var  <- transf_codes$Variable[i]
    code <- as.numeric(transf_codes$Transfer_Code[i])
    # De-standardize
    result[, var] <- forecast_std[, var] * sds_vec[var] + means_vec[var]
    # Inverse transform (cumsum back to levels)
    if (code == 1) {
      # First difference -> cumulative sum starting from last actual level
      result[, var] <- last_level_values[var] + cumsum(result[, var])
    } else {
      # First log-difference -> exp(cumsum(log_diff) + log(last_level))
      result[, var] <- exp(log(last_level_values[var]) + cumsum(result[, var]))
    }
  }
  return(result)
}
n_windows <- 100
var_names <- transf_codes$Variable
n_vars <- length(var_names)
errors_tplus1_FAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus2_FAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus4_FAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)

errors_tplus1_CFAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus2_CFAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus4_CFAVAR <- matrix(NA, nrow = n_windows, ncol = n_vars)

errors_tplus1_RW <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus2_RW <- matrix(NA, nrow = n_windows, ncol = n_vars)
errors_tplus4_RW <- matrix(NA, nrow = n_windows, ncol = n_vars)

n_total <- nrow(data)
start_window <- n_total - n_windows - 4 + 1

for (w in 1:n_windows) {

  tryCatch({
    end_train <- start_window + w - 1
    data_train <- data[1:end_train, ]

    actual_future <- data[(end_train + 1):(end_train + 4), var_names]

    trans_data_train <- transform_data(data_train, transf_codes)
    trans_data_train_clean <- na.omit(trans_data_train)

    #Last observed levels (for inverse transform & RW+drift baseline)
    last_level_values <- as.numeric(data_train[end_train, var_names])
    names(last_level_values) <- var_names
    #Standardize transformed data
    data_s <- scale(trans_data_train_clean, center = TRUE, scale = TRUE)
    means_vec <- attr(data_s, "scaled:center")
    sds_vec <- attr(data_s, "scaled:scale")

    #PCA: all variables (3 PCs)
    pc_all <- prcomp(data_s, center = FALSE, scale. = FALSE, rank. = n_latent_factors)
    C <- pc_all$x
    data_slow <- data_s[, slow_vars]
    pc_slow <- prcomp(data_slow, center = FALSE, scale. = FALSE, rank. = n_latent_factors)
    F_slow <- pc_slow$x

    reg <- lm(C ~ F_slow + data_s[, "INDPRO"])
    F_hat <- C - data.matrix(data_s[, "INDPRO"]) %*% reg$coefficients[n_latent_factors + 1, ]

    data_var <- data.frame(F_hat, "INDPRO" = data_s[, "INDPRO"])
    fit <- VAR(data_var, p = 1, type = "const")

    # --- Loadings to map factors back to observables ---
    reg_loadings <- lm(data_s ~ 0 + F_hat + data_s[, "INDPRO"])
    loadings <- reg_loadings$coefficients
    prediction <- predict(fit, n.ahead = 4)
    fc <- lapply(prediction$fcst, function(m) as.numeric(m[, "fcst"]))
    fc_df <- data.frame(
      PC1 = fc$PC1,
      PC2 = fc$PC2,
      PC3 = fc$PC3,
      INDPRO = fc$INDPRO
    )

    Yhat_favar <- as.matrix(fc_df) %*% loadings
    colnames(Yhat_favar) <- colnames(data_s)

    trans_data_full <- transform_data(data[1:(end_train + 4), ], transf_codes)
    trans_data_full_clean <- na.omit(trans_data_full)

    # Standardize full sample with training means/scales
    data_s_full <- scale(trans_data_full_clean, center = means_vec, scale = sds_vec)

    # Extract actual future standardized path
    n_train <- nrow(data_s)
    cond_path <- matrix(data_s_full[(n_train + 1):(n_train + 4), "INDPRO"], ncol = 1)

    cond_var <- n_latent_factors + 1  # where the conditioning variable is in the VAR (4th column)
    conditional_forecast <- cforecast(fit = fit, cond_path = cond_path, cond_var = cond_var)
    Fhat_cond <- conditional_forecast$forecast

    Yhat_cfavar <- Fhat_cond %*% loadings
    colnames(Yhat_cfavar) <- colnames(data_s)

    Yhat_favar_df <- as.data.frame(Yhat_favar)
    Yhat_cfavar_df <- as.data.frame(Yhat_cfavar)

    forecast_favar_levels <- inverse_transform(
      Yhat_favar_df, means_vec, sds_vec, transf_codes, last_level_values
    )
    forecast_cfavar_levels <- inverse_transform(
      Yhat_cfavar_df, means_vec, sds_vec, transf_codes, last_level_values
    )
    actual_matrix <- as.matrix(actual_future)
    forecast_favar_levels <- forecast_favar_levels[, var_names]
    forecast_cfavar_levels <- forecast_cfavar_levels[, var_names]

    errors_favar <- actual_matrix - as.matrix(forecast_favar_levels)
    errors_cfavar <- actual_matrix - as.matrix(forecast_cfavar_levels)

    errors_tplus1_FAVAR[w, ] <- errors_favar[1, ]
    errors_tplus2_FAVAR[w, ] <- errors_favar[2, ]
    errors_tplus4_FAVAR[w, ] <- errors_favar[4, ]

    errors_tplus1_CFAVAR[w, ] <- errors_cfavar[1, ]
    errors_tplus2_CFAVAR[w, ] <- errors_cfavar[2, ]
    errors_tplus4_CFAVAR[w, ] <- errors_cfavar[4, ]

    horizons <- 1:4

    # Compute per-variable drift from in-sample first differences of levels
    drift_vec <- sapply(var_names, function(v) {
      y <- data_train[[v]]
      diffs <- diff(y)
      mean(diffs, na.rm = TRUE)
    })

    # Build forecast matrix
    rw_fc_levels <- sapply(seq_along(var_names), function(j) {
      last <- last_level_values[j]
      drift <- drift_vec[j]
      # If last is NA, return NAs; else last + h*drift
      if (is.na(last) || is.na(drift)) {
        rep(NA_real_, length(horizons))
      } else {
        last + horizons * drift
      }
    })
    rw_fc_levels <- matrix(rw_fc_levels, nrow = length(horizons), ncol = n_vars,
                           dimnames = list(NULL, var_names), byrow = FALSE)

    errors_rw <- actual_matrix - rw_fc_levels

    errors_tplus1_RW[w, ] <- errors_rw[1, ]
    errors_tplus2_RW[w, ] <- errors_rw[2, ]
    errors_tplus4_RW[w, ] <- errors_rw[4, ]

  }, error = function(e) {
    cat("Error in window", w, ":", conditionMessage(e), "\n")
  })
}
colnames(errors_tplus1_FAVAR) <- var_names
colnames(errors_tplus2_FAVAR) <- var_names
colnames(errors_tplus4_FAVAR) <- var_names

colnames(errors_tplus1_CFAVAR) <- var_names
colnames(errors_tplus2_CFAVAR) <- var_names
colnames(errors_tplus4_CFAVAR) <- var_names

colnames(errors_tplus1_RW) <- var_names  # RW (+ drift)
colnames(errors_tplus2_RW) <- var_names
colnames(errors_tplus4_RW) <- var_names

errors_tplus1_df_FAVAR <- as.data.frame(errors_tplus1_FAVAR)
errors_tplus2_df_FAVAR <- as.data.frame(errors_tplus2_FAVAR)
errors_tplus4_df_FAVAR <- as.data.frame(errors_tplus4_FAVAR)

errors_tplus1_df_CFAVAR <- as.data.frame(errors_tplus1_CFAVAR)
errors_tplus2_df_CFAVAR <- as.data.frame(errors_tplus2_CFAVAR)
errors_tplus4_df_CFAVAR <- as.data.frame(errors_tplus4_CFAVAR)

errors_tplus1_df_RW <- as.data.frame(errors_tplus1_RW)  # RW (+ drift)
errors_tplus2_df_RW <- as.data.frame(errors_tplus2_RW)
errors_tplus4_df_RW <- as.data.frame(errors_tplus4_RW)

mse_tplus1_FAVAR <- colMeans(errors_tplus1_FAVAR^2, na.rm = TRUE)
mse_tplus2_FAVAR <- colMeans(errors_tplus2_FAVAR^2, na.rm = TRUE)
mse_tplus4_FAVAR <- colMeans(errors_tplus4_FAVAR^2, na.rm = TRUE)

mse_tplus1_CFAVAR <- colMeans(errors_tplus1_CFAVAR^2, na.rm = TRUE)
mse_tplus2_CFAVAR <- colMeans(errors_tplus2_CFAVAR^2, na.rm = TRUE)
mse_tplus4_CFAVAR <- colMeans(errors_tplus4_CFAVAR^2, na.rm = TRUE)

mse_tplus1_RW <- colMeans(errors_tplus1_RW^2, na.rm = TRUE)   # RW (+ drift)
mse_tplus2_RW <- colMeans(errors_tplus2_RW^2, na.rm = TRUE)
mse_tplus4_RW <- colMeans(errors_tplus4_RW^2, na.rm = TRUE)

eps <- 1e-12

ratio_results <- data.frame(
  Variable = var_names,

  # Original ratios (FAVAR / CFAVAR)
  Ratio_Tplus1 = mse_tplus1_FAVAR / (mse_tplus1_CFAVAR + eps),
  Ratio_Tplus2 = mse_tplus2_FAVAR / (mse_tplus2_CFAVAR + eps),
  Ratio_Tplus4 = mse_tplus4_FAVAR / (mse_tplus4_CFAVAR + eps),

  # FAVAR vs RW(+drift)
  Ratio_FAVAR_RW_Tplus1 = mse_tplus1_FAVAR / (mse_tplus1_RW + eps),
  Ratio_FAVAR_RW_Tplus2 = mse_tplus2_FAVAR / (mse_tplus2_RW + eps),
  Ratio_FAVAR_RW_Tplus4 = mse_tplus4_FAVAR / (mse_tplus4_RW + eps),

  # CFAVAR vs RW(+drift)
  Ratio_CFAVAR_RW_Tplus1 = mse_tplus1_CFAVAR / (mse_tplus1_RW + eps),
  Ratio_CFAVAR_RW_Tplus2 = mse_tplus2_CFAVAR / (mse_tplus2_RW + eps),
  Ratio_CFAVAR_RW_Tplus4 = mse_tplus4_CFAVAR / (mse_tplus4_RW + eps)
)

cat("MSE Ratio Results (FAVAR/CFAVAR plus FAVAR/RW+drift and CFAVAR/RW+drift):\n")
print(ratio_results)
# Compute proportion of variables where CFAVAR outperforms RW+drift
efficiency_results <- data.frame(
  Step = c("Tplus1", "Tplus2", "Tplus4"),
  Efficiency = c(
    mean(ratio_results$Ratio_CFAVAR_RW_Tplus1 < 1, na.rm = TRUE),
    mean(ratio_results$Ratio_CFAVAR_RW_Tplus2 < 1, na.rm = TRUE),
    mean(ratio_results$Ratio_CFAVAR_RW_Tplus4 < 1, na.rm = TRUE)
  )
)

cat("Overall CFAVAR efficiency (proportion of variables where MSE ratio < 1 compared to a Random Walk + Drift):\n")
print(efficiency_results)

favar_efficiency_results <- data.frame(
  Step = c("Tplus1", "Tplus2", "Tplus4"),
  Efficiency = c(
    mean(ratio_results$Ratio_FAVAR_RW_Tplus1 < 1, na.rm = TRUE),
    mean(ratio_results$Ratio_FAVAR_RW_Tplus2 < 1, na.rm = TRUE),
    mean(ratio_results$Ratio_FAVAR_RW_Tplus4 < 1, na.rm = TRUE)
  )
)

cat("Overall FAVAR efficiency (proportion of variables where MSE ratio < 1 compared to a Random Walk + Drift):\n")
print(favar_efficiency_results)

relative_results <- data.frame(
  Step = c("Tplus1", "Tplus2", "Tplus4"),
  Efficiency = c(
    mean(ratio_results$Ratio_Tplus1 > 1, na.rm = TRUE),
    mean(ratio_results$Ratio_Tplus2 > 1, na.rm = TRUE),
    mean(ratio_results$Ratio_Tplus4 > 1, na.rm = TRUE)
  )
)

cat("Overall FAVAR / CFAVAR efficiency (proportion of variables where MSE ratio > 1):\n")
print(relative_results)