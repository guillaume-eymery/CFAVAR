library(readxl)
library(vars)
library(cforecast)
library(ggplot2)

# ---------- PARAMETERS ----------
FILE_XLSX <- "large_favar_dataset.xlsx"
DATA_SHEET <- "raw"
VAR_DESC_SHEET <- "variable_description"
n_latent_factors <- 3

# ---------- READ DATA ----------
data_raw <- read_excel(FILE_XLSX, sheet = DATA_SHEET)
transf_codes <- read_excel(FILE_XLSX, sheet = VAR_DESC_SHEET)
# ---------- TRANSFORMATION FUNCTIONS ----------
transform_data <- function(data_raw, transf_codes) {
  trans_data <- data.frame(matrix(nrow = nrow(data_raw), ncol = 0))
  for (i in seq_len(nrow(transf_codes))) {
    var  <- transf_codes$Variable[i]
    code <- as.numeric(transf_codes$Transfer_Code[i])
    x <- as.numeric(data_raw[[var]])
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

# ---------- INVERSE TRANSFORMATION ----------
inverse_transform <- function(forecast_std, means_vec, sds_vec, transf_codes, last_level_values) {
  result <- forecast_std
  for (i in seq_len(nrow(transf_codes))) {
    var  <- transf_codes$Variable[i]
    code <- as.numeric(transf_codes$Transfer_Code[i])
    if (!(var %in% colnames(forecast_std))) next
    if (is.na(last_level_values[var])) next

    # De-standardize and invert transformation
    if (code == 1) {
      diffs <- forecast_std[, var] * sds_vec[var] + means_vec[var]
      result[, var] <- last_level_values[var] + cumsum(diffs)
    } else {
      logdiffs <- forecast_std[, var] * sds_vec[var] + means_vec[var]
      result[, var] <- exp(log(last_level_values[var]) + cumsum(logdiffs))
    }
  }
  return(result)
}

# ---------- TRANSFORM DATA ----------
data_transf <- transform_data(data_raw, transf_codes)
data_transf[is.na(data_transf)] <- 0

# ---------- STANDARDIZE ----------
data_scaled <- scale(data_transf, center = TRUE, scale = TRUE)
means_vec <- attr(data_scaled, "scaled:center")
sds_vec   <- attr(data_scaled, "scaled:scale")

# Force consistent names
names(means_vec) <- colnames(data_transf)
names(sds_vec)   <- colnames(data_transf)


data_s <- as.data.frame(data_scaled)

# ---------- DEFINE SLOW VARIABLES ----------
slow_vars <- c(
  "CPIAUCSL","CPILFESL","CUSR0000SEHA","CUUR0000SETA01","CUSR0000SETA02",
  "CUSR0000SAF11","CPIENGSL","CUSR0000SAM2","CHNCPIALLMINMEI","PPIACO","WPU0911",
  "PCU325211325211","WPU101707","PCUOMFGOMFG","PCU325325","WPUSI012011","PCU311311",
  "PCU325412325412","PCU483111483111","PPIIDC","WPU012","PCU482111482111","WPU0561",
  "HOUST","TOTALSL","RETAILIMSA","BUSINV","PCEDG","PCEPI","PCE","PCES","USTRADE",
  "TTLCONS","ALTSALES","AUINSA","UNDCONTSA","CES4300000001","CES4348400001","USFIRE",
  "RMFSL","MSPNHSUS"
)

# ---------- PRINCIPAL COMPONENTS ----------
pc_all  <- prcomp(data_s, center = FALSE, scale. = FALSE, rank. = n_latent_factors)
C       <- pc_all$x

data_slow <- data_s[, slow_vars]
pc_slow   <- prcomp(data_slow, center = FALSE, scale. = FALSE, rank. = n_latent_factors)
F_slow    <- pc_slow$x

# ---------- FACTOR MODEL ----------
reg <- lm(C ~ F_slow + data_s[, "INDPRO"])
F_hat <- C - data.matrix(data_s[, "INDPRO"]) %*% reg$coefficients[n_latent_factors + 1, ]

data_var <- data.frame(F_hat, INDPRO = data_s[, "INDPRO"])
fit <- VAR(data_var, p = 12, type = "const")

reg_loadings <- lm(as.matrix(data_s) ~ 0 + F_hat + data_s[, "INDPRO"])
loadings <- reg_loadings$coefficients

cond_path <- matrix(c(-3.15, -2.5, -1.7, -1.7, -2.69, -0.91), ncol = 1)
cond_var <- n_latent_factors + 1  # 4th variable in VAR

conditional_forecast <- cforecast(fit = fit, cond_path = cond_path, cond_var = cond_var)
Fhat <- conditional_forecast$forecast
phat <- conditional_forecast$mse

# ---------- MAP TO OBSERVABLE VARIABLES ----------
Lambda <- t(loadings)
mu <- rep(0, nrow(Lambda))
var_names <- colnames(data_s)
Psi <- 0

Yhat <- Fhat %*% t(Lambda) + mu
colnames(Yhat) <- var_names

# ---------- CONFIDENCE INTERVALS ----------
H <- dim(phat)[3]
p <- nrow(Lambda)
SigY_list <- vector("list", H)
se_mat <- matrix(NA, H, p)

for (h in 1:H) {
  Ph <- phat[,,h]
  SigY <- Lambda %*% Ph %*% t(Lambda) + Psi
  SigY_list[[h]] <- SigY
  se_mat[h, ] <- sqrt(diag(SigY))
}
colnames(se_mat) <- colnames(Yhat)
rownames(se_mat) <- paste0("h", 1:H)

z <- qnorm(0.975)

lower <- Yhat - z * se_mat
upper <- Yhat + z * se_mat

# ---------- BACK TO LEVELS ----------
last_level_values <- as.numeric(tail(data_raw, 1))
names(last_level_values) <- colnames(data_raw)
Yhat_df <- as.data.frame(Yhat)
forecast_levels <- inverse_transform(Yhat_df, means_vec, sds_vec, transf_codes, last_level_values)
forecast_levels_lower <- inverse_transform(as.data.frame(lower), means_vec, sds_vec, transf_codes, last_level_values)
forecast_levels_upper <- inverse_transform(as.data.frame(upper), means_vec, sds_vec, transf_codes, last_level_values)
conditional_path <- forecast_levels$INDPRO


ford_sales_units <- forecast_levels$TOTALSA * 1e5 * 0.103
ford_sales_lower <- forecast_levels_lower$TOTALSA * 1e5 * 0.103
ford_sales_upper <- forecast_levels_upper$TOTALSA * 1e5 * 0.103

ford_sales_units1 <- forecast_levels$FORD1
ford_sales_lower1 <- forecast_levels_lower$FORD1
ford_sales_upper1 <- forecast_levels_upper$FORD1

# ---------- FORD SALES VISUALIZATION & ENSEMBLE FORECASTING ----------

library(ggplot2)
library(gridExtra)
library(dplyr)
library(tidyr)

# Create forecast dataframe
h_steps <- length(ford_sales_units)
forecast_df <- data.frame(
  horizon = 1:h_steps,
  forecast_method1 = ford_sales_units,
  lower_method1 = ford_sales_lower,
  upper_method1 = ford_sales_upper,
  forecast_method2 = ford_sales_units1,
  lower_method2 = ford_sales_lower1,
  upper_method2 = ford_sales_upper1
)

# ---------- PLOT 1: Individual Methods with CI ----------
p1 <- ggplot(forecast_df, aes(x = horizon)) +
  geom_ribbon(aes(ymin = lower_method1, ymax = upper_method1, fill = "Method 1 (95% CI)"), alpha = 0.25) +
  geom_line(aes(y = forecast_method1, color = "Method 1 Forecast"), size = 1.2) +
  geom_point(aes(y = forecast_method1, color = "Method 1 Forecast"), size = 2.5) +
  
  geom_ribbon(aes(ymin = lower_method2, ymax = upper_method2, fill = "Method 2 (95% CI)"), alpha = 0.25) +
  geom_line(aes(y = forecast_method2, color = "Method 2 Forecast"), size = 1.2, linetype = "dashed") +
  geom_point(aes(y = forecast_method2, color = "Method 2 Forecast"), size = 2.5, shape = 2) +
  
  scale_fill_manual(values = c("Method 1 (95% CI)" = "#2E86AB", "Method 2 (95% CI)" = "#A23B72")) +
  scale_color_manual(values = c("Method 1 Forecast" = "#2E86AB", "Method 2 Forecast" = "#A23B72")) +
  labs(title = "Ford Sales Forecasts: Individual Methods",
       subtitle = "6-step ahead forecasts with 95% confidence intervals",
       x = "Forecast Horizon (months)", y = "Sales Units",
       fill = "", color = "") +
  theme_minimal() +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 14))
ggsave("p1_ford_forecast.png", plot = p1, width = 8, height = 4, dpi = 300)

print(p1)
# ---------- RANDOM WALK WITH DRIFT FORECAST ----------

# Extract the Ford sales time series
ford_ts <- data_raw$TOTALSA * 0.103 * 1e5


# Calculate mean and sd
rwd_mean <- mean(ford_ts, na.rm = TRUE)
rwd_sd <- sd(ford_ts, na.rm = TRUE)

# Calculate drift (average change from one period to the next)
drift <- mean(diff(ford_ts), na.rm = TRUE)

# Last observation
last_obs <- ford_sales_units[1]

# Random walk with drift forecast
h_steps <- length(ford_sales_units - 1)
n_sims <- 300  # Number of simulations for confidence intervals

set.seed(42)
rwd_sims <- matrix(NA, nrow = n_sims, ncol = h_steps)

for (i in 1:n_sims) {
  path <- last_obs
  for (h in 1:h_steps) {
    # Random walk: previous value + drift + random noise
    path <- c(path, tail(path, 1) + drift + rnorm(1, 0, rwd_sd))
  }
  rwd_sims[i, ] <- tail(path, h_steps)
}

# Extract forecast and confidence intervals
rwd_forecast <- colMeans(rwd_sims)
rwd_lower <- apply(rwd_sims, 2, quantile, probs = 0.025)
rwd_upper <- apply(rwd_sims, 2, quantile, probs = 0.975)

# ---------- UPDATE FORECAST DATAFRAME ----------

forecast_df <- data.frame(
  horizon = 1:h_steps,
  forecast_method1 = ford_sales_units,
  lower_method1 = ford_sales_lower,
  upper_method1 = ford_sales_upper,
  forecast_method2 = ford_sales_units1,
  lower_method2 = ford_sales_lower1,
  upper_method2 = ford_sales_upper1,
  forecast_rwd = rwd_forecast,
  lower_rwd = rwd_lower,
  upper_rwd = rwd_upper
)

# ---------- PLOT: Method 1 vs Random Walk with Drift ----------

p_comparison <- ggplot(forecast_df, aes(x = horizon)) +
  # Method 1
  geom_ribbon(aes(ymin = lower_method1, ymax = upper_method1, fill = "Method 1 (95% CI)"), alpha = 0.25) +
  geom_line(aes(y = forecast_method1, color = "Method 1 Forecast"), size = 1.2) +
  geom_point(aes(y = forecast_method1, color = "Method 1 Forecast"), size = 2.5) +
  
  # Random Walk with Drift
  geom_ribbon(aes(ymin = lower_rwd, ymax = upper_rwd, fill = "RWD (95% CI)"), alpha = 0.25) +
  geom_line(aes(y = forecast_rwd, color = "Random Walk + Drift"), size = 1.2, linetype = "dashed") +
  geom_point(aes(y = forecast_rwd, color = "Random Walk + Drift"), size = 2.5, shape = 3) +
  
  scale_fill_manual(values = c("Method 1 (95% CI)" = "#2E86AB", "RWD (95% CI)" = "#F18F01")) +
  scale_color_manual(values = c("Method 1 Forecast" = "#2E86AB", "Random Walk + Drift" = "#F18F01")) +
  labs(title = "Ford Sales Forecasts: Method 1 vs Random Walk with Drift",
       subtitle = "6-step ahead forecasts with 95% confidence intervals",
       x = "Forecast Horizon (months)", y = "Sales Units",
       fill = "", color = "") +
  theme_minimal() +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 14))

ggsave("p_comparison_method1_vs_rwd.png", plot = p_comparison, width = 8, height = 4, dpi = 300)
print(p_comparison)

business_inventory <- forecast_levels$BUSINV * (17315/2671789)
business_inventory_lower <- forecast_levels_lower$BUSINV * (17315/2671789)
business_inventory_upper <- forecast_levels_upper$BUSINV * (17315/2671789)
ford_inventory <- forecast_levels$FORDINV
ford_inventory_lower <- forecast_levels_lower$FORDINV
ford_inventory_upper <- forecast_levels_upper$FORDINV
ford_inventory
business_inventory
# ---------- CONDITIONAL PATH PLOT FOR BUSINV ----------
forecast_df1 <- data.frame(
  horizon = 1:h_steps,
  forecast_method1 = business_inventory,
  lower_method1 = business_inventory_lower,
  upper_method1 = business_inventory_upper,
  forecast_method2 = ford_inventory,
  lower_method2 = ford_inventory_lower,
  upper_method2 = ford_inventory_upper
)

p3 <- ggplot(forecast_df1, aes(x = horizon)) +
  # ribbons
  geom_ribbon(aes(ymin = lower_method1, ymax = upper_method1,
                  fill = "S. BUSINV (95% CI)"), alpha = 0.25) +
  geom_ribbon(aes(ymin = lower_method2, ymax = upper_method2,
                  fill = "FORDINV (95% CI)"), alpha = 0.25) +

  # lines/points
  geom_line(aes(y = forecast_method1, color = "S. BUSINV Forecast"), size = 1.2) +
  geom_point(aes(y = forecast_method1, color = "S. BUSINV Forecast"), size = 2.5) +
  geom_line(aes(y = forecast_method2, color = "FORDINV Forecast"), size = 1.2, linetype = "dashed") +
  geom_point(aes(y = forecast_method2, color = "FORDINV Forecast"), size = 2.5, shape = 2) +

  # scales (names MUST match the strings used above)
  scale_fill_manual(
    values = c("S. BUSINV (95% CI)" = "#2E86AB",
               "FORDINV (95% CI)"   = "#A23B72"),
    breaks = c("S. BUSINV (95% CI)", "FORDINV (95% CI)")
  ) +
  scale_color_manual(
    values = c("S. BUSINV Forecast" = "#2E86AB",
               "FORDINV Forecast"   = "#A23B72"),
    breaks = c("S. BUSINV Forecast", "FORDINV Forecast")
  ) +

  labs(title = "Ford Inventories Forecasts",
       subtitle = "6-step ahead forecasts with 95% confidence intervals",
       x = "Forecast Horizon (months)", y = "Millions of Dollars",
       fill = "", color = "") +
  theme_minimal() +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14))
ggsave("p3_ford_forecast.png", plot = p3, width = 8, height = 4, dpi = 300)

print(p3)
