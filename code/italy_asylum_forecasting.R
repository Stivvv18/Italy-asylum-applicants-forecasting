rm(list = ls())

library(TSA)
library(tseries)
library(lmtest)
library(forecast)
library(FitAR)

setwd("D:/Study/RMIT/Semester 3/Times Series Analysis/Assignment3")
set.seed(4112025)
options(warn = -1)

#=====================================================================
### I Loading and inspecting the data ###
#=====================================================================

raw <- read.csv("asylum.csv",
                header = TRUE, stringsAsFactors = FALSE)
head(raw)
dim(raw)

# Keep only TIME_PERIOD (YYYY-MM) and OBS_VALUE columns and rename them appropriately
df <- raw[, c("TIME_PERIOD", "OBS_VALUE")]
colnames(df) <- c("month", "applicants")
df <- df[order(df$month), ]
head(df)
tail(df)

# Check for missing values and contiguous months
cat("Missing values:", sum(is.na(df$applicants)), "\n")
cat("First / last month:", df$month[1], "/", df$month[nrow(df)], "\n")
cat("Total number of months:", nrow(df), "\n")

# Creating a time series object and checking if it was made correctly
applicants_ts <- ts(df$applicants, start = c(2008, 1), frequency = 12)
class(applicants_ts)
applicants_ts
length(applicants_ts)

#---------------------------------------------------------------------
## Descriptive  Analysis and Plots ##
#---------------------------------------------------------------------

summary(applicants_ts)
cat("Standard deviation:", round(sd(applicants_ts), 2), "\n")
cat("Coefficient of variation:", round(sd(applicants_ts)/mean(applicants_ts), 4), "\n")

imin <- which.min(applicants_ts); imax <- which.max(applicants_ts)
cat("Minimum:", applicants_ts[imin], "on", df$month[imin], "\n")
cat("Maximum:", applicants_ts[imax], "on", df$month[imax], "\n")

# Time series plot
plot(applicants_ts, type = "o", ylab = "Monthly asylum applicants (persons)",
     xlab = "Year", main = "Monthly asylum applicants in Italy, 2008-01 to 2026-02")

# Time series plot with month-letter labels
plot(applicants_ts, type = "l",
     ylab = "Monthly asylum applicants (persons)", xlab = "Year",
     main = "Time series plot of asylum applicants with month labels")
points(y = applicants_ts, x = time(applicants_ts), pch = as.vector(season(applicants_ts)))

# Zooming in to inspect seasonality better
plot(window(applicants_ts, start = c(2021, 1), end = c(2025, 12)),
     type = "l",
     ylab = "Monthly asylum applicants (persons)",
     xlab = "Year",
     main = "Monthly asylum applicants in Italy, 2021–2025")

points(y = window(applicants_ts, start = c(2021, 1), end = c(2025, 12)),
       x = time(window(applicants_ts, start = c(2021, 1), end = c(2025, 12))),
       pch = as.vector(season(window(applicants_ts, start = c(2021, 1), end = c(2025, 12)))))

# Histogram of the series
hist(applicants_ts, xlab = "Monthly applicants", main = "Histogram of monthly asylum applicants")

# Lag-1 scatter
y  <- applicants_ts
x1 <- zlag(applicants_ts)
idx1 <- 2:length(x1)
r1 <- cor(y[idx1], x1[idx1])
cat("Lag-1 correlation:", round(r1, 4), "\n")

plot(y = y[idx1], x = x1[idx1], xlab = "Previous month applicants",
     ylab = "Current month applicants", main = "Lag-1 scatter of asylum applicants")
abline(lm(y[idx1] ~ x1[idx1]), col = "red", lty = 2)

# Lag-12 scatter (annual seasonal lag)
x12 <- zlag(applicants_ts, 12)
idx12 <- 13:length(x12)
r12 <- cor(y[idx12], x12[idx12])
cat("Lag-12 correlation:", round(r12, 4), "\n")

plot(y = y[idx12], x = x12[idx12], xlab = "Same month one year earlier",
     ylab = "Current month applicants", main = "Lag-12 scatter of asylum applicants")
abline(lm(y[idx12] ~ x12[idx12]), col = "red", lty = 2)

# ACF and PACF of the raw series
par(mfrow = c(1, 2))
acf(applicants_ts,  lag.max = 60, main = "ACF of raw series")
pacf(applicants_ts, lag.max = 60, main = "PACF of raw series")
par(mfrow = c(1, 1))

# Boxplot by calendar month (visual check for seasonality)
month_factor <- factor(format(as.Date(paste0(df$month, "-01")), "%b"),
                       levels = month.abb)
boxplot(as.numeric(applicants_ts) ~ month_factor,
        xlab = "Month", ylab = "Monthly applicants",
        main = "Boxplot of asylum applicants by calendar month")

# Normal Q-Q plot
qqnorm(applicants_ts, main = "Normal Q-Q plot of raw asylum series")
qqline(applicants_ts, col = "red", lwd = 2, lty = 2)

shapiro.test(as.numeric(applicants_ts))

# Unit-Root Test
adf.test(applicants_ts, alternative = c("stationary"))

# PP Test
pp.test(applicants_ts)

#=====================================================================
### II Differencing and Box-Cox transformation ###
#=====================================================================

# Function which colors seasonal lags in ACF and PACF in red for easier interpretation of the plots
seasonal_acf_pacf <- function(x, lag.max = 100, period = 12,
                              ci.type = "ma",
                              main_acf  = "ACF with seasonal lags highlighted",
                              main_pacf = "PACF with seasonal lags highlighted"){
  
  # Compute (but don't plot) ACF and PACF objects
  acf_obj  <- acf(x,  lag.max = lag.max, plot = FALSE)
  pacf_obj <- pacf(x, lag.max = lag.max, plot = FALSE)
  
  # Frequency of the series; if x has frequency 1, acf() uses lag = integer
  fr <- frequency(x)
  acf_lags  <- as.numeric(acf_obj$lag)  * fr   # convert back to integer lag index
  pacf_lags <- as.numeric(pacf_obj$lag) * fr
  
  acf_vals  <- as.numeric(acf_obj$acf)
  pacf_vals <- as.numeric(pacf_obj$acf)
  
  # 95% white-noise bounds
  n <- acf_obj$n.used
  ci_bound <- qnorm(0.975) / sqrt(n)
  
  # Identify seasonal lags
  seasonal_lags <- seq(period, lag.max, by = period)
  
  par(mfrow = c(1, 2))
  
  ## --- ACF ---
  plot(acf_lags, acf_vals, type = "h",
       xlab = "Lag", ylab = "ACF",
       ylim = range(c(acf_vals, -ci_bound, ci_bound)) * 1.1,
       main = main_acf)
  abline(h = 0)
  abline(h = c(ci_bound, -ci_bound), col = "blue", lty = 2)
  # Overlay seasonal lags in red
  is_seasonal_acf <- acf_lags %in% seasonal_lags
  segments(acf_lags[is_seasonal_acf], 0,
           acf_lags[is_seasonal_acf], acf_vals[is_seasonal_acf],
           col = "red", lwd = 2)
  
  ## --- PACF ---
  plot(pacf_lags, pacf_vals, type = "h",
       xlab = "Lag", ylab = "Partial ACF",
       ylim = range(c(pacf_vals, -ci_bound, ci_bound)) * 1.1,
       main = main_pacf)
  abline(h = 0)
  abline(h = c(ci_bound, -ci_bound), col = "blue", lty = 2)
  is_seasonal_pacf <- pacf_lags %in% seasonal_lags
  segments(pacf_lags[is_seasonal_pacf], 0,
           pacf_lags[is_seasonal_pacf], pacf_vals[is_seasonal_pacf],
           col = "red", lwd = 2)
  
  par(mfrow = c(1, 1))
  
  # Return a small table of the seasonal-lag values for reporting
  out <- data.frame(
    lag = seasonal_lags,
    acf  = acf_vals[match(seasonal_lags, acf_lags)],
    pacf = pacf_vals[match(seasonal_lags, pacf_lags)]
  )
  out$acf_significant  <- abs(out$acf)  > ci_bound
  out$pacf_significant <- abs(out$pacf) > ci_bound
  invisible(out)
}

#---------------------------------------------------------------------
## 1. Box-Cox
#---------------------------------------------------------------------
BC <- BoxCox.ar(as.vector(applicants_ts))
title(main = "Box-Cox log-likelihood for the series")
BC$ci

lambda <- BC$lambda[which(max(BC$loglike) == BC$loglike)]
lambda

# Applying the transformation and plotting the new time series
trans_applicants_ts <- sqrt(applicants_ts)
plot(trans_applicants_ts, type = "o",
     ylab = "Square-root transformed number of applicants",
     xlab = "Year",
     main = "Time series plot of square-root transformed series")

#---------------------------------------------------------------------
## 2. First difference
#---------------------------------------------------------------------

# 2.1. First difference + square-root transform
diff1_trans_ts <- diff(trans_applicants_ts, differences = 1)
plot(diff1_trans_ts, type = "o", ylab = "Number of applicants",
     xlab = "Year", main = "Time series plot of first difference and square-root transformed series")
abline(h = 0, col = "gray60", lty = 2)

# Unit-Root and PP Test
adf.test(diff1_trans_ts, alternative = c("stationary"))
pp.test(diff1_trans_ts)

# ACF and PACF of the first difference + square-root
seasonal_acf_pacf(diff1_trans_ts,
                  main_acf  = "ACF of first diff + square-root",
                  main_pacf = "PACF of first diff + square-root")

# 2.2. Just First difference
diff1_ts <- diff(applicants_ts, differences = 1)
plot(diff1_ts, type = "o", ylab = "Number of applicants",
     xlab = "Year", main = "Time series plot of first difference of the series")
abline(h = 0, col = "gray60", lty = 2)

# Unit-Root and PP Test
adf.test(diff1_ts, alternative = c("stationary"))
pp.test(diff1_ts)

# ACF and PACF of the first difference series
seasonal_acf_pacf(diff1_ts,
                  main_acf  = "ACF of first difference",
                  main_pacf = "PACF of first difference")

#---------------------------------------------------------------------
## 3. Seasonal differencing
#---------------------------------------------------------------------

# 3.1. seasonal difference + sqrt transform
diff12_trans_ts <- diff(trans_applicants_ts, lag = 12, differences = 1)

plot(diff12_trans_ts, type = "o", ylab = "(1 - B^12) sqrt(applicants)", xlab = "Year",
     main = "Seasonal-difference (lag 12) of sqrt series")
abline(h = 0, col = "gray60", lty = 2)

seasonal_acf_pacf(diff12_trans_ts,
                  main_acf  = "ACF of seasonal diff + sqrt",
                  main_pacf = "PACF of seasonal diff + sqrt")

adf.test(diff12_trans_ts, alternative = "stationary")
pp.test(diff12_trans_ts)
# kpss.test(diff12_trans_ts)

# 3.2. seasonal difference + first difference + sqrt transform
diff_12_1_trans_ts <- diff(diff(trans_applicants_ts, lag = 12), differences = 1)

plot(diff_12_1_trans_ts, type = "o",
     ylab = "(1 - B)(1 - B^12) sqrt(applicants)", xlab = "Year",
     main = "Seasonal + first difference of sqrt series.")
abline(h = 0, col = "gray60", lty = 2)

seasonal_acf_pacf(diff_12_1_trans_ts,
                  main_acf  = "ACF of seasonal + first diff + sqrt",
                  main_pacf = "PACF of seasonal + first diff + sqrt")

adf.test(diff_12_1_trans_ts, alternative = "stationary")
pp.test(diff_12_1_trans_ts)
kpss.test(diff_12_1_trans_ts)

# 3.3. seasonal difference + second difference + sqrt transform
diff_12_2_trans_ts <- diff(diff(trans_applicants_ts, lag = 12), differences = 2)

plot(diff_12_2_trans_ts, type = "o",
     ylab = "(1 - B)(1 - B^12) sqrt(applicants)", xlab = "Year",
     main = "Seasonal + second difference of sqrt series.")
abline(h = 0, col = "gray60", lty = 2)

seasonal_acf_pacf(diff_12_2_trans_ts,
                  main_acf  = "ACF of seasonal + second diff + sqrt",
                  main_pacf = "PACF of seasonal + second diff + sqrt")

adf.test(diff_12_2_trans_ts, alternative = "stationary")
pp.test(diff_12_2_trans_ts)
kpss.test(diff_12_2_trans_ts)

#=====================================================================
# IV Model Specification via residual analysis
#=====================================================================
# Function which fits a SARIMA model and produce the residual diagnostics      
# block (time plot + ACF/PACF with seasonal lags highlighted + ADF    
# test on the residuals) 

fit_sarima_diag <- function(x,
                            order,
                            seasonal,
                            period   = 12,
                            lag.max  = 100) {
  
  # 1. Fit the model with Arima() to match the rest of your script
  fit <- Arima(x,
               order    = order,
               seasonal = list(order = seasonal, period = period))
  
  # 2. Build a label of the form "SARIMA(p,d,q)x(P,D,Q)_s" for titles
  label <- sprintf("SARIMA(%d,%d,%d)x(%d,%d,%d)_%d",
                   order[1],    order[2],    order[3],
                   seasonal[1], seasonal[2], seasonal[3],
                   period)
  
  # 3. Standardised residuals
  res <- rstandard(fit)
  
  # 4. Time plot of residuals
  plot(res, xlab = "Time", ylab = "Residuals",
       main = paste0("Residuals of ", label, " model."))
  abline(h = 0, col = "gray60", lty = 2)
  
  # 5. ACF and PACF with seasonal lags highlighted in red
  seasonal_acf_pacf(res,
                    lag.max   = lag.max,
                    period    = period,
                    main_acf  = paste0("ACF of residuals, ",  label),
                    main_pacf = paste0("PACF of residuals, ", label))
  
  # 6. ADF test on the residuals to check stationarity
  cat("\n--- ADF test on residuals of", label, "---\n")
  print(adf.test(res, alternative = "stationary"))
  
  invisible(fit)
}

#---------------------------------------------------------------------
# 4.1. SARIMA(0,0,0)x(0,1,0)_12
#---------------------------------------------------------------------
# This shows what is left after removing the seasonal component.

m1.asy <- fit_sarima_diag(trans_applicants_ts, order = c(0,0,0), seasonal = c(0,1,0))

#---------------------------------------------------------------------
# 4.2. SARIMA(0,0,0)x(0,1,1)_12
#---------------------------------------------------------------------
# We add Q=1 since there is a pattern in ACF
m2.asy <- fit_sarima_diag(trans_applicants_ts, order = c(0,0,0), seasonal = c(0,1,1))

#---------------------------------------------------------------------
# 4.3. SARIMA(0,1,0)x(0,1,0)_12
#---------------------------------------------------------------------
# Since adding Q=1 didn't change much we move on to stationary components
# We remove Q=1, and just keep D=1 and d=1

m3.asy <- fit_sarima_diag(trans_applicants_ts, order = c(0,1,0), seasonal = c(0,1,0))

#---------------------------------------------------------------------
# 4.4. SARIMA(0,1,0)x(0,1,1)_12 
#---------------------------------------------------------------------
# There were significant seasonal lags so we go one step back and 
# add again Q=1

m4.asy <- fit_sarima_diag(trans_applicants_ts, order = c(0,1,0), seasonal = c(0,1,1))

#---------------------------------------------------------------------
# 4.5. SARIMA(1,1,1)x(0,1,1)_12
#---------------------------------------------------------------------
# First lag in both ACF and PACF were significant, so we add p=1 and q=1

m5.asy <- fit_sarima_diag(trans_applicants_ts, order = c(1,1,1), seasonal = c(0,1,1))

#---------------------------------------------------------------------
# EACF on the residuals of m4                                 
#---------------------------------------------------------------------
cat("\n--- EACF of residuals of SARIMA(0,1,0)x(0,1,1)_12 ---\n")
eacf(res.m4, ar.max = 10, ma.max = 10)

# Models found: SARIMA(0,1,1)x(0,1,1)_12, SARIMA(0,1,2)x(0,1,1)_12
#               SARIMA(1,1,0)x(0,1,1)_12

#---------------------------------------------------------------------
# BIC subset table on the residuals of m3 and m4                     
#---------------------------------------------------------------------
res.m3 <- rstandard(m3.asy)
bic_subset_m3 <- armasubsets(y         = res.m3,
                             nar       = 6,
                             nma       = 6,
                             y.name    = "resm3",
                             ar.method = "ols")
plot(bic_subset_m3)
title(main = "BIC table for residuals of SARIMA(0,1,0)x(0,1,0)_12.",
      line = 6)

res.m4 <- rstandard(m4.asy)
bic_subset_m4 <- armasubsets(y         = res.m4,
                             nar       = 6,
                             nma       = 6,
                             y.name    = "resm3",
                             ar.method = "ols")
plot(bic_subset_m4)
title(main = "BIC table for residuals of SARIMA(0,1,0)x(0,1,1)_12.",
      line = 6)

# Models found: SARIMA(0,1,6)x(0,1,1)_12, SARIMA(1,1,0)x(0,1,1)_12, 
#               SARIMA(2,1,0)x(0,1,1)_12

#---------------------------------------------------------------------
# Full list of SARIMA models:
# SARIMA(1,1,1)x(0,1,1)_12 (m5)
# SARIMA(0,1,1)x(0,1,1)_12
# SARIMA(0,1,2)x(0,1,1)_12
# SARIMA(1,1,0)x(0,1,1)_12
# SARIMA(2,1,0)x(0,1,1)_12
# SARIMA(0,1,6)x(0,1,1)_12
#---------------------------------------------------------------------

#=====================================================================
# V Model fitting, diagnostics and comparison         
#=====================================================================

# 5.1. Fit one model with CSS and ML 
fit_one <- function(x, order, seasonal, period = 12) {
  
  label <- sprintf("SARIMA(%d,%d,%d)x(%d,%d,%d)_%d",
                   order[1],    order[2],    order[3],
                   seasonal[1], seasonal[2], seasonal[3],
                   period)
  cat("\n##############################################\n")
  cat("# Fitting", label, "\n")
  cat("##############################################\n")
  
  # CSS first (least squares estimates)
  fit_css <- Arima(x, order = order,
                   seasonal = list(order = seasonal, period = period),
                   method = "CSS")
  cat("\n--- CSS estimates ---\n")
  print(coeftest(fit_css))
  
  # Then ML (default; used as the working fit for diagnostics)
  fit_ml <- Arima(x, order = order,
                  seasonal = list(order = seasonal, period = period),
                  method = "ML")
  cat("\n--- ML estimates ---\n")
  print(coeftest(fit_ml))
  
  invisible(fit_ml)
}

# 5.2. Diagnostics on a fitted model 
diagnose_one <- function(fit, label, gof_lag = 36) {
  
  res <- rstandard(fit)
  
  # Four-panel residual plot
  par(mfrow = c(2, 2))
  
  # Residuals over time
  plot(res, type = "o", pch = 20, cex = 0.6,
       xlab = "Time",
       ylab = "Standardised residuals",
       main = paste0("Std residuals, ", label))
  
  abline(h = 0, col = "gray60", lty = 2)
  
  # Histogram
  hist(res,
       xlab = "Standardised residuals",
       main = paste0("Histogram of residuals, ", label))
  
  # QQ plot
  qqnorm(res,
         main = paste0("Q-Q plot of residuals, ", label))
  
  qqline(res,
         col = "red",
         lwd = 1,
         lty = 2)
  
  # Residual ACF
  acf(as.numeric(na.omit(res)),
      lag.max = 36,
      main = paste0("ACF of residuals, ", label))
  
  par(mfrow = c(1, 1))
  
  # Shapiro test
  cat("\n--- Shapiro-Wilk on residuals of", label, "---\n")
  print(shapiro.test(as.numeric(res)))
  
  # ADF test
  cat("\n--- ADF test on residuals of", label, "---\n")
  print(adf.test(as.numeric(res),
                 alternative = "stationary"))
  
  # Ljung-Box plot
  k <- 0
  
  LBQPlot(res,
          lag.max = gof_lag,
          StartLag = k + 1,
          k = k,
          SquaredQ = FALSE)
}
m_011 <- Arima(
  trans_applicants_ts,
  order = c(0,1,1),
  seasonal = c(0,1,1)
)


diagnose_one(
  m_011,
  "SARIMA(0,1,1)x(0,1,1)_12"
)
checkresiduals(m_011)

# 5.3. Build a comparison table across all fitted models

# model_list is a named list of fitted Arima objects, e.g.            
#   list("SARIMA(1,1,1)x(0,1,1)_12" = m1, ...)                        

compare_models <- function(model_list) {
  
  rows <- lapply(names(model_list), function(nm) {
    fit <- model_list[[nm]]
    acc <- accuracy(fit)
    data.frame(
      model         = nm,
      AIC           = round(AIC(fit),     2),
      BIC           = round(BIC(fit),     2),
      logLik        = round(as.numeric(logLik(fit)), 2),
      sigma2        = round(fit$sigma2,   4),
      ME            = round(acc[1, "ME"],   4),
      RMSE          = round(acc[1, "RMSE"], 4),
      MAE           = round(acc[1, "MAE"],  4),
      MPE           = round(acc[1, "MPE"],  4),
      MAPE          = round(acc[1, "MAPE"], 4),
      MASE          = round(acc[1, "MASE"], 4),
      ACF1          = round(acc[1, "ACF1"], 4),
      row.names     = NULL,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}


#---------------------------------------------------------------------
# 5.4. Apply to the six candidate models                                    
#---------------------------------------------------------------------

# 5.4.1 Fit each candidate (CSS + ML printed inside fit_one)
m_111 <- fit_one(trans_applicants_ts, order = c(1, 1, 1), seasonal = c(0, 1, 1))
m_011 <- fit_one(trans_applicants_ts, order = c(0, 1, 1), seasonal = c(0, 1, 1))
m_012 <- fit_one(trans_applicants_ts, order = c(0, 1, 2), seasonal = c(0, 1, 1))
m_110 <- fit_one(trans_applicants_ts, order = c(1, 1, 0), seasonal = c(0, 1, 1))
m_210 <- fit_one(trans_applicants_ts, order = c(2, 1, 0), seasonal = c(0, 1, 1))
m_016 <- fit_one(trans_applicants_ts, order = c(0, 1, 6), seasonal = c(0, 1, 1))

# 5.4.2 Residual diagnostics for each candidate
diagnose_one(m_111, "SARIMA(1,1,1)x(0,1,1)_12")
diagnose_one(m_011, "SARIMA(0,1,1)x(0,1,1)_12")
diagnose_one(m_012, "SARIMA(0,1,2)x(0,1,1)_12")
diagnose_one(m_110, "SARIMA(1,1,0)x(0,1,1)_12")
diagnose_one(m_210, "SARIMA(2,1,0)x(0,1,1)_12")
diagnose_one(m_016, "SARIMA(0,1,6)x(0,1,1)_12")

# 5.4.3 Comparison table
candidate_models <- list(
  "SARIMA(1,1,1)x(0,1,1)_12" = m_111,
  "SARIMA(0,1,1)x(0,1,1)_12" = m_011,
  "SARIMA(0,1,2)x(0,1,1)_12" = m_012,
  "SARIMA(1,1,0)x(0,1,1)_12" = m_110,
  "SARIMA(2,1,0)x(0,1,1)_12" = m_210,
  "SARIMA(0,1,6)x(0,1,1)_12" = m_016
)

results_table <- compare_models(candidate_models)
print(results_table, row.names = FALSE)

# 5.4.4. Best model per metric 
cat("\n--- Best model per metric ---\n")
cat("Best by AIC    :", results_table$model[which.min(results_table$AIC)],          "\n")
cat("Best by BIC    :", results_table$model[which.min(results_table$BIC)],          "\n")
cat("Best by logLik :", results_table$model[which.max(results_table$logLik)],       "\n") 
cat("Best by sigma2 :", results_table$model[which.min(results_table$sigma2)],       "\n")
cat("Best by RMSE   :", results_table$model[which.min(results_table$RMSE)],         "\n")
cat("Best by MAE    :", results_table$model[which.min(results_table$MAE)],          "\n")
cat("Best by MAPE   :", results_table$model[which.min(results_table$MAPE)],         "\n")
cat("Best by MASE   :", results_table$model[which.min(results_table$MASE)],         "\n")
cat("Best by |ME|   :", results_table$model[which.min(abs(results_table$ME))],      "\n")
cat("Best by |MPE|  :", results_table$model[which.min(abs(results_table$MPE))],     "\n")
cat("Best by |ACF1| :", results_table$model[which.min(abs(results_table$ACF1))],    "\n")


#=====================================================================
# VI Overfitting the two best models         
#=====================================================================
m_111 <- fit_one(trans_applicants_ts, order = c(1, 1, 1), seasonal = c(0, 1, 1))
m_012 <- fit_one(trans_applicants_ts, order = c(0, 1, 2), seasonal = c(0, 1, 1))
m_210 <- fit_one(trans_applicants_ts, order = c(2, 1, 0), seasonal = c(0, 1, 1))


#======================================================
# Final Forecasting using SARIMA (0,1,1)(0,1,1)[12]
#=======================================================

# 10 - months forecast
forecast_10 <- forecast(m_011, h = 10)

# Display forecasts
forecast_10

# Convert back to original scale
forecast_original <- forecast_10

forecast_original$mean <- forecast_10$mean^2
forecast_original$lower <- forecast_10$lower^2
forecast_original$upper <- forecast_10$upper^2

# Forecast plot
plot(applicants_ts,
     xlim = c(2008, 2027),
     ylim = c(0, max(forecast_original$upper)),
     main = "10-Month Forecast of Monthly Asylum Applicants in Italy",
     xlab = "Year",
     ylab = "Number of asylum applicants",
     col = "black",
     lwd = 2)

# Forecast mean
lines(forecast_original$mean,
      col = "blue",
      lwd = 2)

# 95% prediction intervals
lines(forecast_original$lower[,2],
      col = "red",
      lty = 2,
      lwd = 2)

lines(forecast_original$upper[,2],
      col = "red",
      lty = 2,
      lwd = 2)

legend("topleft",
       legend = c("Observed", "Forecast", "95% Interval"),
       col = c("black","blue","red"),
       lty = c(1,1,2),
       lwd = 2)

# Forecast Months
forecast_months <- seq(as.Date("2026-03-01"),
                       by = "month",
                       length.out = 10)

# Forecast table
forecast_table <- data.frame(
  Month = format(forecast_months, "%b-%Y"),
  Forecast = round(as.numeric(forecast_original$mean), 0),
  Lower_80 = round(as.numeric(forecast_original$lower[,1]),0),
  Upper_80 = round(as.numeric(forecast_original$upper[,1]),0),
  Lower_95 = round(as.numeric(forecast_original$lower[,2]),0),
  Upper_95 = round(as.numeric(forecast_original$upper[,2]),0)
)

forecast_table




