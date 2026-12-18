###############################################################################
#  Replication code: Application to electricity price curve modeling
#  (one-day-ahead rolling-window forecasting comparison, Online Appendix)
#
#  Markets: EPEX-DE (DE), Nord Pool (NP) and PJM. The last two of six years are
#  forecast. The training window covers the first four years and moves forward by
#  one working day with every forecast.
#
#  Models:
#     FFR     functional factor regression of P_t on P_{t-1}, P_{t-2}, P_{t-5},
#             two exogenous curves with lags 0, 1, 5, and weekday dummies
#     LASSO   24 hourly LASSO regressions on all hours of the same regressors
#     Expert  24 hourly autoregressions estimated by OLS
#     Naive   price of the same hour one week (five working days) ago
#  The tuning parameters of FFR (gamma, and thereby K) and LASSO (lambda) are
#  selected at the start of the test period and after each quarter of it.
#
#  Output (written to Forecast_results/):
#    table_forecast.tex    rMAE (relative to the naive model) and RMSE
#    Forecasts.RData       results:   accuracy measures by market and model
#                          forecasts: realized prices and forecasts by market
#
#  Requires the packages 'ffr' (devtools::install_github("luiswn/ffr")) and
#  'glmnet'. The results do not depend on the number of cores.
###############################################################################

library(ffr)
if (!"hac.lag" %in% names(formals(flm))) stop("Please install the current version of 'ffr'.")
if (!requireNamespace("glmnet", quietly = TRUE)) stop("Please install the package 'glmnet'.")

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
test_start <- c(DE = "2016-01-01", NP = "2016-12-25", PJM = "2016-12-25")
gamma_grid <- seq(1, 100, by = 1)
seed       <- 1          # cross-validation folds of the LASSO
n_cores    <- max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)
data_url   <- "https://zenodo.org/records/4624805/files/%s.csv?download=1"
out_dir    <- "Forecast_results"

dir.create(out_dir, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Data sets of Lago et al. (2021)
## ---------------------------------------------------------------------------
# Returns the dates and a list of (days x 24) matrices: the price curves, followed
# by all regressors. x1 and x2 are the two exogenous variables of the market, e.g.
# the load and the wind and solar generation forecasts for DE.
load_market <- function(market) {
  file <- paste0(market, ".csv")
  if (!file.exists(file)) download.file(sprintf(data_url, market), file, mode = "wb")
  raw <- read.csv(file, col.names = c("date", "price", "x1", "x2"))
  raw[c("x1", "x2")] <- raw[c("x1", "x2")] / 1000      # GW

  # Only working days (Monday = 1, ..., Friday = 5) are used
  day     <- as.Date(raw$date[seq(1, nrow(raw), by = 24)])
  weekday <- (as.POSIXlt(day)$wday + 6) %% 7 + 1
  use     <- weekday <= 5
  curves <- lapply(raw[c("price", "x1", "x2")], function(x) {
    matrix(x, ncol = 24, byrow = TRUE)[use, ]
  })
  weekday <- weekday[use]

  lagged <- function(x, l) x[c(rep(NA, l), seq_len(nrow(x) - l)), ]
  dummy  <- function(d) as.matrix(as.numeric(weekday == d))
  list(
    day  = day[use],
    data = with(curves, list(
      price      = price,
      price_lag1 = lagged(price, 1), price_lag2 = lagged(price, 2), price_lag5 = lagged(price, 5),
      x1 = x1, x1_lag1 = lagged(x1, 1), x1_lag5 = lagged(x1, 5),
      x2 = x2, x2_lag1 = lagged(x2, 1), x2_lag5 = lagged(x2, 5),
      Day1 = dummy(1), Day2 = dummy(2), Day3 = dummy(3), Day4 = dummy(4)
    ))
  )
}

rows <- function(data, i) lapply(data, function(x) x[i, , drop = FALSE])

## ---------------------------------------------------------------------------
## 2. Forecasts of the price curve of day t, given the training days
## ---------------------------------------------------------------------------
forecast_ffr <- function(data, t, train, tuned) {
  fit <- flm(tuned$optimal_formula, data = rows(data, train), K = tuned$K, inference = FALSE)
  predict(fit, rows(data[-1], t))
}

forecast_lasso <- function(data, t, train, lambda) {
  x_train <- do.call(cbind, rows(data[-1], train))
  x_test  <- do.call(cbind, rows(data[-1], t))
  sapply(1:24, function(m) {
    fit <- glmnet::glmnet(x = x_train, y = data$price[train, m])
    predict(fit, newx = x_test, s = lambda[m])
  })
}

# Penalty parameter of the LASSO regression for hour m
tune_lasso <- function(m, data, train, seed) {
  set.seed(seed + m)
  glmnet::cv.glmnet(x = do.call(cbind, rows(data[-1], train)), y = data$price[train, m],
                    type.measure = "mae")$lambda.min
}

# Regressors for hour m: prices of the same hour with lags 1, 2, 5; yesterday's
# lowest, highest and last price; weekday dummies (Monday to Thursday)
expert_regressors <- function(data, i, m) {
  yesterday <- data$price_lag1[i, , drop = FALSE]
  with(data, cbind(price_lag1[i, m], price_lag2[i, m], price_lag5[i, m],
                   apply(yesterday, 1, min), apply(yesterday, 1, max),
                   price_lag1[i, 24], Day1[i], Day2[i], Day3[i], Day4[i]))
}

forecast_expert <- function(data, t, train) {
  sapply(1:24, function(m) {
    x_train <- expert_regressors(data, train, m)
    keep <- !duplicated(t(x_train))          # remove regressors that appear twice
    coef <- lm(data$price[train, m] ~ x_train[, keep])$coefficients
    sum(coef * c(1, expert_regressors(data, t, m)[, keep]))
  })
}

## ---------------------------------------------------------------------------
## 3. Rolling-window forecasts for one market
## ---------------------------------------------------------------------------
forecast_market <- function(market, cl) {
  cat("\n", market, ": ", format(Sys.time(), "%H:%M:%S"), "\n", sep = "")
  input <- load_market(market)
  data  <- input$data
  test  <- which(input$day >= as.Date(test_start[[market]]))
  n     <- length(test)

  # Training days of the h-th forecast (the first five days are lost due to lags)
  train_days <- function(h) max(h, 6):(test[h] - 1)

  # Tuning parameters, updated after each quarter of the test period
  tune_at <- c(1, round(n / 4), round(n / 2), round(n * 3 / 4))
  tuned <- lapply(tune_at, function(h) {
    ffr <- tune.fed(price ~ ., data = rows(data, train_days(h)), gamma_grid = gamma_grid,
                    verbose = FALSE, cores = n_cores)
    lambda <- unlist(parallel::parLapply(cl, 1:24, tune_lasso, data = data,
                                         train = train_days(h), seed = seed + 100 * h))
    cat("  tuning at forecast ", h, ": gamma = ", ffr$gamma, ", K = (",
        paste(ffr$K, collapse = ", "), ")\n", sep = "")
    list(ffr = ffr[c("optimal_formula", "K")], lambda = lambda)
  })

  one_day <- function(h) {
    t     <- test[h]
    train <- train_days(h)
    par   <- tuned[[findInterval(h, tune_at)]]
    rbind(FFR    = c(forecast_ffr(data, t, train, par$ffr)),
          LASSO  = forecast_lasso(data, t, train, par$lambda),
          Expert = forecast_expert(data, t, train),
          Naive  = data$price_lag5[t, ])
  }
  fc <- simplify2array(parallel::parLapply(cl, seq_len(n), one_day))   # model x hour x day
  list(day = input$day[test], price = data$price[test, ],
       forecasts = apply(fc, 1, t, simplify = FALSE))
}

## ---------------------------------------------------------------------------
## 4. Run all markets
## ---------------------------------------------------------------------------
cl <- parallel::makeCluster(n_cores)
invisible(parallel::clusterEvalQ(cl, library(ffr)))
parallel::clusterExport(cl, c("rows", "forecast_ffr", "forecast_lasso", "expert_regressors",
                              "forecast_expert"))
forecasts <- sapply(names(test_start), forecast_market, cl = cl, simplify = FALSE)
parallel::stopCluster(cl)

# Accuracy: MAE relative to the naive model and RMSE (market x model x measure)
accuracy <- function(f) {
  errors <- lapply(f$forecasts, function(x) f$price - x)
  mae <- sapply(errors, function(e) mean(abs(e)))
  cbind(rMAE = mae / mae[["Naive"]], RMSE = sqrt(sapply(errors, function(e) mean(e^2))))
}
results <- aperm(simplify2array(lapply(forecasts, accuracy)), c(3, 1, 2))
save(results, forecasts, file = file.path(out_dir, "Forecasts.RData"))

## ---------------------------------------------------------------------------
## 5. Table
## ---------------------------------------------------------------------------
fmt <- function(x) paste(sprintf("%.2f", x), collapse = " & ")
tex <- c("\\begin{tabular}{@{}l|cccc|cccc@{}}",
         "\\toprule",
         "& \\multicolumn{4}{c}{rMAE} & \\multicolumn{4}{c}{RMSE} \\\\",
         "\\cmidrule(r){2-5} \\cmidrule(l){6-9}",
         "Market & FFR & LASSO & Expert & Naive & FFR & LASSO & Expert & Naive \\\\",
         "\\midrule",
         sapply(rownames(results), function(m) {
           paste0(m, " & ", fmt(results[m, , "rMAE"]), " & ", fmt(results[m, , "RMSE"]), " \\\\")
         }),
         "\\bottomrule",
         "\\end{tabular}")
writeLines(tex, file.path(out_dir, "table_forecast.tex"))
cat("\n"); print(round(results, 3))
cat("\nTable and forecasts written to", normalizePath(out_dir), "\n")
