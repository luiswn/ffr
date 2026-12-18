###############################################################################
#  Replication code: Application to electricity price curve modeling
#  (inference part: Section 6 of the paper and the application section of the
#  Online Appendix; the forecasting comparison is not included)
#
#  Model: German day-ahead price curves P_t(r) on their own lags 1, 2, 5, the
#  load forecasts L_t and the wind and solar generation forecasts G_t (each with
#  lags 0, 1, 5), and weekday dummies, using all working days 2012-2017.
#
#  Output (written to Application_results/):
#    table_K.tex                   estimated numbers of predictive factors
#    <regressor>_beta_plot.pdf     coefficient heatmaps       (P_{t-1}, L_t, G_t)
#    <regressor>_p_plot.pdf        pointwise p-values         (P_{t-1}, L_t, G_t)
#    Func_Nature_of_Elec_Data.pdf  sample curves              (Online Appendix)
#    <regressor>_confregion_plot.pdf   coefficients with 95% confidence regions
#                                  for all nine regressors    (Online Appendix)
#    <group>_p_plots_appendix.pdf  p-values for all nine regressors
#                                  (Online Appendix)
#
#  Requires the package 'ffr': devtools::install_github("luiswn/ffr")
###############################################################################

library(ffr)
if (!"hac.lag" %in% names(formals(flm))) stop("Please install the current version of 'ffr'.")

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
gamma       <- 69        # ED tuning parameter, selected by tune.fed() (see Section 2)
tune_gamma  <- FALSE     # TRUE: repeat the cross-validation that selects gamma
n_cores     <- max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)
grid_length <- 10 * 24   # working grid of the curves
data_file   <- "DE.csv"  # downloaded if it does not exist
data_url    <- "https://zenodo.org/records/4624805/files/DE.csv?download=1"
out_dir     <- "Application_results"

dir.create(out_dir, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Data: EPEX-DE data set of Lago et al. (2021)
## ---------------------------------------------------------------------------
if (!file.exists(data_file)) download.file(data_url, data_file, mode = "wb")
raw <- read.csv(data_file, col.names = c("date", "price", "load", "windgen"))
raw$load    <- raw$load / 1000       # GW
raw$windgen <- raw$windgen / 1000    # GW

# Daily curves (days x 24 hours) of all working days
day     <- as.Date(raw$date[seq(1, nrow(raw), by = 24)])
weekday <- as.POSIXlt(day)$wday      # 0 = Sunday, ..., 6 = Saturday
workday <- weekday %in% 1:5
curves  <- lapply(raw[c("price", "load", "windgen")], function(x) {
  matrix(x, ncol = 24, byrow = TRUE)[workday, ]
})
weekday <- weekday[workday]

# Response and regressors; lags refer to working days, the first five days are lost
t_obs <- 6:length(weekday)
lagged <- function(x, l) x[t_obs - l, ]
dummy  <- function(d) as.matrix(as.numeric(weekday[t_obs] == d))
data <- with(curves, list(
  price        = lagged(price, 0),
  price_lag1   = lagged(price, 1),
  price_lag2   = lagged(price, 2),
  price_lag5   = lagged(price, 5),
  load         = lagged(load, 0),
  load_lag1    = lagged(load, 1),
  load_lag5    = lagged(load, 5),
  windgen      = lagged(windgen, 0),
  windgen_lag1 = lagged(windgen, 1),
  windgen_lag5 = lagged(windgen, 5),
  Monday = dummy(1), Tuesday = dummy(2), Wednesday = dummy(3), Thursday = dummy(4)
))

# Natural spline interpolation on the working grid (dummies are left unchanged)
data <- fpreprocess(data, grid_length)

## ---------------------------------------------------------------------------
## 2. Estimation and inference
## ---------------------------------------------------------------------------
if (tune_gamma) {
  gamma <- tune.fed(price ~ ., data = data, gamma_grid = seq(1, 100, by = 0.5),
                    cores = n_cores)$gamma
}
K_est <- fed(price ~ ., data = data, gamma = gamma, plot = FALSE)$K
model <- summary(flm(price ~ ., data = data, K = K_est))
print(model)

# Table: estimated numbers of predictive factors
symbols <- c("P_{t-1}", "P_{t-2}", "P_{t-5}", "L_{t}", "L_{t-1}", "L_{t-5}",
             "G_{t}", "G_{t-1}", "G_{t-5}")
tex <- c("\\begin{tabular}{l|ccccccccc}",
         "\\toprule",
         paste0("\\textbf{Regressor} & ", paste0("$", symbols, "$", collapse = " & "), " \\\\"),
         "\\midrule",
         paste0("$\\widehat{K}_{j}^{ED}$ & ", paste(K_est, collapse = " & "), " \\\\"),
         "\\bottomrule",
         "\\end{tabular}")
writeLines(tex, file.path(out_dir, "table_K.tex"))
cat("\nEstimated numbers of factors (gamma = ", gamma, "):\n", sep = "")
print(K_est)

## ---------------------------------------------------------------------------
## 3. Figures
## ---------------------------------------------------------------------------
save_pdf <- function(name, width, height, plots) {
  pdf(file.path(out_dir, name), width = width, height = height)
  on.exit(dev.off())
  plots                  # lazily evaluated, i.e. drawn on the device opened above
  invisible()
}

# --- Main paper: coefficients and p-values for P_{t-1}, L_t and G_t
for (v in c("price_lag1", "load", "windgen")) {
  save_pdf(paste0(v, "_beta_plot.pdf"), 5, 4, plot(model, predictor = v, which = "beta"))
  save_pdf(paste0(v, "_p_plot.pdf"), 4, 4, plot(model, predictor = v, which = "p"))
}

# --- Online Appendix: 100 consecutive daily sample curves (working days 101-200)
sample_curves <- function(x, main, ylab) {
  matplot(t(x[101:200, ]), type = "l", lty = 1, col = rgb(0, 0, 0, 0.4),
          main = main, font.main = 1, xlab = "hour of the day", ylab = ylab)
}
save_pdf("Func_Nature_of_Elec_Data.pdf", 7, 6, {
  layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE))
  sample_curves(curves$price, "Electricity spot price", "[EUR/MWh]")
  sample_curves(curves$load, "Electricity load", "[GW]")
  sample_curves(curves$windgen, "Wind and solar generation", "[GW]")
})

# --- Online Appendix: coefficients with 95% confidence regions
for (v in names(K_est)) {
  save_pdf(paste0(v, "_confregion_plot.pdf"), 8.5, 3, {
    par(oma = c(0, 0, 0, 2))           # space for the labels of the color scale
    plot(model, predictor = v, which = "beta", conf.region = TRUE)
  })
}

# --- Online Appendix: p-values, one row of three panels per variable
for (group in c("price", "load", "windgen")) {
  save_pdf(paste0(group, "_p_plots_appendix.pdf"), 8.5, 3, {
    par(mfrow = c(1, 3))
    for (v in grep(paste0("^", group), names(K_est), value = TRUE)) {
      plot(model, predictor = v, which = "p")
    }
  })
}
cat("\nTable and figures written to", normalizePath(out_dir), "\n")
