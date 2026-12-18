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
#    Func_Nature_of_Elec_Data_3D.pdf   the same sample curves as perspective plots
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
save_pdf("Func_Nature_of_Elec_Data.pdf", 12, 4, {
  par(mfrow = c(1, 3))
  sample_curves(curves$price, "Electricity spot price", "[EUR/MWh]")
  sample_curves(curves$load, "Electricity load", "[GW]")
  sample_curves(curves$windgen, "Wind and solar generation", "[GW]")
})

# --- Online Appendix: the same 100 days as perspective plots
persp_curves <- function(x, main, zlab) {
  days  <- day[workday][101:200]
  z     <- t(x[101:200, ])                       # hour x day
  hours <- 1:24
  idx   <- seq_along(days)
  # Facet colours by the mean height of their four corners
  n   <- ncol(z)
  zf  <- (z[-1, -1] + z[-1, -n] + z[-24, -1] + z[-24, -n]) / 4
  col <- hcl.colors(100, "YlOrRd", rev = TRUE)[cut(zf, 100)]
  pm  <- persp(hours, idx, z, theta = -35, phi = 25, expand = 0.6, col = col,
               border = rgb(0, 0, 0, 0.15), lwd = 0.3, axes = FALSE, box = TRUE)
  title(main, font.main = 1, line = 0)

  # Axes: tick marks and labels drawn into the 3D box; the axis title runs
  # parallel to the axis, beyond the labels
  axis_3d <- function(x, y, z, labels, tick, title) {
    at <- function(f) trans3d(x + f * tick[1], y + f * tick[2], z + f * tick[3], pm)
    p0 <- at(0); p1 <- at(1); p2 <- at(3)
    segments(p0$x, p0$y, p1$x, p1$y)
    text(p2$x, p2$y, labels, cex = 0.7)
    if (is.null(title)) return(invisible())
    n  <- length(p0$x)
    u  <- c(p1$x[1] - p0$x[1], p1$y[1] - p0$y[1]); u <- u / sqrt(sum(u^2))
    d  <- max(abs(u[1]) * strwidth(labels, cex = 0.7), abs(u[2]) * strheight("0", cex = 0.7)) / 2 +
          1.5 * strheight("0", cex = 0.8) / max(abs(u[2]), 0.3)
    dx <- diff(grconvertX(p0$x[c(1, n)], to = "inches"))
    dy <- diff(grconvertY(p0$y[c(1, n)], to = "inches"))
    srt <- atan2(dy, dx) * 180 / pi
    if (abs(srt) > 90) srt <- srt - sign(srt) * 180
    text(mean(range(p2$x)) + d * u[1], mean(range(p2$y)) + d * u[2], title, cex = 0.8, srt = srt)
  }
  zr <- range(z); zt <- pretty(zr); zt <- zt[zt >= zr[1] & zt <= zr[2]]
  dt <- which(!duplicated(format(days, "%Y-%m")))[-1]    # first working day of each month
  month <- paste(month.abb[as.POSIXlt(days[dt])$mon + 1], format(days[dt], "%Y"))
  axis_3d(c(1, 6, 12, 18, 24), 1, zr[1], c(1, 6, 12, 18, 24), c(0, -3, 0), "hour of the day")
  axis_3d(1, c(1, dt, 100), zr[1], c("", month, ""), c(-1.5, 0, 0), "observation date")
  axis_3d(1, 100, zt, zt, c(-1, 0, 0), NULL)
  pt <- trans3d(1, 100, zr[2] + 0.15 * diff(zr), pm)
  text(pt$x, pt$y, zlab, cex = 0.8)
}
save_pdf("Func_Nature_of_Elec_Data_3D.pdf", 12, 4.5, {
  par(mfrow = c(1, 3), mar = c(2, 3, 2, 1), xpd = NA)
  persp_curves(curves$price, "Electricity spot price", "[EUR/MWh]")
  persp_curves(curves$load, "Electricity load", "[GW]")
  persp_curves(curves$windgen, "Wind and solar generation", "[GW]")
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
