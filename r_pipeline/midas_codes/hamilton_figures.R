#!/usr/bin/env Rscript
# =============================================================================
# Co-movement figures with the Hamilton (2018) regression filter
# (fixes_tests_and_hamilton.md, Part B).  Replaces the HP-filter figures
# bci_hodaily_de / bci_hpdaly_it, ipi_hpdaily_{de,it}, pmi_hpdaily_{de,it}.
#
#   cycle_{t+h} = residual of y_{t+h} on (1, y_t, ..., y_{t-p+1}),  h = 24, p = 12
#   (Hamilton 2018, REStat: two-year horizon, one year of lags, monthly data;
#   with p = 12 lags and h a multiple of 12 the projection also absorbs a
#   deterministic seasonal pattern).
#
# Price: log of the MONTHLY AVERAGE of the daily price (data_v4/prices_<cc>_daily.csv),
# cycle in 100 x log points (100 x residual, about percent for small values).  Surveys (ifo, IESI, PMIs): levels, as they
# enter the models.  IPI sub-indices: Hamilton cycle of the log index, same h, p.
# Shading: euro-area recessions of the CEPR-EABCN Euro Area Business Cycle
# Dating Committee (peak excluded, trough included): 2008Q2-2009Q2,
# 2011Q4-2013Q1, 2020Q1-2020Q2; no recession dated after 2020Q2 (statement of
# 14 March 2024).  The Committee dates the euro area only, not single countries.
#
# Usage (from midas_codes/): Rscript hamilton_figures.R   -> ../../../img/*_hamilton_<cc>.pdf
# Env: HAM_DATA (data_v4), HAM_OUT (project img/ folder)
# =============================================================================
args <- commandArgs(trailingOnly = FALSE); farg <- args[grep("^--file=", args)]
here <- if (length(farg)) dirname(normalizePath(sub("^--file=", "", farg[1]))) else getwd()
DATA <- Sys.getenv("HAM_DATA", file.path(here, "data_v4"))
OUT  <- Sys.getenv("HAM_OUT", normalizePath(file.path(here, "..", "..", "..", "img"), mustWork = FALSE))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
H_HAM <- 24L; P_HAM <- 12L

# Hamilton (2018) regression filter: cycle_{t+h} = residual of y_{t+h} on (1, y_t, ..., y_{t-p+1});
# aligned with y, NA for the first p + h - 1 months
hamilton_cycle <- function(y, h = H_HAM, p = P_HAM) {
  n <- length(y); stopifnot(all(is.finite(y)), n > p + h + p)
  X <- embed(y, p)                                   # row i: y_{i+p-1}, ..., y_i
  rows <- seq_len(n - p - h + 1)
  fit <- lm(y[rows + p - 1 + h] ~ X[rows, , drop = FALSE])
  c(rep(NA_real_, p + h - 1), unname(resid(fit)))
}

REC <- data.frame(start = as.Date(c("2008-04-01", "2011-10-01", "2020-01-01")),
                  end   = as.Date(c("2009-06-30", "2013-03-31", "2020-06-30")))
REC_SRC <- "CEPR-EABCN euro-area recessions"

monthly_price <- function(cc) {
  d <- read.csv(file.path(DATA, sprintf("prices_%s_daily.csv", cc)), stringsAsFactors = FALSE)
  d$date <- as.Date(d$date); ym <- format(d$date, "%Y-%m")
  pm <- tapply(d$elec_price, ym, mean)
  data.frame(month = as.Date(paste0(names(pm), "-01")), price = as.numeric(pm))
}
monthly_ind <- function(cc) {
  m <- read.csv(file.path(DATA, sprintf("dataset_%s_m.csv", cc)), stringsAsFactors = FALSE)
  m$month <- as.Date(format(as.Date(m$date), "%Y-%m-01")); m
}

LAB <- c(ifo_bci_de = "ifo Business Climate Index", iesi_it = "Istat Economic Sentiment Indicator (IESI)",
         pmi_mfg_de = "PMI manufacturing", pmi_serv_de = "PMI services",
         pmi_mfg_it = "PMI manufacturing", pmi_serv_it = "PMI services",
         Manufacturing = "IPI manufacturing", Consumer_Goods = "IPI consumer goods",
         Electricity_Gas_Steam = "IPI energy (electricity, gas, steam)")
COLS <- c("#d95f02", "#1b9e77", "#7570b3")

one_panel <- function(cc, vars, cyc_ind, right_lab, main) {
  pr <- monthly_price(cc); mi <- monthly_ind(cc)
  stopifnot(all(pr$price > 0))
  pr$cycle <- 100 * hamilton_cycle(log(pr$price))
  df <- merge(pr, mi[, c("month", vars)], by = "month", all.x = TRUE)
  R <- sapply(vars, function(v) if (cyc_ind) 100 * hamilton_cycle(log(df[[v]])) else df[[v]])
  keep <- is.finite(df$cycle); df <- df[keep, ]; R <- R[keep, , drop = FALSE]
  xl <- range(df$month)
  leg_lab <- c("electricity price, Hamilton cycle (left axis)", paste0(unname(LAB[vars]), " (right axis)"))
  leg_nc <- min(2L, length(leg_lab))
  # bottom outer margin holds the legend, outside the plotting region
  par(mar = c(3.2, 4.5, 2.4, 4.8), oma = c(1.2 * ceiling(length(leg_lab) / leg_nc) + 0.4, 0, 0, 0))
  plot(df$month, df$cycle, type = "n", xlab = "", ylab = "electricity price cycle (100 x log deviation)", main = main,
       cex.main = 0.95, xaxt = "n", xlim = xl)
  usr <- par("usr"); for (i in seq_len(nrow(REC))) rect(as.numeric(REC$start[i]), usr[3], as.numeric(REC$end[i]), usr[4], col = "grey88", border = NA)
  abline(h = 0, col = "grey60", lty = 3)
  yrs <- seq(as.Date(format(xl[1], "%Y-01-01")), xl[2], by = "year"); axis(1, at = yrs, labels = format(yrs, "%Y"), cex.axis = 0.8)
  lines(df$month, df$cycle, col = "black", lwd = 1.4); box()
  par(new = TRUE)
  rr <- range(R, na.rm = TRUE)
  plot(df$month, R[, 1], type = "n", axes = FALSE, xlab = "", ylab = "", ylim = rr, xlim = xl)
  for (j in seq_along(vars)) lines(df$month, R[, j], col = COLS[j], lwd = 1.4)
  axis(4); mtext(right_lab, side = 4, line = 3, cex = 0.85)
  op <- par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
  legend("bottom", leg_lab, col = c("black", COLS[seq_along(vars)]), lwd = 1.6, bty = "n", cex = 0.8, ncol = leg_nc, xpd = NA)
  par(op)
  invisible(list(first = min(df$month), last = max(df$month), n = nrow(df)))
}
figure <- function(name, code, w = 9, h = 4.6) {
  pdf(file.path(OUT, paste0(name, ".pdf")), width = w, height = h); r <- code(); dev.off()
  png(file.path(OUT, paste0(name, ".png")), width = w * 150, height = h * 150, res = 150); code(); dev.off()
  cat(sprintf("%s: %s -- %s (%d months)\n", name, format(r$first, "%b %Y"), format(r$last, "%b %Y"), r$n)); r
}
CN <- c(de = "Germany", it = "Italy")
invisible(figure("bci_hamilton_de", function() one_panel("de", "ifo_bci_de", FALSE, "ifo index", "Germany: ifo Business Climate Index")))
invisible(figure("bci_hamilton_it", function() one_panel("it", "iesi_it", FALSE, "IESI (2021 = 100)", "Italy: Istat Economic Sentiment Indicator (IESI)")))
for (cc in c("de", "it")) {
  invisible(figure(sprintf("ipi_hamilton_%s", cc), function() one_panel(cc, c("Manufacturing", "Consumer_Goods", "Electricity_Gas_Steam"), TRUE,
         "IPI, Hamilton cycle (100 x log deviation)", sprintf("%s: industrial production sub-indices", CN[[cc]]))))
  invisible(figure(sprintf("pmi_hamilton_%s", cc), function() one_panel(cc, c(sprintf("pmi_mfg_%s", cc), sprintf("pmi_serv_%s", cc)), FALSE,
         "PMI (50 = no change)", sprintf("%s: Purchasing Managers' Indices", CN[[cc]]))))
}
