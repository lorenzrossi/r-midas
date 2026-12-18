#!/usr/bin/env Rscript
# =============================================================================
# BIAS-VARIANCE SPLIT OF THE FORECAST ERRORS, STEP 1 (error_split_step1.md)
#
# Post-processing only: nothing is re-estimated.  For every country, horizon
# and sub-period the exact identities
#
#   point    MSE = bias^2 + var            (divisor T; EUR and transformed scale)
#   density  mean logS_m - mean logS_b = sharpness + location + dispersion
#            sharpness  = -(mean log s_m - mean log s_b)
#            location   = -1/2 (mean(z_m)^2 - mean(z_b)^2)
#            dispersion = -1/2 (var(z_m)  - var(z_b)),   z = u / s
#            (Gaussian on the transformed scale; the Jacobian log g'(P) is
#            common to every model at a given outcome and cancels)
#
# with s = the RESCALED predictive sd sigma~ of density_eval.R (recal_sigma,
# R = 365, Rmin = 180; main) and the nominal sigma^ (appendix).
#
# Models (per country and h): benchmark ar_dum, ar_dum_gas, the best ARX /
# R_MIDAS / R_MIDAS_L7 specification (lowest total-sample RMSE ratio in
# results/tests_vs_benchmark_<cc>.csv among the specs with a monthly
# indicator, as in the paper's Tables tab:point-*), the median specification
# of each family (same ranking; against the selection bias). Forecast
# combinations are no longer reported (Dec 2026; SPLIT_COMB=1 adds the
# equal-weight R_MIDAS_L7 combination to the point split).
#
# Tests (fixes_tests_and_hamilton.md, Part A).  The squared and standardised
# errors, and the differences of two models' errors, are far more persistent
# than the MA(h-1) loss differentials for which the DM truncation h-1 is
# designed, so the split terms use fixed-b inference with the equal-weighted
# cosine (EWC) long-run variance of Lazarus, Lewis, Stock & Watson (2018,
# JBES): nu = floor(0.4 T^(2/3)) cosine projections, t ~ t(nu); the variance
# estimate is always positive.
#   bias       EWC t of mean(e_m) = 0
#   bias_diff  EWC t of mean(e_m - e_b) = 0
#   bias2      intersection-union test (Berger 1982, Technometrics) of
#              H0: mu_m^2 = mu_b^2 = {mu_m = mu_b} U {mu_m = -mu_b}: reject
#              only if the EWC tests on e_m - e_b AND on e_m + e_b both reject;
#              p = max(p_diff, p_sum); direction = sign(mean e_m^2 - mean e_b^2)
#   var_diff   EWC t of mean((e_m - mean e_m)^2 - (e_b - mean e_b)^2) = 0
#   loc        IUT on the squared means of z_m, z_b (as bias2); EWC t of
#              mean(z_m - z_b) = 0 kept as loc_p
#   disp       EWC t of mean((z_m - mean z_m)^2 - (z_b - mean z_b)^2) = 0
#   sharp      t of mean(log s_b - log s_m) = 0 with the pipeline's DM
#              variance (dm_hln_loss, truncation h-1): INDICATIVE ONLY, the
#              rescaled sd are 365-day moving quantities and their difference
#              is close to a unit root, so no HAC test is reliable for it
#   dlogS      DM as in density_eval.R (same test as the rest of the paper)
# The previous DM versions of the bias-difference, variance, location and
# dispersion tests are kept in the *_dm columns for comparison.
#
# Checks (printed and written to split_check_<cc>.txt):
#   - bias^2 + var = MSE to machine precision;
#   - the three density parts add up to mean logS_m - mean logS_b, and that
#     difference equals logS_diff / (logS_nocal) in results_recal/
#     density_scores_<cc>.csv for the same (h, period, model);
#   - the chosen best specs match ~/an/sel.json when that file exists.
#
# Samples: point split on every evaluation row (from January 2015); density
# split on the rows where sigma~ exists for the model AND the benchmark
# (burn-in of h + Rmin - 1 origins, i.e. from about July 2015), identical
# rows for the nominal-sd version.  Sub-periods: full, pre (<= 2020-12-31),
# crisis (2021-2022), post (>= 2023).
#
# Plots (results_split/):
#   split_bars_<cc>.png           h = 7 and 28: point bias^2 / var as shares of
#                                 the benchmark MSE; density components vs bench
#   split_rolling_<cc>_h28.png    rolling 365-day bias and error sd (EUR and
#                                 transformed), 2021-22 shaded
#   split_rolling_density_<cc>_h28.png  rolling mean log sigma~, mean z, var z
# Tables: split_point_<cc>.csv, split_density_<cc>.csv,
#         split_rolling_<cc>_h28.csv, split_models_<cc>.csv
#
# Usage (from midas_codes/):  Rscript error_split.R
# Env: SPLIT_RUNS = "de=estimation_v4_crps@normalized,it=estimation_v4_it_log@log"
#      RECAL_WINDOW (365), RECAL_MIN (180), SPLIT_CC ("de,it")
# =============================================================================
args <- commandArgs(trailingOnly = FALSE)
farg <- args[grep("^--file=", args)]
here <- if (length(farg) > 0) dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", farg[1]), fixed = TRUE))) else getwd()
Sys.setenv(V2_SCRIPT_DIR = here)
source(file.path(here, "common_utils.R"))

RUNS <- do.call(rbind, lapply(strsplit(strsplit(Sys.getenv("SPLIT_RUNS",
          "de=estimation_v4_crps@normalized,it=estimation_v4_it_log@log"), ",")[[1]], "[=@]"),
        function(x) data.frame(cc = trimws(x[1]), dir = file.path(here, trimws(x[2])), mode = trimws(x[3]),
                               stringsAsFactors = FALSE)))
CCS  <- trimws(strsplit(Sys.getenv("SPLIT_CC", "de,it"), ",")[[1]])
RECAL_WINDOW <- as.integer(Sys.getenv("RECAL_WINDOW", "365"))
RECAL_MIN    <- as.integer(Sys.getenv("RECAL_MIN", "180"))
OUT <- file.path(here, "results_split"); dir.create(OUT, showWarnings = FALSE)
# PDF copies of the figures for the paper (project folder /img, three levels up); "" disables
PAPER_IMG <- Sys.getenv("SPLIT_IMG_DIR", normalizePath(file.path(here, "..", "..", "..", "img"), mustWork = FALSE))
PERIODS <- list(full = c(as.Date("1900-01-01"), as.Date("2100-01-01")),
                pre = c(as.Date("1900-01-01"), as.Date("2020-12-31")),
                crisis = c(as.Date("2021-01-01"), as.Date("2022-12-31")),
                post = c(as.Date("2023-01-01"), as.Date("2100-01-01")))
FAMS <- c(ARX = "arx", R_MIDAS = "r_midas", R_MIDAS_L7 = "r_midas_l7")
BENCH <- "ar_dum"
# EWC degrees of freedom: 0 = the LLSW rule floor(0.4 T^(2/3)); a positive value fixes nu (sensitivity,
# e.g. EWC_NU=12 for very persistent series, Mueller 2014 JBES)
EWC_NU <- as.integer(Sys.getenv("EWC_NU", "0"))

# ---- tests --------------------------------------------------------------------
# HAC t-test of E[x] = 0: the pipeline's HLN-corrected DM with the second loss
# series set to zero (rectangular kernel, truncation h - 1, t(T-1) p-value).
hac_t <- function(x, h) { r <- dm_hln_loss(x, 0 * x, h); c(t = r$stat, p = r$pvalue) }
# EWC (Lazarus, Lewis, Stock & Watson 2018): long-run variance from nu = floor(0.4 T^(2/3))
# cosine projections of the demeaned series; t = sqrt(T) mean(x) / sqrt(omega) ~ t(nu)
ewc_t <- function(x) {
  x <- x[is.finite(x)]; T_ <- length(x)
  nu <- if (EWC_NU > 0L) EWC_NU else max(1L, as.integer(floor(0.4 * T_^(2 / 3))))
  if (T_ < 10L) return(c(t = NA_real_, p = NA_real_, nu = nu))
  xc <- x - mean(x); tt <- (seq_len(T_) - 0.5) / T_
  lam <- vapply(seq_len(nu), function(j) sqrt(2 / T_) * sum(cos(pi * j * tt) * xc), 0)
  omega <- mean(lam^2)
  if (!is.finite(omega) || omega <= 0) return(c(t = NA_real_, p = NA_real_, nu = nu))
  t <- sqrt(T_) * mean(x) / sqrt(omega)
  c(t = t, p = 2 * pt(-abs(t), df = nu), nu = nu)
}
# IUT of H0: mean(xm)^2 = mean(xb)^2 (Berger 1982): both EWC tests must reject
iut_sq <- function(xm, xb) {
  d <- ewc_t(xm - xb); s_ <- ewc_t(xm + xb)
  c(p = max(d[["p"]], s_[["p"]]), t_diff = d[["t"]], t_sum = s_[["t"]],
    dir = sign(mean(xm)^2 - mean(xb)^2))
}
split_mse <- function(e) { b <- mean(e); c(mse = mean(e^2), bias = b, bias2 = b^2, var = mean((e - b)^2)) }
vz <- function(z) mean((z - mean(z))^2)
split_logS <- function(u_m, s_m, u_b, s_b) {
  zm <- u_m / s_m; zb <- u_b / s_b
  c(sharpness = -(mean(log(s_m)) - mean(log(s_b))),
    location = -0.5 * (mean(zm)^2 - mean(zb)^2),
    dispersion = -0.5 * (vz(zm) - vz(zb)),
    mean_z_m = mean(zm), var_z_m = vz(zm), mean_log_s_m = mean(log(s_m)),
    mean_z_b = mean(zb), var_z_b = vz(zb), mean_log_s_b = mean(log(s_b)))
}
roll_stats <- function(x, width = 365L) {       # rolling mean / sd (divisor n) over the last `width` rows
  n <- length(x); ok <- is.finite(x); x0 <- ifelse(ok, x, 0)
  cs <- c(0, cumsum(x0)); cs2 <- c(0, cumsum(x0^2)); cn <- c(0, cumsum(ok))
  i <- seq_len(n); i0 <- pmax(0L, i - width)
  m <- (cs[i + 1] - cs[i0 + 1]) / (cn[i + 1] - cn[i0 + 1])
  v <- (cs2[i + 1] - cs2[i0 + 1]) / (cn[i + 1] - cn[i0 + 1]) - m^2
  out <- cbind(mean = m, sd = sqrt(pmax(v, 0)))
  out[i < width | (cn[i + 1] - cn[i0 + 1]) < width / 2, ] <- NA
  out
}
read_al <- function(fp, key) { if (!file.exists(fp)) return(NULL)
  d <- read.csv(fp, stringsAsFactors = FALSE); d[match(key, paste(d$origin_date, d$target_date)), , drop = FALSE] }

# ---- model selection: best and median spec per family from the tests table --
select_models <- function(cc, dir) {
  tf <- file.path(dir, "results", sprintf("tests_vs_benchmark_%s.csv", cc))
  t  <- read.csv(tf, stringsAsFactors = FALSE)
  t$lf_vars[is.na(t$lf_vars)] <- ""
  sel <- list()
  for (h in HORIZONS) for (fam in names(FAMS)) {
    g <- t[t$h == h & t$period == "full" & t$family == fam & t$lf_vars != "" & is.finite(t$rmse_ratio), ]
    g <- g[order(g$rmse_ratio), ]
    sel[[length(sel) + 1L]] <- data.frame(h = h, family = fam, role = c("best", "median"),
      model = c(g$model[1], g$model[ceiling(nrow(g) / 2)]),
      rmse_ratio = c(g$rmse_ratio[1], g$rmse_ratio[ceiling(nrow(g) / 2)]),
      lf_vars = c(g$lf_vars[1], g$lf_vars[ceiling(nrow(g) / 2)]), hf_vars = c(g$hf_vars[1], g$hf_vars[ceiling(nrow(g) / 2)]),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, sel)
}

# ---- plots ---------------------------------------------------------------------
# Drawn from the split tables only, so SPLIT_PLOT_ONLY=1 can redraw them from results_split/*.csv
# without the forecast files. Legends sit outside the plotting regions: one horizontal legend
# above each bar panel (its components differ), one shared legend under the rolling panels.
plot_split <- function(cc, Pd, Dd, RL) {
  show <- c("AR benchmark", "AR + gas", "best ARX", "best R_MIDAS", "best R_MIDAS_L7")
  short <- c("AR(7)", "AR + gas", "ARX", "R-MIDAS", "R-MIDAS-L7"); names(short) <- show
  cols <- c("black", "grey40", "#1b9e77", "#d95f02", "#7570b3"); names(cols) <- show
  CN <- if (cc == "de") "Germany" else "Italy"
  # every figure as PNG (results_split/) and PDF (results_split/ and, when it exists, the paper's img/)
  fig <- function(name, w, h, code) {
    for (dev in c("png", "pdf")) {
      if (dev == "png") png(file.path(OUT, paste0(name, ".png")), width = w * 130, height = h * 130, res = 130)
      else pdf(file.path(OUT, paste0(name, ".pdf")), width = w, height = h)
      code(); dev.off()
    }
    if (dir.exists(PAPER_IMG)) file.copy(file.path(OUT, paste0(name, ".pdf")), file.path(PAPER_IMG, paste0(name, ".pdf")), overwrite = TRUE)
  }
  grouped <- function(mat, sh, colv, ylab, main, ref, legend_lab) {
    # mat: rows = components, columns = model x period (period fastest); stacked, negatives below zero
    mat[is.na(mat)] <- 0; pos <- pmax(mat, 0); neg <- pmin(mat, 0)
    yl <- range(c(colSums(pos), colSums(neg), 0, ref)); yl[2] <- yl[2] + 0.12 * diff(yl)
    sp <- rep(c(0.8, rep(0.15, 3)), length(sh))
    bp <- barplot(pos, col = colv, names.arg = rep(names(PERIODS), length(sh)), las = 2, cex.names = 0.7, space = sp,
                  ylim = yl, ylab = ylab, main = main, cex.main = 0.95)
    barplot(neg, col = colv, add = TRUE, axes = FALSE, names.arg = rep("", ncol(neg)), space = sp)
    abline(h = ref, lty = 2, col = "grey40"); abline(h = 0)
    mids <- sapply(split(bp, rep(seq_along(sh), each = 4)), mean)
    text(mids, yl[2] - 0.04 * diff(yl), short[sh], cex = 0.7, font = 2)
    # legend in the top margin, between the title and the plotting region
    usr <- par("usr")
    legend(mean(usr[1:2]), usr[4], legend_lab, fill = colv, bty = "n", cex = 0.75, horiz = TRUE,
           xjust = 0.5, yjust = 0, xpd = NA)
  }
  # one legend shared by all panels, centred in the bottom outer margin (par(oma) reserves it)
  shared_legend <- function(lab, col, lwd) {
    op <- par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); on.exit(par(op))
    plot.new(); legend("bottom", lab, col = col, lwd = lwd, bty = "n", cex = 0.85, horiz = TRUE, xpd = NA)
  }
  bars <- function(h, ver) {
    g <- Pd[Pd$h == h & Pd$scale == "eur" & Pd$model %in% show, ]
    g$model <- factor(g$model, show); g$period <- factor(g$period, names(PERIODS))
    mat <- rbind(bias2 = as.vector(t(tapply(g$bias2_share, list(g$model, g$period), mean))),
                 var = as.vector(t(tapply(g$var_share, list(g$model, g$period), mean))))
    grouped(mat, show, c("#fc8d62", "#8da0cb"), "share of the benchmark MSE",
            sprintf("%s, h = %d: MSE = squared bias + variance (EUR), benchmark MSE = 1", CN, h), 1,
            c("squared bias", "variance"))
    d <- Dd[Dd$h == h & Dd$sd == ver & Dd$model %in% show, ]
    sh <- show[show %in% d$model]; d$model <- factor(d$model, sh); d$period <- factor(d$period, names(PERIODS))
    mat2 <- rbind(sharpness = as.vector(t(tapply(d$sharpness, list(d$model, d$period), mean))),
                  location = as.vector(t(tapply(d$location, list(d$model, d$period), mean))),
                  dispersion = as.vector(t(tapply(d$dispersion, list(d$model, d$period), mean))))
    grouped(mat2, sh, c("#66c2a5", "#fc8d62", "#8da0cb"), "log-score difference vs benchmark",
            sprintf("%s, h = %d: log-score gain = sharpness + location + dispersion (%s sd)", CN, h,
                    if (ver == "recal") "rescaled" else "nominal"), 0,
            c("sharpness", "location", "dispersion"))
  }
  for (ver in c("recal", "nominal"))
    fig(sprintf("split_bars%s_%s", if (ver == "recal") "" else "_nominal", cc), 12.5, 8.5, function() {
      par(mfrow = c(2, 2), mar = c(4.5, 4.5, 4, 1)); for (h in c(7L, 28L)) bars(h, ver) })
  shade <- function() { usr <- par("usr")
    rect(as.numeric(as.Date("2021-01-01")), usr[3], as.numeric(as.Date("2022-12-31")), usr[4], col = "#fde0dd", border = NA) }
  rplot <- function(col, ylab, main, ref = NULL, mods = show) {
    sub <- RL[RL$model %in% mods, ]; rng <- range(c(sub[[col]], ref), na.rm = TRUE)
    plot(as.Date(sub$target_date), sub[[col]], type = "n", ylim = rng, xlab = "target date", ylab = ylab, main = main, cex.main = 0.95)
    shade(); if (!is.null(ref)) abline(h = ref, col = "grey50", lty = 2)
    for (nm in mods) { g <- RL[RL$model == nm, ]; lines(as.Date(g$target_date), g[[col]], col = cols[[nm]], lwd = if (nm == "AR benchmark") 2 else 1.3) }
  }
  fig(sprintf("split_rolling_%s_h28", cc), 12.5, 8.5, function() {
    par(mfrow = c(2, 2), mar = c(4, 4.5, 3, 1), oma = c(2, 0, 0, 0))
    rplot("bias_eur", "rolling 365-day mean error (EUR/MWh)", sprintf("%s, h = 28: bias, EUR", CN), 0)
    rplot("sd_eur", "rolling 365-day error sd (EUR/MWh)", sprintf("%s, h = 28: error sd, EUR", CN))
    rplot("bias_tr", "rolling 365-day mean error, transformed scale", sprintf("%s, h = 28: bias, transformed scale", CN), 0)
    rplot("sd_tr", "rolling 365-day error sd, transformed scale", sprintf("%s, h = 28: error sd, transformed scale", CN))
    shared_legend(short[show], cols[show], 2) })
  dm <- show[show != "comb_eq R_MIDAS_L7"]
  fig(sprintf("split_rolling_density_%s_h28", cc), 12.5, 5, function() {
    par(mfrow = c(1, 3), mar = c(4, 4.5, 3, 1), oma = c(2, 0, 0, 0))
    rplot("mean_log_sd", "rolling 365-day mean of log rescaled sd", sprintf("%s, h = 28: sharpness (rescaled sd)", CN), NULL, dm)
    rplot("mean_z", "rolling 365-day mean of z", sprintf("%s, h = 28: location", CN), 0, dm)
    rplot("var_z", "rolling 365-day variance of z", sprintf("%s, h = 28: dispersion", CN), 1, dm)
    shared_legend(short[dm], cols[dm], 2) })
  invisible(NULL)
}

run_country <- function(cc) {
  r <- RUNS[RUNS$cc == cc, ]; dir <- r$dir; VST_MODE <<- r$mode
  cat(sprintf("\n=== Error split — %s (%s, VST_MODE = %s) ===\n", toupper(cc), basename(dir), VST_MODE))
  fd <- file.path(dir, "forecasts")
  SEL <- select_models(cc, dir)
  write.csv(SEL, file.path(OUT, sprintf("split_models_%s.csv", cc)), row.names = FALSE)
  sj <- path.expand("~/an/sel.json")
  if (file.exists(sj) && requireNamespace("jsonlite", quietly = TRUE)) {
    S <- jsonlite::fromJSON(sj)[[cc]]; mism <- 0L
    keys <- c(NM = "ARX", RM = "R_MIDAS", L7 = "R_MIDAS_L7")
    for (h in HORIZONS) for (kk in names(keys)) {
      ours <- SEL$model[SEL$h == h & SEL$family == keys[[kk]] & SEL$role == "best"]
      theirs <- tryCatch(S[[as.character(h)]][[kk]][2], error = function(e) NA_character_)
      if (!identical(ours, theirs)) { mism <- mism + 1L; cat(sprintf("  best %s h=%d: here %s, sel.json %s\n", keys[[kk]], h, ours, theirs)) }
    }
    cat(sprintf("  best specs vs ~/an/sel.json: %d mismatches\n", mism))
  }
  dens_fp <- file.path(dir, "results_recal", sprintf("density_scores_%s.csv", cc))
  DENS <- if (file.exists(dens_fp)) read.csv(dens_fp, stringsAsFactors = FALSE) else NULL
  chk <- c(); P_rows <- list(); D_rows <- list(); ROLL <- list(); BARS <- list()

  for (h in HORIZONS) {
    ar <- read.csv(file.path(fd, sprintf("ar_%s_h%02d.csv", cc, h)), stringsAsFactors = FALSE)
    ar$target_date <- as.Date(ar$target_date); ar <- ar[order(as.Date(ar$origin_date)), ]
    key <- paste(ar$origin_date, ar$target_date)
    ars <- read_al(file.path(fd, sprintf("ar_%s_h%02d_sd.csv", cc, h)), key)
    vp  <- load_vst_params(fd, cc, ar$origin_date); a <- vp$a; b <- vp$b
    y <- ar$y_actual; td <- ar$target_date; od <- as.Date(ar$origin_date)
    # ---- the models: point, nominal sd -------------------------------------
    M <- list(`AR benchmark` = list(fam = "AR", id = BENCH, point = ar[[BENCH]], sd = ars[[BENCH]]),
              `AR + gas`     = list(fam = "AR", id = "ar_dum_gas", point = ar$ar_dum_gas, sd = ars$ar_dum_gas))
    for (fam in names(FAMS)) {
      fc <- read_al(file.path(fd, sprintf("%s_%s_h%02d.csv", FAMS[[fam]], cc, h)), key)
      fs <- read_al(file.path(fd, sprintf("%s_%s_h%02d_sd.csv", FAMS[[fam]], cc, h)), key)
      for (role in c("best", "median")) {
        id <- SEL$model[SEL$h == h & SEL$family == fam & SEL$role == role]
        M[[sprintf("%s %s", role, fam)]] <- list(fam = fam, id = id, point = fc[[id]], sd = fs[[id]])
      }
    }
    # Dec 2026: forecast combinations are no longer reported (SPLIT_COMB=1 restores the R-MIDAS-L7 one)
    if (Sys.getenv("SPLIT_COMB", "0") == "1") {
      cb <- read_al(file.path(fd, sprintf("comb_r_midas_l7_%s_h%02d.csv", cc, h)), key)
      if (!is.null(cb)) M[["comb_eq R_MIDAS_L7"]] <- list(fam = "COMB_R_MIDAS_L7", id = "comb_eq", point = cb$comb_eq, sd = NULL)
    }
    # ---- errors and standardised errors ------------------------------------
    for (nm in names(M)) {
      m <- M[[nm]]
      m$e <- y - m$point                                   # EUR, actual minus forecast
      m$u <- vst_z(y, a, b) - vst_z(m$point, a, b)         # transformed scale
      if (!is.null(m$sd)) {
        st <- recal_sigma(m$point, m$sd, a, b, y, od, td, R = RECAL_WINDOW, Rmin = RECAL_MIN)
        m$s_recal <- as.numeric(st); m$s_nom <- m$sd
        m$logS <- dnorm(m$u / m$s_recal, log = TRUE) - log(m$s_recal) + vst_logjac(y, a, b)
        m$logS_nom <- dnorm(m$u / m$s_nom, log = TRUE) - log(m$s_nom) + vst_logjac(y, a, b)
      }
      M[[nm]] <- m
    }
    B <- M[["AR benchmark"]]
    for (pn in names(PERIODS)) {
      sel <- td >= PERIODS[[pn]][1] & td <= PERIODS[[pn]][2]
      for (nm in names(M)) {
        m <- M[[nm]]
        base <- data.frame(country = cc, h = h, period = pn, model = nm, family = m$fam, spec = m$id, stringsAsFactors = FALSE)
        # ---- point split, both scales --------------------------------------
        for (sc in c("eur", "tr")) {
          em <- if (sc == "eur") m$e else m$u; eb <- if (sc == "eur") B$e else B$u
          ok <- sel & is.finite(em) & is.finite(eb)
          if (sum(ok) < max(30L, 10L * h)) next
          sm <- split_mse(em[ok]); sb <- split_mse(eb[ok])
          chk <- c(chk, abs(sm["bias2"] + sm["var"] - sm["mse"]))
          dvar <- (em[ok] - sm["bias"])^2 - (eb[ok] - sb["bias"])^2
          tb <- ewc_t(em[ok]); tbd <- ewc_t(em[ok] - eb[ok]); tv <- ewc_t(dvar)
          iu <- iut_sq(em[ok], eb[ok])
          tbd_dm <- hac_t(em[ok] - eb[ok], h); tv_dm <- hac_t(dvar, h)     # old tests, for comparison
          P_rows[[length(P_rows) + 1L]] <- cbind(base, data.frame(scale = sc, n = sum(ok),
            mse = sm[["mse"]], bias = sm[["bias"]], bias2 = sm[["bias2"]], var = sm[["var"]],
            mse_bench = sb[["mse"]], bias_bench = sb[["bias"]], bias2_bench = sb[["bias2"]], var_bench = sb[["var"]],
            mse_ratio = sm[["mse"]] / sb[["mse"]], rmse_ratio = sqrt(sm[["mse"]] / sb[["mse"]]),
            bias2_share = sm[["bias2"]] / sb[["mse"]], var_share = sm[["var"]] / sb[["mse"]],
            d_mse = sm[["mse"]] - sb[["mse"]], d_bias2 = sm[["bias2"]] - sb[["bias2"]], d_var = sm[["var"]] - sb[["var"]],
            bias_t = tb[["t"]], bias_p = tb[["p"]], bias_diff_t = tbd[["t"]], bias_diff_p = tbd[["p"]],
            var_diff_t = tv[["t"]], var_diff_p = tv[["p"]],
            bias2_iut_p = iu[["p"]], bias2_t_sum = iu[["t_sum"]], bias2_dir = iu[["dir"]], ewc_nu = tv[["nu"]],
            bias_diff_p_dm = tbd_dm[["p"]], var_diff_p_dm = tv_dm[["p"]],
            stringsAsFactors = FALSE))
        }
        # ---- density split (rescaled and nominal sd), same rows -------------
        if (!is.null(m$sd) && nm != "AR benchmark") {
          ok <- sel & is.finite(m$u) & is.finite(B$u) & is.finite(m$s_recal) & is.finite(B$s_recal) & m$s_recal > 0 & B$s_recal > 0
          if (sum(ok) < max(30L, 10L * h)) next
          for (ver in c("recal", "nominal")) {
            sm_ <- if (ver == "recal") m$s_recal else m$s_nom; sb_ <- if (ver == "recal") B$s_recal else B$s_nom
            ls_m <- if (ver == "recal") m$logS else m$logS_nom; ls_b <- if (ver == "recal") B$logS else B$logS_nom
            sp <- split_logS(m$u[ok], sm_[ok], B$u[ok], sb_[ok])
            dls <- mean(ls_m[ok]) - mean(ls_b[ok])
            zm <- m$u[ok] / sm_[ok]; zb <- B$u[ok] / sb_[ok]
            ts <- hac_t(log(sb_[ok]) - log(sm_[ok]), h)                      # sharpness: unchanged (indicative)
            tl <- ewc_t(zm - zb); il <- iut_sq(zm, zb)                       # location: IUT on squared means
            tdp <- ewc_t((zm - mean(zm))^2 - (zb - mean(zb))^2)              # dispersion: EWC
            tl_dm <- hac_t(zm - zb, h); tdp_dm <- hac_t((zm - mean(zm))^2 - (zb - mean(zb))^2, h)
            tls <- hac_t(ls_m[ok] - ls_b[ok], h)                  # = logS_dm in density_eval.R
            # pipeline value for the same (h, period, model): logS_diff (recal) / nocal difference
            ref <- NA_real_
            if (!is.null(DENS)) {
              dr <- DENS[DENS$h == h & DENS$period == pn & DENS$model == m$id & DENS$family == m$fam, ]
              db <- DENS[DENS$h == h & DENS$period == pn & DENS$model == BENCH & DENS$family == "AR", ]
              if (nrow(dr) == 1L && nrow(db) == 1L)
                ref <- if (ver == "recal") dr$logS_diff else dr$logS_nocal_mean - db$logS_nocal_mean
            }
            D_rows[[length(D_rows) + 1L]] <- cbind(base, data.frame(sd = ver, n = sum(ok),
              first_date = format(min(td[ok])), logS = mean(ls_m[ok]), logS_bench = mean(ls_b[ok]), d_logS = dls,
              sharpness = sp[["sharpness"]], location = sp[["location"]], dispersion = sp[["dispersion"]],
              sum_parts = sum(sp[c("sharpness", "location", "dispersion")]),
              d_logS_pipeline = ref,
              mean_z = sp[["mean_z_m"]], var_z = sp[["var_z_m"]], mean_log_sd = sp[["mean_log_s_m"]],
              mean_z_bench = sp[["mean_z_b"]], var_z_bench = sp[["var_z_b"]], mean_log_sd_bench = sp[["mean_log_s_b"]],
              dlogS_t = tls[["t"]], dlogS_p = tls[["p"]],
              sharp_t = ts[["t"]], sharp_p = ts[["p"]], loc_t = tl[["t"]], loc_p = tl[["p"]],
              disp_t = tdp[["t"]], disp_p = tdp[["p"]],
              loc_iut_p = il[["p"]], loc_t_sum = il[["t_sum"]], loc_dir = il[["dir"]], ewc_nu = tdp[["nu"]],
              loc_p_dm = tl_dm[["p"]], disp_p_dm = tdp_dm[["p"]], stringsAsFactors = FALSE))
          }
        }
      }
    }
    # ---- rolling split at h = 28 (ordered by target date) --------------------
    if (h == max(HORIZONS)) {
      o <- order(td)
      for (nm in names(M)) {
        m <- M[[nm]]
        re <- roll_stats(m$e[o]); ru <- roll_stats(m$u[o])
        df <- data.frame(country = cc, h = h, model = nm, target_date = td[o],
                         bias_eur = re[, "mean"], sd_eur = re[, "sd"], bias_tr = ru[, "mean"], sd_tr = ru[, "sd"],
                         stringsAsFactors = FALSE)
        if (!is.null(m$sd)) {
          z <- (m$u / m$s_recal)[o]
          rl <- roll_stats(log(m$s_recal)[o]); rz <- roll_stats(z)
          df$mean_log_sd <- rl[, "mean"]; df$mean_z <- rz[, "mean"]; df$var_z <- rz[, "sd"]^2
        } else df$mean_log_sd <- df$mean_z <- df$var_z <- NA_real_
        ROLL[[nm]] <- df
      }
    }
    cat(sprintf("  h=%02d: %d models, point rows %d, density rows %d\n", h, length(M),
                sum(is.finite(B$e)), sum(is.finite(B$s_recal))))
  }
  Pd <- do.call(rbind, P_rows); Dd <- do.call(rbind, D_rows)
  write.csv(Pd, file.path(OUT, sprintf("split_point_%s.csv", cc)), row.names = FALSE)
  write.csv(Dd, file.path(OUT, sprintf("split_density_%s.csv", cc)), row.names = FALSE)
  RL <- do.call(rbind, ROLL); write.csv(RL, file.path(OUT, sprintf("split_rolling_%s_h28.csv", cc)), row.names = FALSE)

  # ---- checks -------------------------------------------------------------------
  Dd$gap_parts <- Dd$sum_parts - Dd$d_logS; Dd$gap_pipe <- Dd$d_logS - Dd$d_logS_pipeline
  lines <- c(sprintf("%s: max |bias^2 + var - MSE| = %.2e", cc, max(chk)),
             sprintf("%s: max |sharpness + location + dispersion - dlogS| = %.2e", cc, max(abs(Dd$gap_parts))),
             sprintf("%s: max |dlogS - density_eval (results_recal)| = %.2e over %d rows (rescaled), %.2e (nominal, *_nocal)", cc,
                     max(abs(Dd$gap_pipe[Dd$sd == "recal"]), na.rm = TRUE), sum(is.finite(Dd$gap_pipe[Dd$sd == "recal"])),
                     max(abs(Dd$gap_pipe[Dd$sd == "nominal"]), na.rm = TRUE)),
             sprintf("%s: density sample starts %s (h=1) .. %s (h=28); point sample starts %s", cc,
                     min(Dd$first_date[Dd$h == 1]), min(Dd$first_date[Dd$h == 28]), format(min(as.Date(RL$target_date)))))
  pp <- Pd[Pd$period == "full" & Pd$scale == "eur" & Pd$model != "AR benchmark", ]
  agree <- function(a, b) 100 * mean((a < 0.05) == (b < 0.05), na.rm = TRUE)
  lines <- c(lines, sprintf("%s: same 5%% decision, DM vs EWC (variance) %.0f%%; equal means vs IUT (bias^2) %.0f%%",
                            cc, agree(pp$var_diff_p_dm, pp$var_diff_p), agree(pp$bias_diff_p_dm, pp$bias2_iut_p)))
  writeLines(lines, file.path(OUT, sprintf("split_check_%s.txt", cc))); cat(paste0("  ", lines, collapse = "\n"), "\n")

  # ---- digest ------------------------------------------------------------------
  cat("\n  point split, full sample, EUR (model: RMSE ratio | bias^2 and var as shares of the benchmark MSE | p of the variance difference (EWC), p of bias^2 (IUT)):\n")
  for (h in c(7L, 28L)) for (nm in unique(Pd$model)) {
    g <- Pd[Pd$h == h & Pd$period == "full" & Pd$scale == "eur" & Pd$model == nm, ]
    if (nrow(g)) cat(sprintf("    h=%02d %-22s %.3f | %.3f + %.3f | p_var %.3f  p_bias2 %.3f  (bias %+.2f, p %.3f)\n", h, nm, g$rmse_ratio, g$bias2_share, g$var_share, g$var_diff_p, g$bias2_iut_p, g$bias, g$bias_p))
  }
  cat("\n  density split, full sample, rescaled sd (dlogS = sharpness + location + dispersion; var z, cov):\n")
  for (h in c(7L, 28L)) for (nm in unique(Dd$model)) {
    g <- Dd[Dd$h == h & Dd$period == "full" & Dd$sd == "recal" & Dd$model == nm, ]
    if (nrow(g)) cat(sprintf("    h=%02d %-22s %+.4f = %+.4f %+.4f %+.4f   var z %.3f (bench %.3f)\n", h, nm, g$d_logS, g$sharpness, g$location, g$dispersion, g$var_z, g$var_z_bench))
  }

  plot_split(cc, Pd, Dd, RL)
  invisible(NULL)
}
# SPLIT_PLOT_ONLY=1: redraw the figures from results_split/split_{point,density,rolling}_*.csv
if (Sys.getenv("SPLIT_PLOT_ONLY", "0") == "1") {
  for (cc in CCS) plot_split(cc, read.csv(file.path(OUT, sprintf("split_point_%s.csv", cc)), stringsAsFactors = FALSE),
                             read.csv(file.path(OUT, sprintf("split_density_%s.csv", cc)), stringsAsFactors = FALSE),
                             read.csv(file.path(OUT, sprintf("split_rolling_%s_h28.csv", cc)), stringsAsFactors = FALSE))
} else for (cc in CCS) run_country(cc)
cat("\nError split done:", OUT, "\n")
