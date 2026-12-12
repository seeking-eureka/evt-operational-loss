# ==============================================================================
# compute_evt.R
# ------------------------------------------------------------------------------
# All model fitting on the loss register. index.qmd only reads the CSVs and PNGs
# written here (and by oracle_truth.py and sampling_study.R).
#
# Reads  : params.yaml, data/loss_register.csv, data/threshold_diagnostics.csv,
#          data/oracle_truth.csv
# Writes : data/{gpd_fit,lognormal_fits,capital_comparison,exceedance_rates,
#          threshold_sensitivity,stability_results,gof_tests,qq_pp_data,
#          return_level_data,aggregate_capital}.csv
#          output/{evt_diagnostic_panel,mep_stability_panel}.png
#
# Author : Patrick Lefler
# Project: The Tail You Cannot Fit
# ==============================================================================

if (!file.exists("_quarto.yml") || !file.exists("params.yaml")) {
  stop("Run this script from the repository root (the folder holding params.yaml).")
}

suppressMessages({
  library(tidyverse)
  library(scales)
  library(patchwork)
})
source("R/models.R")
source("scripts/brand.R")

params <- yaml::read_yaml("params.yaml")
a <- params$analysis
agg <- params$aggregate
levels_p <- a$confidence_levels
u <- a$threshold_eur
# YAML returns a list when a sequence mixes integers and decimals
return_periods <- unlist(a$return_periods_years)
dir.create("output", showWarnings = FALSE)

register <- read_csv("data/loss_register.csv", show_col_types = FALSE)
mep <- read_csv("data/threshold_diagnostics.csv", show_col_types = FALSE)
oracle <- read_csv("data/oracle_truth.csv", show_col_types = FALSE)

x <- register$net_loss_eur
stopifnot(length(x) > 0, !anyNA(x), all(x > 0))
n <- length(x)
y <- x[x > u] - u
n_u <- length(y)
zeta <- n_u / n
lambda <- n / params$generator$n_years   # loss events per year

# 1. GPD fit -------------------------------------------------------------------
gpd <- fit_gpd(y)
gpd_std <- gpd_se(gpd, y)
cat(sprintf("GPD u=%g Nu=%d xi=%.4f (SE %.4f) sigma=%.2f (SE %.2f)\n",
            u, n_u, gpd["xi"], gpd_std["xi"], gpd["sigma"], gpd_std["sigma"]))

write_csv(tibble(
  parameter = c("shape_xi", "scale_sigma", "threshold_eur", "n_exceedances", "n_total",
                "events_per_year", "tail_component_exceedances", "sample_max_eur"),
  estimate = c(gpd[["xi"]], gpd[["sigma"]], u, n_u, n, lambda,
               sum(register$component == "tail" & x > u), max(x)),
  std_error = c(gpd_std[["xi"]], gpd_std[["sigma"]], rep(NA, 6))
), "data/gpd_fit.csv")

# 2. Log-normal fits -----------------------------------------------------------
ln_full <- fit_ln(x)
ln_trunc <- fit_ln_trunc(x, u)
ln_naive <- fit_ln(x[x <= u])
stopifnot(attr(ln_trunc, "converged"))
ln_fits <- list("LN-full" = ln_full, "LN-trunc" = ln_trunc, "LN-naive" = ln_naive)

write_csv(tibble(
  model = names(ln_fits),
  meanlog = map_dbl(ln_fits, 1),
  sdlog = map_dbl(ln_fits, 2),
  n_fitted = c(n, n - n_u, n - n_u)
), "data/lognormal_fits.csv")

write_csv(tibble(
  model = c("Observed", names(ln_fits), "True (generator)"),
  p_exceed_u = c(zeta,
                 map_dbl(ln_fits, \(f) plnorm(u, f[[1]], f[[2]], lower.tail = FALSE)),
                 oracle$value[oracle$quantity == "p_exceed_u"])
), "data/exceedance_rates.csv")

# 3. VaR and ES with intervals --------------------------------------------------
q_lim <- c((1 - a$interval_level) / 2, 1 - (1 - a$interval_level) / 2)

measures <- function(fit_var, fit_es) c(map_dbl(levels_p, fit_var), map_dbl(levels_p, fit_es))

# Percentile bootstrap: `resample` returns one vector of VaRs then ESs
boot_table <- function(model, point, resample) {
  draws <- replicate(a$bootstrap_reps, resample())
  lim <- apply(draws, 1, quantile, probs = q_lim)
  k <- length(levels_p)
  tibble(
    model = model, confidence_level = levels_p,
    VaR = point[1:k], ES = point[k + 1:k],
    VaR_lo = lim[1, 1:k], VaR_hi = lim[2, 1:k],
    ES_lo = lim[1, k + 1:k], ES_hi = lim[2, k + 1:k]
  )
}

ln_measures <- function(f) measures(\(p) ln_var(p, f), \(p) ln_es(p, f))

set.seed(a$seed)
cap_full <- boot_table("LN-full", ln_measures(ln_full),
  function() ln_measures(fit_ln(rlnorm(n, ln_full[1], ln_full[2]))))

r_below_u <- function(m, f) qlnorm(runif(m) * plnorm(u, f[[1]], f[[2]]), f[[1]], f[[2]])

cap_trunc <- boot_table("LN-trunc", ln_measures(ln_trunc),
  function() ln_measures(fit_ln_trunc(r_below_u(n - n_u, ln_trunc), u)))

cap_naive <- boot_table("LN-naive", ln_measures(ln_naive),
  function() ln_measures(fit_ln(r_below_u(n - n_u, ln_trunc))))

hist_measures <- function(z) measures(\(p) hist_var(z, p), \(p) hist_es(z, p))
cap_hist <- boot_table("Historical simulation", hist_measures(x),
  function() hist_measures(sample(x, replace = TRUE)))

cap_gpd <- map_dfr(levels_p, function(p) {
  v <- gpd_profile_ci(y, u, zeta, p, "VaR", a$interval_level)
  e <- gpd_profile_ci(y, u, zeta, p, "ES", a$interval_level)
  tibble(model = "GPD", confidence_level = p,
         VaR = v[["estimate"]], ES = e[["estimate"]],
         VaR_lo = v[["lo"]], VaR_hi = v[["hi"]],
         ES_lo = e[["lo"]], ES_hi = e[["hi"]])
})

fitted_cap <- bind_rows(cap_gpd, cap_full, cap_trunc, cap_naive, cap_hist)
stopifnot("a confidence interval is missing" = !anyNA(fitted_cap))

truth <- oracle |>
  filter(quantity %in% c("VaR", "ES")) |>
  pivot_wider(names_from = quantity, values_from = value) |>
  mutate(model = "True (generator)")

capital <- bind_rows(fitted_cap, truth) |>
  left_join(truth |> select(confidence_level, VaR_true = VaR, ES_true = ES),
            join_by(confidence_level)) |>
  mutate(VaR_err = VaR / VaR_true - 1, ES_err = ES / ES_true - 1) |>
  select(model, confidence_level, VaR, ES, VaR_lo, VaR_hi, ES_lo, ES_hi, VaR_err, ES_err)

write_csv(capital, "data/capital_comparison.csv")
cat("\nSingle-event severity quantiles (ordering is reported, not assumed):\n")
capital |>
  arrange(confidence_level, desc(VaR)) |>
  select(confidence_level, model, VaR, VaR_lo, VaR_hi, ES, ES_lo, ES_hi) |>
  print(n = Inf, width = Inf)

# 4. Threshold sensitivity ------------------------------------------------------
sensitivity <- map_dfr(a$threshold_grid, function(th) {
  yy <- x[x > th] - th
  f <- fit_gpd(yy)
  se <- gpd_se(f, yy)
  z <- length(yy) / n
  tibble(
    threshold_eur = th, n_exceedances = length(yy),
    xi = f[["xi"]], xi_lo = f[["xi"]] - qnorm(q_lim[2]) * se[["xi"]],
    xi_hi = f[["xi"]] + qnorm(q_lim[2]) * se[["xi"]], sigma = f[["sigma"]],
    confidence_level = levels_p,
    VaR = map_dbl(levels_p, \(p) gpd_var(p, th, f[["sigma"]], f[["xi"]], z)),
    ES = map_dbl(levels_p, \(p) gpd_es(p, th, f[["sigma"]], f[["xi"]], z))
  )
})
write_csv(sensitivity, "data/threshold_sensitivity.csv")

stability <- map_dfr(mep$threshold_eur[mep$n_exceedances >= 30 & mep$n_exceedances <= 200], function(th) {
  yy <- x[x > th] - th
  f <- fit_gpd(yy)
  tibble(threshold_eur = th, n_exceedances = length(yy),
         xi = f[["xi"]], xi_se = gpd_se(f, yy)[["xi"]])
})
write_csv(stability, "data/stability_results.csv")

# 5. Goodness of fit, with parametric-bootstrap p-values and envelopes ----------
pos <- (seq_len(n_u) - 0.5) / n_u
z_obs <- gpd_cdf(sort(y), gpd["sigma"], gpd["xi"])

set.seed(a$seed + 1)
boot <- replicate(a$gof_reps, {
  sim <- sort(gpd_q(runif(n_u), gpd[["sigma"]], gpd[["xi"]]))
  f <- fit_gpd(sim)
  z <- gpd_cdf(sim, f[["sigma"]], f[["xi"]])
  list(ad = ad_stat(z), cvm = cvm_stat(z), q = sim, p = z)
}, simplify = FALSE)

gof <- tibble(
  test = c("Anderson-Darling", "Cramer-von Mises"),
  statistic = c(ad_stat(z_obs), cvm_stat(z_obs)),
  reps = a$gof_reps
) |>
  mutate(p_value = c(
    (1 + sum(map_dbl(boot, "ad") >= statistic[1])) / (1 + a$gof_reps),
    (1 + sum(map_dbl(boot, "cvm") >= statistic[2])) / (1 + a$gof_reps)
  ))
write_csv(gof, "data/gof_tests.csv")
print(gof)

envelope <- function(name) apply(do.call(cbind, map(boot, name)), 1, quantile, probs = q_lim)
q_env <- envelope("q")
p_env <- envelope("p")

qq_pp <- tibble(
  rank = seq_len(n_u),
  empirical_exceedance_eur = sort(y),
  model_quantile_eur = gpd_q(pos, gpd["sigma"], gpd["xi"]),
  quantile_lo = q_env[1, ], quantile_hi = q_env[2, ],
  empirical_prob = pos,
  model_prob = z_obs,
  # envelope for the empirical probability axis
  prob_lo = qbeta(q_lim[1], seq_len(n_u), n_u:1),
  prob_hi = qbeta(q_lim[2], seq_len(n_u), n_u:1)
)
write_csv(qq_pp, "data/qq_pp_data.csv")

# 6. Return levels, in years ----------------------------------------------------
return_levels <- map_dfr(return_periods, function(t_years) {
  p <- 1 - 1 / (lambda * t_years)
  ci <- gpd_profile_ci(y, u, zeta, p, "VaR", a$interval_level)
  tibble(return_period_years = t_years, return_level_eur = ci[["estimate"]],
         lo = ci[["lo"]], hi = ci[["hi"]])
})
stopifnot(!anyNA(return_levels))
write_csv(return_levels, "data/return_level_data.csv")

# 7. Annual aggregate loss ------------------------------------------------------
# Spliced severity: with probability zeta a GPD exceedance above u, otherwise a
# resampled observed loss at or below u.
body <- x[x <= u]
r_spliced <- function(m, f, z, body) {
  tail <- runif(m) < z
  out <- numeric(m)
  out[!tail] <- body[sample.int(length(body), sum(!tail), replace = TRUE)]
  out[tail] <- u + gpd_q(runif(sum(tail)), f[["sigma"]], f[["xi"]])
  out
}

simulate_aggregate <- function(r_severity, rate, years) {
  totals <- numeric(years)
  for (start in seq(1, years, by = 10000)) {
    idx <- start:min(start + 9999, years)
    k <- rpois(length(idx), rate)
    sums <- rowsum(r_severity(sum(k)), rep(seq_along(k), k), reorder = FALSE)
    totals[idx][k > 0] <- sums[, 1]
  }
  var <- unname(quantile(totals, agg$level))
  c(mean = mean(totals), VaR = var, ES = mean(totals[totals >= var]))
}

severities <- list(
  "Spliced GPD" = function(m) r_spliced(m, gpd, zeta, body),
  "LN-full" = function(m) rlnorm(m, ln_full[1], ln_full[2]),
  "LN-trunc" = function(m) rlnorm(m, ln_trunc[1], ln_trunc[2])
)
single_loss_p <- 1 - (1 - agg$level) / lambda
sla <- c(gpd_var(single_loss_p, u, gpd[["sigma"]], gpd[["xi"]], zeta),
         ln_var(single_loss_p, ln_full), ln_var(single_loss_p, ln_trunc))

set.seed(agg$seed)
point <- map(severities, \(r) simulate_aggregate(r, lambda, agg$years))

# Parameter uncertainty: refit on bootstrap data, then re-simulate. Includes
# uncertainty about the annual event rate and a small amount of simulation noise.
boot_agg <- replicate(agg$bootstrap_reps, {
  xb <- sample(x, replace = TRUE)
  yb <- xb[xb > u] - u
  fb <- fit_gpd(yb)
  body_b <- xb[xb <= u]
  full_b <- fit_ln(xb)
  trunc_b <- fit_ln_trunc(xb, u)
  rate_b <- rpois(1, n) / params$generator$n_years
  years <- agg$bootstrap_years
  out <- c(
    simulate_aggregate(function(m) r_spliced(m, fb, length(yb) / n, body_b), rate_b, years)[["VaR"]],
    simulate_aggregate(function(m) rlnorm(m, full_b[1], full_b[2]), rate_b, years)[["VaR"]],
    simulate_aggregate(function(m) rlnorm(m, trunc_b[1], trunc_b[2]), rate_b, years)[["VaR"]]
  )
  out
})
agg_lim <- apply(boot_agg, 1, quantile, probs = q_lim)

aggregate_table <- tibble(
  model = names(severities),
  confidence_level = agg$level,
  mean_annual_loss = map_dbl(point, "mean"),
  VaR = map_dbl(point, "VaR"), VaR_lo = agg_lim[1, ], VaR_hi = agg_lim[2, ],
  ES = map_dbl(point, "ES"),
  single_loss_approx = sla,
  # add the expected size of all the other losses in the year
  single_loss_mean_corrected = sla + map_dbl(point, "mean") * (lambda - 1) / lambda
) |>
  bind_rows(tibble(
    model = "True (generator)", confidence_level = agg$level,
    mean_annual_loss = oracle$value[oracle$quantity == "aggregate_mean"],
    VaR = oracle$value[oracle$quantity == "aggregate_VaR"],
    ES = oracle$value[oracle$quantity == "aggregate_ES"]
  ))
write_csv(aggregate_table, "data/aggregate_capital.csv")
print(aggregate_table, width = Inf)

# 8. Figures --------------------------------------------------------------------
eur_k <- label_currency(prefix = "€", scale = 1e-3, suffix = "k", accuracy = 1)
identity_line <- geom_abline(slope = 1, intercept = 0, color = brand$ink, linetype = "dashed")

p_prob <- ggplot(qq_pp, aes(model_prob, empirical_prob)) +
  geom_ribbon(aes(x = empirical_prob, ymin = prob_lo, ymax = prob_hi), fill = brand$fill) +
  identity_line +
  geom_point(color = brand$accent, size = 1.4) +
  labs(title = "Probability plot", x = "Fitted GPD", y = "Empirical") +
  theme_brand()

p_quant <- ggplot(qq_pp, aes(model_quantile_eur, empirical_exceedance_eur)) +
  geom_ribbon(aes(ymin = quantile_lo, ymax = quantile_hi), fill = brand$fill) +
  identity_line +
  geom_point(color = brand$accent, size = 1.4) +
  scale_x_continuous(labels = eur_k) +
  scale_y_continuous(labels = eur_k) +
  labs(title = "Quantile plot (excess over threshold)", x = "Fitted GPD", y = "Empirical") +
  theme_brand()

p_return <- ggplot(return_levels, aes(return_period_years, return_level_eur)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = brand$fill) +
  geom_line(color = brand$accent, linewidth = 0.8) +
  geom_point(color = brand$ink, size = 1.6) +
  scale_x_log10(breaks = return_periods, labels = return_periods) +
  scale_y_continuous(labels = eur_k) +
  labs(title = "Single-loss return level", x = "Return period (years, log scale)", y = NULL) +
  theme_brand()

dens <- tibble(x = seq(0, max(y) * 1.05, length.out = 300)) |>
  mutate(density = (1 / gpd[["sigma"]]) *
           (1 + gpd[["xi"]] * x / gpd[["sigma"]])^(-1 / gpd[["xi"]] - 1))

p_density <- ggplot() +
  geom_histogram(data = tibble(x = y), aes(x, after_stat(density)),
                 bins = 25, fill = brand$fill, color = brand$muted) +
  geom_line(data = dens, aes(x, density), color = brand$accent, linewidth = 1) +
  scale_x_continuous(labels = eur_k) +
  labs(title = "Exceedances and fitted density", x = "Excess over threshold", y = "Density") +
  theme_brand()

ggsave("output/evt_diagnostic_panel.png", (p_prob | p_quant) / (p_return | p_density),
       width = 10, height = 8, dpi = 300, bg = brand$white, device = ragg::agg_png)

vline <- geom_vline(xintercept = u, color = brand$ink, linetype = "dashed")

p_mep <- ggplot(mep, aes(threshold_eur, mean_excess_eur)) +
  geom_ribbon(aes(ymin = ci_lower_eur, ymax = ci_upper_eur), fill = brand$fill) +
  geom_line(color = brand$accent, linewidth = 0.8) +
  geom_point(color = brand$accent, size = 1) +
  vline +
  scale_x_continuous(labels = eur_k) +
  scale_y_continuous(labels = eur_k) +
  labs(title = "Mean excess", x = "Threshold", y = "Mean excess") +
  theme_brand()

p_stability <- ggplot(stability, aes(threshold_eur, xi)) +
  geom_ribbon(aes(ymin = xi - qnorm(q_lim[2]) * xi_se, ymax = xi + qnorm(q_lim[2]) * xi_se),
              fill = brand$fill) +
  geom_hline(yintercept = 0, color = brand$muted, linetype = "dotted") +
  geom_line(color = brand$accent, linewidth = 0.8) +
  geom_point(color = brand$accent, size = 1.4) +
  vline +
  scale_x_continuous(labels = eur_k) +
  labs(title = "Shape parameter stability", x = "Threshold", y = "Shape ξ") +
  theme_brand()

ggsave("output/mep_stability_panel.png", p_mep | p_stability,
       width = 10, height = 4.5, dpi = 300, bg = brand$white, device = ragg::agg_png)

cat("compute_evt.R complete\n")
