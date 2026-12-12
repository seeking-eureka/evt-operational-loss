# Repeats the analysis on many fresh registers from the same generator, so each
# method's bias and spread can be measured instead of judged from one dataset.
#
# Reads  : params.yaml, data/sim_losses.csv.gz, data/oracle_truth.csv
# Writes : data/{sampling_study,sampling_summary,sampling_checks}.csv

if (!file.exists("_quarto.yml") || !file.exists("params.yaml")) {
  stop("Run this script from the repository root (the folder holding params.yaml).")
}

suppressMessages(library(tidyverse))
source("R/models.R")

params <- yaml::read_yaml("params.yaml")
a <- params$analysis
u <- a$threshold_eur
levels_p <- a$confidence_levels
ci_p <- 0.999   # level at which profile-interval coverage is checked

truth <- read_csv("data/oracle_truth.csv", show_col_types = FALSE) |>
  filter(quantity %in% c("VaR", "ES")) |>
  rename(measure = quantity, truth = value)
registers <- read_csv("data/sim_losses.csv.gz", show_col_types = FALSE)

one_dataset <- function(x, id) {
  y <- x[x > u] - u
  zeta <- length(y) / length(x)
  gpd <- fit_gpd(y)
  full <- fit_ln(x)
  trunc <- fit_ln_trunc(x, u)
  rows <- function(model, var, es) {
    tibble(dataset = id, model = model,
           measure = rep(c("VaR", "ES"), each = length(levels_p)),
           confidence_level = rep(levels_p, 2), estimate = c(var, es))
  }
  estimates <- bind_rows(
    rows("GPD",
         map_dbl(levels_p, \(p) gpd_var(p, u, gpd[["sigma"]], gpd[["xi"]], zeta)),
         map_dbl(levels_p, \(p) gpd_es(p, u, gpd[["sigma"]], gpd[["xi"]], zeta))),
    rows("LN-full", ln_var(levels_p, full), ln_es(levels_p, full)),
    # a truncated fit that does not converge is recorded as missing, not dropped
    rows("LN-trunc",
         if (attr(trunc, "converged")) ln_var(levels_p, trunc) else NA_real_ * levels_p,
         if (attr(trunc, "converged")) ln_es(levels_p, trunc) else NA_real_ * levels_p),
    rows("Historical simulation",
         map_dbl(levels_p, \(p) hist_var(x, p)), map_dbl(levels_p, \(p) hist_es(x, p)))
  )
  intervals <- map_dfr(c("VaR", "ES"), function(m) {
    ci <- gpd_profile_ci(y, u, zeta, ci_p, m, a$interval_level)
    tibble(dataset = id, measure = m, lo = ci[["lo"]], hi = ci[["hi"]])
  })
  list(estimates = estimates, intervals = intervals)
}

results <- imap(split(registers$net_loss_eur, registers$dataset),
                \(x, id) one_dataset(x, as.integer(id)))
estimates <- map_dfr(results, "estimates") |> arrange(dataset)
intervals <- map_dfr(results, "intervals") |> arrange(dataset)

scored <- estimates |>
  left_join(truth, join_by(measure, confidence_level)) |>
  mutate(ratio = estimate / truth)

summary_table <- scored |>
  summarise(
    truth = first(truth),
    n_ok = sum(is.finite(estimate)),
    q05 = quantile(estimate, 0.05, na.rm = TRUE),
    median = median(estimate, na.rm = TRUE),
    q95 = quantile(estimate, 0.95, na.rm = TRUE),
    share_below = mean(ratio < 1, na.rm = TRUE),
    share_within_25 = mean(abs(ratio - 1) <= 0.25, na.rm = TRUE),
    .by = c(model, measure, confidence_level)
  )

# How often the GPD comes out above each log-normal, and how often its 95%
# profile interval contains the true value
ordering <- estimates |>
  pivot_wider(names_from = model, values_from = estimate) |>
  summarise(
    gpd_above_ln_full = mean(GPD > `LN-full`, na.rm = TRUE),
    gpd_above_ln_trunc = mean(GPD > `LN-trunc`, na.rm = TRUE),
    .by = c(measure, confidence_level)
  )

coverage <- intervals |>
  left_join(truth |> filter(confidence_level == ci_p), join_by(measure)) |>
  summarise(
    covered = mean(lo <= truth & truth <= hi, na.rm = TRUE),
    missed_low = mean(hi < truth, na.rm = TRUE),
    n_intervals = sum(!is.na(lo) & !is.na(hi)),
    .by = c(measure, confidence_level)
  )

write_csv(scored |> select(dataset, model, measure, confidence_level, estimate), "data/sampling_study.csv")
write_csv(summary_table, "data/sampling_summary.csv")
write_csv(ordering |> left_join(coverage, join_by(measure, confidence_level)), "data/sampling_checks.csv")

print(summary_table, n = Inf, width = Inf)
print(ordering, width = Inf)
print(coverage)
