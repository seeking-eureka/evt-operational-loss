# Shared by every page: packages, data written by scripts/, formatting helpers
# and lookups. No model fitting happens here or on any page.

library(kableExtra)
library(knitr)
library(scales)
library(sessioninfo)
library(tidyverse)

source("scripts/brand.R")
params <- yaml::read_yaml("params.yaml")

read_data <- function(name) read_csv(file.path("data", name), show_col_types = FALSE)

register     <- read_data("loss_register.csv")
mep          <- read_data("threshold_diagnostics.csv")
gpd_params   <- read_data("gpd_fit.csv")
ln_params    <- read_data("lognormal_fits.csv")
capital      <- read_data("capital_comparison.csv")
exceedance   <- read_data("exceedance_rates.csv")
sensitivity  <- read_data("threshold_sensitivity.csv")
stability    <- read_data("stability_results.csv")
gof          <- read_data("gof_tests.csv")
aggregate_t  <- read_data("aggregate_capital.csv")
oracle       <- read_data("oracle_truth.csv")
sim          <- read_data("sampling_study.csv")
sim_summary  <- read_data("sampling_summary.csv")
sim_checks   <- read_data("sampling_checks.csv")

# ---- formatting ----
eur   <- label_currency(prefix = "€", accuracy = 1)
eur_k <- label_currency(prefix = "€", scale = 1e-3, suffix = "k", accuracy = 1)
eur_m <- label_currency(prefix = "€", scale = 1e-6, suffix = "m", accuracy = 0.01)
pct   <- label_percent(accuracy = 0.1)
pct0  <- label_percent(accuracy = 1)
num2  <- label_number(accuracy = 0.01)
level_label <- function(p) paste0(as.character(100 * p), "%")

# "12% above" / "7% below"
vs <- function(ratio) paste(pct0(abs(ratio - 1)), if (ratio >= 1) "above" else "below")

house_table <- function(x, ...) {
  kable(x, format = "html", ...) |>
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = TRUE, position = "left", font_size = 13)
}

# ---- lookups ----
par_value <- function(name) gpd_params$estimate[gpd_params$parameter == name]
par_se    <- function(name) gpd_params$std_error[gpd_params$parameter == name]
cap <- function(m, p) filter(capital, model == m, confidence_level == p)
agg <- function(m) filter(aggregate_t, model == m)
simq <- function(m, meas, p = 0.999) {
  filter(sim_summary, model == m, measure == meas, confidence_level == p)
}
chk <- function(meas, p = 0.999) filter(sim_checks, measure == meas, confidence_level == p)
exr <- function(m) exceedance$p_exceed_u[exceedance$model == m]
true_value <- function(q) oracle$value[oracle$quantity == q]

xi_hat <- par_value("shape_xi")
xi_se  <- par_se("shape_xi")
xi_ci  <- xi_hat + c(-1, 1) * qnorm(0.975) * xi_se
u      <- par_value("threshold_eur")
n_u    <- par_value("n_exceedances")
n_tot  <- par_value("n_total")
rate   <- par_value("events_per_year")
true_xi <- 1 / params$generator$tail_pareto_b

gpd999 <- cap("GPD", 0.999)
ln_models_999 <- map(set_names(c("LN-full", "LN-trunc")), \(m) cap(m, 0.999))
