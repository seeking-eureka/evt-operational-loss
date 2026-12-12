library(testthat)

root <- normalizePath("../..")
source(file.path(root, "R/models.R"))

test_that("GPD fit agrees with evd::fpot", {
  set.seed(1)
  x <- 100 + gpd_q(runif(400), 50, 0.2)
  ours <- fit_gpd(x - 100)
  ref <- evd::fpot(x, threshold = 100, std.err = FALSE)$estimate
  expect_equal(ours[["sigma"]], ref[["scale"]], tolerance = 1e-3)
  expect_equal(ours[["xi"]], ref[["shape"]], tolerance = 1e-2)
})

test_that("VaR inverts the tail probability and ES matches numerical integration", {
  u <- 100; sigma <- 50; xi <- 0.2; zeta <- 0.15; p <- 0.999
  v <- gpd_var(p, u, sigma, xi, zeta)
  expect_equal(zeta * (1 - gpd_cdf(v - u, sigma, xi)), 1 - p)
  es <- integrate(function(s) gpd_var(s, u, sigma, xi, zeta), p, 1)$value / (1 - p)
  expect_equal(gpd_es(p, u, sigma, xi, zeta), es, tolerance = 1e-4)
})

test_that("truncated likelihood recovers parameters that the naive fit misses", {
  set.seed(2)
  x <- rlnorm(1e5, 9, 1.2)
  fit <- fit_ln_trunc(x, 20000)
  expect_equal(fit[["meanlog"]], 9, tolerance = 0.01)
  expect_equal(fit[["sdlog"]], 1.2, tolerance = 0.02)
  expect_lt(fit_ln(x[x <= 20000])[["sdlog"]], 1.0)
})

test_that("log-normal ES matches numerical integration", {
  fit <- c(9, 1.2)
  es <- integrate(function(s) ln_var(s, fit), 0.99, 1)$value / 0.01
  expect_equal(ln_es(0.99, fit), es, tolerance = 1e-4)
})

test_that("profile interval brackets the estimate", {
  set.seed(3)
  y <- gpd_q(runif(100), 50, 0.2)
  for (m in c("VaR", "ES")) {
    ci <- gpd_profile_ci(y, 100, 0.15, 0.999, m)
    expect_true(ci[["lo"]] < ci[["estimate"]] && ci[["estimate"]] < ci[["hi"]])
  }
})

test_that("goodness-of-fit statistics reject a clearly wrong distribution", {
  set.seed(4)
  expect_lt(ad_stat(runif(200)), 4)
  expect_gt(ad_stat(runif(200)^2), 10)
  expect_gt(cvm_stat(runif(200)^2), cvm_stat(runif(200)))
})

# Regression test: evd::fpot with default settings stops short of the optimum on
# losses of this size, which produced a wrong published shape estimate.
test_that("GPD fit and standard errors are unaffected by the currency unit", {
  set.seed(5)
  y <- gpd_q(runif(90), 33, 0.27)
  small <- fit_gpd(y)
  big <- fit_gpd(y * 1000)
  expect_equal(big[["xi"]], small[["xi"]], tolerance = 1e-5)
  expect_equal(big[["sigma"]], small[["sigma"]] * 1000, tolerance = 1e-5)
  se_small <- gpd_se(small, y)
  se_big <- gpd_se(big, y * 1000)
  expect_equal(se_big[["xi"]], se_small[["xi"]], tolerance = 1e-3)
})
