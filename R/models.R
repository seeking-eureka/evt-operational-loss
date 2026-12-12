# Fitting and tail-measure functions shared by the scripts and the tests.
# zeta is the share of losses above the threshold u (Nu / n).

gpd_nll <- function(par, y) {
  sigma <- par[1]
  xi <- par[2]
  if (sigma <= 0) return(1e10)
  if (abs(xi) < 1e-8) return(length(y) * log(sigma) + sum(y) / sigma)
  z <- 1 + xi * y / sigma
  if (any(z <= 0)) return(1e10)
  length(y) * log(sigma) + (1 / xi + 1) * sum(log(z))
}

# MLE on excesses y = x - u
fit_gpd <- function(y) {
  # parameterised on log(sigma) so the optimiser cannot step outside sigma > 0
  opt <- nlminb(
    c(log(mean(y)), 0.1),
    function(p) gpd_nll(c(exp(p[1]), p[2]), y),
    lower = c(-Inf, -0.9), upper = c(Inf, 2)
  )
  c(sigma = exp(opt$par[1]), xi = opt$par[2])
}

# parscale matters: with sigma in the tens of thousands of euros, unscaled
# finite differences return noise.
gpd_se <- function(fit, y) {
  hessian <- optimHess(fit, gpd_nll, y = y, control = list(parscale = c(fit[["sigma"]], 1)))
  setNames(sqrt(diag(solve(hessian))), names(fit))
}

gpd_cdf <- function(y, sigma, xi) {
  if (abs(xi) < 1e-8) return(-expm1(-y / sigma))
  1 - pmax(1 + xi * y / sigma, 0)^(-1 / xi)
}

gpd_q <- function(p, sigma, xi) {
  if (abs(xi) < 1e-8) return(-sigma * log1p(-p))
  sigma / xi * expm1(-xi * log1p(-p))
}

# (k^xi - 1) / xi, with its limit log(k) at xi = 0
box_cox <- function(k, xi) if (abs(xi) < 1e-8) log(k) else expm1(xi * log(k)) / xi

gpd_var <- function(p, u, sigma, xi, zeta) u + sigma * box_cox(zeta / (1 - p), xi)

gpd_es <- function(p, u, sigma, xi, zeta) {
  if (xi >= 1) return(Inf)
  (gpd_var(p, u, sigma, xi, zeta) + sigma - xi * u) / (1 - xi)
}

# Profile-likelihood interval for VaR or ES. The exceedance share zeta is held
# at its estimate, so the interval omits uncertainty about the exceedance rate.
gpd_profile_ci <- function(y, u, zeta, p, measure = c("VaR", "ES"), level = 0.95) {
  measure <- match.arg(measure)
  fit <- fit_gpd(y)
  k <- zeta / (1 - p)
  sigma_at <- function(target, xi) {
    if (measure == "VaR") (target - u) / box_cox(k, xi)
    else (target - u) * (1 - xi) / (box_cox(k, xi) + 1)
  }
  grid <- seq(-0.6, if (measure == "ES") 0.999 else 2, length.out = 161)
  profile_nll <- function(target) {
    f <- function(xi) gpd_nll(c(sigma_at(target, xi), xi), y)
    values <- vapply(grid, f, numeric(1))
    i <- which.min(values)
    best <- optimize(f, c(grid[max(i - 1, 1)], grid[min(i + 1, length(grid))]))
    min(best$objective, values[i])
  }
  measure_fun <- if (measure == "VaR") gpd_var else gpd_es
  estimate <- measure_fun(p, u, fit[["sigma"]], fit[["xi"]], zeta)
  cut <- gpd_nll(fit, y) + qchisq(level, 1) / 2
  g <- function(target) profile_nll(target) - cut

  bound <- function(direction) {
    step <- 0.05 * (estimate - u)
    inside <- estimate
    for (i in 1:60) {
      outside <- if (direction > 0) inside + step else max(inside - step, u + (inside - u) / 2)
      if (g(outside) > 0) {
        return(uniroot(g, sort(c(inside, outside)), tol = 1)$root)
      }
      inside <- outside
      step <- step * 1.5
    }
    NA_real_
  }
  c(lo = bound(-1), estimate = estimate, hi = bound(1))
}

# Log-normal, three ways ------------------------------------------------------

fit_ln <- function(x) {
  lx <- log(x)
  c(meanlog = mean(lx), sdlog = sqrt(mean((lx - mean(lx))^2)))
}

# Losses at or below u, with the likelihood conditioned on being at or below u:
# density f(x) / F(u)
fit_ln_trunc <- function(x, u) {
  lx <- log(x[x <= u])
  nll <- function(par) {
    mu <- par[1]
    s <- exp(par[2])
    -sum(dnorm(lx, mu, s, log = TRUE)) + length(lx) * pnorm(log(u), mu, s, log.p = TRUE)
  }
  start <- fit_ln(x[x <= u])
  opt <- nlminb(c(start[[1]], log(start[[2]])), nll,
                control = list(iter.max = 500, eval.max = 700))
  structure(c(meanlog = opt$par[1], sdlog = exp(opt$par[2])),
            converged = opt$convergence == 0)
}

ln_var <- function(p, fit) qlnorm(p, fit[[1]], fit[[2]])

ln_es <- function(p, fit) {
  exp(fit[[1]] + fit[[2]]^2 / 2) * pnorm(fit[[2]] - qnorm(p)) / (1 - p)
}

# Historical simulation -------------------------------------------------------

hist_var <- function(x, p) unname(quantile(x, p, type = 7))

hist_es <- function(x, p) mean(x[x >= hist_var(x, p)])

# Goodness of fit: distance between fitted CDF values and the uniform ----------

ad_stat <- function(z) {
  z <- pmin(pmax(sort(z), 1e-12), 1 - 1e-12)
  n <- length(z)
  -n - mean((2 * seq_len(n) - 1) * (log(z) + log1p(-rev(z))))
}

cvm_stat <- function(z) {
  n <- length(z)
  1 / (12 * n) + sum((sort(z) - (2 * seq_len(n) - 1) / (2 * n))^2)
}
