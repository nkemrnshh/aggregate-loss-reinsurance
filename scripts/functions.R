# Project 6: helper functions for the severity model. Read with source("scripts/functions.R").

# ---- Generalised Pareto distribution (for the excess over a threshold) -------------------------------
gpd_nll <- function(par, y) {                       # par = c(log scale, shape)
  sigma <- exp(par[1])
  xi <- par[2]
  z <- 1 + xi * y / sigma
  if (any(z <= 0)) return(1e10)
  if (abs(xi) < 1e-8) return(length(y) * log(sigma) + sum(y) / sigma)
  length(y) * log(sigma) + (1 + 1 / xi) * sum(log(z))
}

gpd_fit <- function(y) {
  best <- NULL
  starts <- list(c(log(mean(y)), 0.1), c(log(mean(y)), 0.5), c(log(median(y)), 0.8))
  for (s in starts) {
    o <- optim(s, gpd_nll, y = y, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-10))
    if (is.null(best) || o$value < best$value) best <- o
  }
  list(sigma = exp(best$par[1]), xi = best$par[2], nll = best$value)
}

gpd_cdf <- function(y, sigma, xi) {
  if (abs(xi) < 1e-8) return(1 - exp(-y / sigma))
  z <- 1 + xi * y / sigma
  ifelse(z <= 0, 1, 1 - z^(-1 / xi))
}

gpd_quantile <- function(p, sigma, xi) {
  if (abs(xi) < 1e-8) return(-sigma * log(1 - p))
  sigma / xi * ((1 - p)^(-xi) - 1)
}

# Mean of the excess, truncated at m (that is, the mean of Y given Y <= m)
gpd_trunc_mean <- function(m, sigma, xi) {
  if (abs(xi) > 1e-8 && abs(xi - 1) > 1e-6) {
    area <- sigma / (1 - xi) * (1 - (1 + xi * m / sigma)^(1 - 1 / xi))     # E[min(Y, m)], closed form
  } else {
    surv <- function(y) 1 - gpd_cdf(y, sigma, xi)
    area <- integrate(surv, 0, m, subdivisions = 1000)$value
  }
  Fm <- gpd_cdf(m, sigma, xi)
  (area - m * (1 - Fm)) / Fm
}

# ---- Spliced severity model: empirical body below the threshold, GPD tail above it -------------------
make_severity <- function(x, u, sigma, xi, max_claim) {
  m <- max_claim - u
  list(body = x[x <= u], u = u, p_u = mean(x > u), sigma = sigma, xi = xi, max_claim = max_claim,
       m = m, Fm = gpd_cdf(m, sigma, xi))
}

rsev <- function(n, mod) {
  in_tail <- runif(n) < mod$p_u
  out <- numeric(n)
  nb <- sum(!in_tail)
  if (nb > 0) out[!in_tail] <- sample(mod$body, nb, replace = TRUE)
  nt <- sum(in_tail)
  if (nt > 0) out[in_tail] <- mod$u + gpd_quantile(runif(nt) * mod$Fm, mod$sigma, mod$xi)
  out
}

severity_mean <- function(mod) {
  (1 - mod$p_u) * mean(mod$body) + mod$p_u * (mod$u + gpd_trunc_mean(mod$m, mod$sigma, mod$xi))
}

# ---- Reinsurance: recoveries, price and evaluation of designs -------------------------------------------------------
# Yearly recovery from a per-claim excess of loss, using the table of claims above the threshold
xol_by_year <- function(big, n, ret, limit) {
  lim <- if (is.na(limit)) Inf else limit
  r <- pmin(pmax(big$amount - ret, 0), lim)
  out <- numeric(n)
  idx <- r > 0
  if (any(idx)) {
    agg <- rowsum(r[idx], big$year[idx])
    out[as.integer(rownames(agg))] <- agg[, 1]
  }
  out
}

# Reinsurer's premium: expected recoveries x (1 + expense load) + risk load x standard deviation of recoveries
reins_price <- function(R, A) {
  if (all(R == 0)) 0 else mean(R) * (1 + A$reins_expense_load) + A$reins_risk_load * sd(R)
}

# Apply a table of designs (columns name, qs, xl_retention, xl_limit) to simulated yearly gross losses S
eval_designs <- function(designs, S, big, premium, A) {
  n <- length(S)
  nd <- nrow(designs)
  net <- matrix(0, n, nd, dimnames = list(NULL, designs$name))
  rows <- vector("list", nd)
  for (i in seq_len(nd)) {
    d <- designs[i, ]
    Rx <- if (is.na(d$xl_retention)) rep(0, n) else xol_by_year(big, n, d$xl_retention, d$xl_limit)
    Rq <- d$qs * (S - Rx)
    rec <- Rx + Rq
    pm <- reins_price(Rx, A) + reins_price(Rq, A)
    net[, i] <- S - rec + pm
    v <- quantile(net[, i], 0.995, names = FALSE)
    rows[[i]] <- data.frame(design = d$name, expected_recovery = mean(rec), reinsurance_premium = pm,
                            expected_cost = pm - mean(rec), net_mean = mean(net[, i]), net_sd = sd(net[, i]),
                            var995 = v, tvar995 = mean(net[, i][net[, i] >= v]), stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  tab$cost_share <- tab$expected_cost / premium
  tab$var_share <- tab$var995 / premium
  list(table = tab, net = net)
}

# ---- Sensitivity helpers ---------------------------------------------------------------------------------------------
# Fit the GPD scale for a given, fixed shape
gpd_fit_fixed_xi <- function(y, xi) {
  nll <- function(ls) {
    s <- exp(ls)
    z <- 1 + xi * y / s
    if (any(z <= 0)) return(1e10)
    length(y) * log(s) + (1 + 1 / xi) * sum(log(z))
  }
  exp(optimize(nll, interval = log(c(min(y) / 50, max(y) * 50)))$minimum)
}

# Faster version of the gross simulation: tail claims are simulated one by one, the many small claims are added
# up with a normal approximation (their count is in the thousands, so the approximation is very close).
sim_gross_fast <- function(n_years, lam_total, cv, mod, seed) {
  set.seed(seed)
  theta <- if (cv > 0) rgamma(n_years, shape = 1 / cv^2, scale = cv^2) else rep(1, n_years)
  n_tail <- rpois(n_years, lam_total * mod$p_u * theta)
  n_body <- rpois(n_years, lam_total * (1 - mod$p_u) * theta)
  body_sum <- pmax(n_body * mean(mod$body) + sqrt(n_body) * sd(mod$body) * rnorm(n_years), 0)
  tot <- sum(n_tail)
  amt <- mod$u + gpd_quantile(runif(tot) * mod$Fm, mod$sigma, mod$xi)
  yr <- rep.int(seq_len(n_years), n_tail)
  tail_sum <- numeric(n_years)
  if (tot > 0) {
    agg <- rowsum(amt, yr)
    tail_sum[as.integer(rownames(agg))] <- agg[, 1]
  }
  list(S = body_sum + tail_sum, big = data.frame(year = yr, amount = amt))
}
