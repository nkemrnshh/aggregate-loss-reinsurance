# Project 6, step 3: simulate the portfolio's total claims for a year, many times (gross of reinsurance).
#
# For each simulated year:
#   1. A claim-rate multiplier is drawn from a gamma distribution with mean 1 (its spread is the "uncertainty in the
#      claim rate" in scripts/assumptions.R). It stands for risks that hit the whole portfolio at once.
#   2. The number of claims is Poisson, with mean = claims per policy-year x portfolio policy-years x the multiplier.
#   3. Each claim size is drawn from the spliced severity model of step 2 (observed small claims, Generalised
#      Pareto tail, capped at the largest claim allowed).
#   4. The sizes are added up.
# Every claim above the threshold is kept in a table, because the excess-of-loss reinsurance in step 4 depends on
# individual large claims. Smaller claims only matter through the yearly total.
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/03_gross_simulation.R")
# Needs scripts/assumptions.R (the updated version with the expected loss ratio), scripts/functions.R and
# output/02_severity_model.rds. Takes a few minutes.
# Output: output/step3_log.txt, two CSV tables, output/03_gross_years.rds, output/03_large_claims.rds, two PNG charts.

source("scripts/assumptions.R")
source("scripts/functions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step3_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  fmt <- function(v) format(round(v), big.mark = ",")
  if (!file.exists("output/02_severity_model.rds")) stop("Run step 2 first: output/02_severity_model.rds is missing.", call. = FALSE)
  S2 <- readRDS("output/02_severity_model.rds")
  mod <- S2$model
  if (mod$u != A$threshold || mod$max_claim != A$max_claim) {
    stop("The threshold or the largest claim in scripts/assumptions.R has changed since step 2. Re-run step 2.", call. = FALSE)
  }
  lambda <- S2$lambda
  lam_total <- lambda * A$portfolio_policy_years
  cv <- A$frequency_cv

  # ---- 1. Exact moments of the model -------------------------------------------------------------------------
  cat("== 1. Exact mean and variance of the annual total under the model ==\n")
  p <- mod$p_u
  tail_m1 <- mod$u + gpd_trunc_mean(mod$m, mod$sigma, mod$xi)
  tail_m2 <- integrate(function(q) (mod$u + gpd_quantile(q, mod$sigma, mod$xi))^2, 0, mod$Fm,
                       subdivisions = 2000, rel.tol = 1e-8)$value / mod$Fm
  m1 <- (1 - p) * mean(mod$body) + p * tail_m1
  m2 <- (1 - p) * mean(mod$body^2) + p * tail_m2
  var_x <- m2 - m1^2
  en <- lam_total
  var_n <- en + cv^2 * en^2                           # negative binomial: Poisson with a gamma multiplier
  exact_mean <- en * m1
  exact_var <- en * var_x + var_n * m1^2
  premium <- exact_mean / A$expected_loss_ratio
  cat("Claims per year: mean", fmt(en), " standard deviation of the count:", fmt(sqrt(var_n)), "\n")
  cat("Mean claim:", fmt(m1), " standard deviation of a claim:", fmt(sqrt(var_x)), "\n")
  cat("Expected annual total:", fmt(exact_mean), " standard deviation:", fmt(sqrt(exact_var)),
      " CV:", round(sqrt(exact_var) / exact_mean, 3), "\n")
  cat("Premium implied by the expected loss ratio of", A$expected_loss_ratio * 100, "%:", fmt(premium), "\n")

  # ---- 2. Simulation -------------------------------------------------------------------------------------------------
  cat("\n== 2. Simulating", fmt(A$n_sims), "years of a portfolio of", fmt(A$portfolio_policy_years), "policy-years ==\n")
  set.seed(A$seed)
  batch <- 2000
  n_batches <- ceiling(A$n_sims / batch)
  years_list <- vector("list", n_batches)
  big_list <- vector("list", n_batches)
  done <- 0
  for (b in 1:n_batches) {
    m <- min(batch, A$n_sims - done)
    theta <- if (cv > 0) rgamma(m, shape = 1 / cv^2, scale = cv^2) else rep(1, m)
    N <- rpois(m, lam_total * theta)
    yr <- rep.int(seq_len(m), N)
    sev <- rsev(sum(N), mod)
    S <- as.numeric(rowsum(sev, yr)[, 1])
    idx <- sev > mod$u
    S_large <- numeric(m)
    if (any(idx)) {
      agg <- rowsum(sev[idx], yr[idx])
      S_large[as.integer(rownames(agg))] <- agg[, 1]
    }
    years_list[[b]] <- data.frame(year = done + seq_len(m), theta = theta, n_claims = N,
                                  n_large = tabulate(yr[idx], nbins = m), loss = S, loss_large = S_large)
    big_list[[b]] <- data.frame(year = done + yr[idx], amount = sev[idx])
    done <- done + m
    if (b %% 10 == 0 || b == n_batches) cat("  batch", b, "of", n_batches, "\n")
  }
  yrs <- do.call(rbind, years_list)
  big <- do.call(rbind, big_list)
  S <- yrs$loss
  cat("Large claims kept (above", fmt(mod$u), "):", fmt(nrow(big)), "\n")
  saveRDS(yrs, "output/03_gross_years.rds")
  saveRDS(big, "output/03_large_claims.rds")

  # ---- 3. Gross risk measures ----------------------------------------------------------------------------------------
  cat("\n== 3. Gross annual loss: risk measures ==\n")
  tvar <- function(pr) mean(S[S >= quantile(S, pr, names = FALSE)])
  ps <- c(0.5, 0.9, 0.95, 0.99, 0.995, 0.999)
  qv <- quantile(S, ps, names = FALSE)
  rows <- rbind(data.frame(measure = "Mean", amount = mean(S)),
                data.frame(measure = "Standard deviation", amount = sd(S)),
                data.frame(measure = paste0("Value at risk ", ps * 100, "%"), amount = qv),
                data.frame(measure = c("Tail value at risk 99%", "Tail value at risk 99.5%"), amount = c(tvar(0.99), tvar(0.995))))
  rows$multiple_of_mean <- round(rows$amount / mean(S), 3)
  rows$share_of_premium <- round(rows$amount / premium, 3)
  rows$amount <- round(rows$amount)
  print(rows, row.names = FALSE)
  write.csv(rows, "output/03_gross_risk_measures.csv", row.names = FALSE)
  cat("\nShare of the expected total that comes from claims above the threshold:", round(mean(yrs$loss_large) / mean(S), 3), "\n")
  cat("Average claims per year:", fmt(mean(yrs$n_claims)), " average large claims per year:", round(mean(yrs$n_large), 1), "\n")
  cat("Years in which the loss exceeds the premium:", round(mean(S > premium) * 100, 1), "%\n")

  # ---- 4. Checks ---------------------------------------------------------------------------------------------------------
  cat("\n== 4. Checks against the exact values ==\n")
  cat("Simulated mean", fmt(mean(S)), "against exact", fmt(exact_mean), ": ratio", round(mean(S) / exact_mean, 4),
      " within 1%:", abs(mean(S) / exact_mean - 1) < 0.01, "\n")
  cat("Simulated variance against exact: ratio", round(var(S) / exact_var, 3),
      " within 25% (heavy tail, so noisy):", abs(var(S) / exact_var - 1) < 0.25, "\n")
  cat("Average claims per year against exact: ratio", round(mean(yrs$n_claims) / en, 4),
      " within 0.5%:", abs(mean(yrs$n_claims) / en - 1) < 0.005, "\n")
  cat("Share of claims above the threshold:", round(sum(yrs$n_large) / sum(yrs$n_claims), 5), " model:", round(p, 5),
      " close:", abs(sum(yrs$n_large) / sum(yrs$n_claims) - p) < 0.0003, "\n")
  h1 <- S[1:(A$n_sims %/% 2)]
  h2 <- S[(A$n_sims %/% 2 + 1):A$n_sims]
  v1 <- quantile(h1, 0.995, names = FALSE)
  v2 <- quantile(h2, 0.995, names = FALSE)
  cat("99.5% value at risk in the two halves of the simulation:", fmt(v1), "and", fmt(v2),
      " differ by", round(abs(v1 / v2 - 1) * 100, 1), "% (within 10%:", abs(v1 / v2 - 1) < 0.10, ")\n")
  cat("Every simulated year has a positive total:", all(S > 0), "\n")
  cat("Largest single claim simulated:", fmt(max(big$amount)), " within the cap:", max(big$amount) <= A$max_claim, "\n")
  write.csv(data.frame(item = c("Exact mean", "Exact standard deviation", "Premium", "Simulated mean", "Simulated standard deviation"),
                       value = round(c(exact_mean, sqrt(exact_var), premium, mean(S), sd(S)))),
            "output/03_gross_summary.csv", row.names = FALSE)

  # ---- 5. Charts -----------------------------------------------------------------------------------------------------------
  png("output/03_gross_distribution.png", width = 1600, height = 1000, res = 150)
  hist(S / 1e6, breaks = 80, freq = FALSE, col = "grey85", border = "white",
       xlab = "Total claims in the year (millions, units as in the data)", ylab = "Density",
       main = "Simulated annual claims, before reinsurance")
  abline(v = mean(S) / 1e6, lwd = 2)
  abline(v = quantile(S, 0.995, names = FALSE) / 1e6, lty = 2, lwd = 2)
  abline(v = tvar(0.995) / 1e6, lty = 3, lwd = 2)
  abline(v = premium / 1e6, col = "grey40", lwd = 2)
  legend("topright", legend = c("Mean", "99.5% value at risk", "99.5% tail value at risk", "Premium"),
         lty = c(1, 2, 3, 1), lwd = 2, col = c("black", "black", "black", "grey40"))
  dev.off()

  png("output/03_exceedance_curve.png", width = 1600, height = 1000, res = 150)
  so <- sort(S, decreasing = TRUE)
  ex <- seq_along(so) / length(so)
  keep <- sort(unique(c(seq(1, length(so), by = 20), 1:200)))
  plot(so[keep] / 1e6, ex[keep], log = "y", type = "l", lwd = 2, xlab = "Total claims in the year (millions)",
       ylab = "Probability of exceeding (log scale)", main = "Exceedance curve: how often is a given loss exceeded?")
  abline(h = c(0.1, 0.01, 0.005), lty = 3)
  text(min(so) / 1e6 + 1.5, c(0.1, 0.01, 0.005), labels = c("1 in 10", "1 in 100", "1 in 200"), pos = 3, cex = 0.8)
  abline(v = premium / 1e6, col = "grey40", lwd = 2)
  dev.off()

  cat("\nDone. Please send output/step3_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
