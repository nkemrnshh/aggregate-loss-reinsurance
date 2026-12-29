# Project 6, step 2: the claim size model.
#
# Claims up to a threshold are resampled from the observed claims (the body has odd features, such as about
# 8,000 claims of exactly the same amount, that a smooth curve would miss). Claims above the threshold follow a
# Generalised Pareto distribution (GPD) fitted by maximum likelihood. Uncertainty in the tail is shown with a
# bootstrap, and the choice of threshold is checked across several values. The tail is truncated at the largest
# claim allowed in scripts/assumptions.R, because a GPD with a shape of 1 or more has no finite mean.
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/02_severity_model.R")
# Needs scripts/assumptions.R, scripts/functions.R and the cleaned data from step 1.
# Output: output/step2_log.txt, three CSV tables, output/02_severity_model.rds and three PNG charts.

source("scripts/assumptions.R")
source("scripts/functions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step2_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  fmt <- function(v) format(round(v), big.mark = ",")
  for (f in c("data/freMTPL2freq_clean.csv", "data/freMTPL2sev_clean.csv")) {
    if (!file.exists(f)) stop("Run step 1 first: ", f, " is missing.", call. = FALSE)
  }
  freq <- read.csv("data/freMTPL2freq_clean.csv")
  sev <- read.csv("data/freMTPL2sev_clean.csv")
  x <- sev$ClaimAmount
  u <- A$threshold

  # ---- 1. Frequency and the shape of the data ---------------------------------------------------------------
  cat("== 1. Frequency and exceedances ==\n")
  policy_years <- sum(freq$Exposure)
  lambda <- length(x) / policy_years
  cat("Claims:", fmt(length(x)), " policy-years:", fmt(policy_years), " claims per policy-year:", round(lambda, 4), "\n")
  y <- x[x > u] - u
  p_u <- mean(x > u)
  cat("Threshold:", fmt(u), " claims above it:", length(y), " share of claims:", round(p_u, 5), "\n")
  cat("Expected claims above the threshold per year in the simulated portfolio:",
      round(lambda * A$portfolio_policy_years * p_u, 1), "\n")

  # ---- 2. Tail fit and bootstrap ------------------------------------------------------------------------------
  cat("\n== 2. Generalised Pareto fit to the excesses over", fmt(u), "==\n")
  fit <- gpd_fit(y)
  cat("Shape (xi):", round(fit$xi, 3), " scale (sigma):", fmt(fit$sigma), " log-likelihood:", round(-fit$nll, 2), "\n")
  cat("The motor pricing project found a shape of about 0.72 on the same claims.\n")
  set.seed(A$seed)
  boot <- t(replicate(A$n_boot, {
    fb <- gpd_fit(sample(y, replace = TRUE))
    c(fb$xi, fb$sigma)
  }))
  colnames(boot) <- c("xi", "sigma")
  qx <- quantile(boot[, "xi"], c(0.05, 0.5, 0.95), names = FALSE)
  qs <- quantile(boot[, "sigma"], c(0.05, 0.5, 0.95), names = FALSE)
  cat("Bootstrap (", A$n_boot, " refits): shape 5th / 50th / 95th percentile: ", paste(round(qx, 3), collapse = " / "),
      "\n", sep = "")
  cat("                          scale 5th / 50th / 95th percentile: ", paste(fmt(qs), collapse = " / "), "\n", sep = "")
  cat("Refits with a shape of 1 or more (infinite mean):", sum(boot[, "xi"] >= 1), "of", A$n_boot, "\n")
  fit_tab <- data.frame(item = c("Shape", "Scale", "Shape, bootstrap 5th", "Shape, bootstrap 50th", "Shape, bootstrap 95th",
                                 "Scale, bootstrap 5th", "Scale, bootstrap 95th", "Share of refits with shape of 1 or more"),
                        value = round(c(fit$xi, fit$sigma, qx[1], qx[2], qx[3], qs[1], qs[3], mean(boot[, "xi"] >= 1)), 3))
  write.csv(fit_tab, "output/02_gpd_fit.csv", row.names = FALSE)

  # ---- 3. Threshold stability ----------------------------------------------------------------------------------
  cat("\n== 3. Does the shape depend on the threshold? ==\n")
  thr <- c(20000, 30000, 40000, 50000, 60000, 75000, 100000)
  thr_tab <- do.call(rbind, lapply(thr, function(t0) {
    yy <- x[x > t0] - t0
    ft <- gpd_fit(yy)
    bs <- replicate(A$n_boot_threshold, gpd_fit(sample(yy, replace = TRUE))$xi)
    data.frame(threshold = t0, exceedances = length(yy), shape = round(ft$xi, 3), scale = round(ft$sigma),
               shape_5th = round(quantile(bs, 0.05, names = FALSE), 3), shape_95th = round(quantile(bs, 0.95, names = FALSE), 3),
               mean_excess = round(mean(yy)))
  }))
  print(thr_tab, row.names = FALSE)
  write.csv(thr_tab, "output/02_threshold_stability.csv", row.names = FALSE)
  cat("Estimates that stay in a similar range across thresholds support the choice. Wide intervals at high thresholds\n")
  cat("show how little data the tail rests on.\n")

  # ---- 4. The spliced severity model ------------------------------------------------------------------------------
  cat("\n== 4. Spliced severity model ==\n")
  mod <- make_severity(x, u, fit$sigma, fit$xi, A$max_claim)
  cat("Body: the", fmt(length(mod$body)), "claims at or below the threshold, resampled.\n")
  cat("Tail: GPD above the threshold, truncated at", fmt(A$max_claim), "(share of the GPD below the cap:", round(mod$Fm, 5), ")\n")
  mean_model <- severity_mean(mod)
  cat("Mean claim from the model:", fmt(mean_model), " observed mean claim:", fmt(mean(x)),
      " ratio:", round(mean_model / mean(x), 3), "\n")
  cat("Claim cost per policy-year from the model:", round(lambda * mean_model, 1), " observed:",
      round(sum(x) / policy_years, 1), "\n")
  cat("The model can differ from the observed mean because the tail fit rests on", length(y), "claims.\n")

  # ---- 5. Checks by simulation --------------------------------------------------------------------------------------
  cat("\n== 5. Checks ==\n")
  set.seed(A$seed)
  draws <- rsev(2000000, mod)
  cat("Simulated mean claim:", fmt(mean(draws)), " exact mean of the model:", fmt(mean_model),
      " within 5%:", abs(mean(draws) / mean_model - 1) < 0.05, "\n")
  cat("Share of draws above the threshold:", round(mean(draws > u), 5), " model:", round(p_u, 5),
      " close:", abs(mean(draws > u) - p_u) < 0.0005, "\n")
  cat("Median of the draws:", fmt(median(draws)), " observed median:", fmt(median(x)), "\n")
  cat("99th percentile of the draws:", fmt(quantile(draws, 0.99)), " observed:", fmt(quantile(x, 0.99)), "\n")
  cat("Largest draw is within the cap:", max(draws) <= A$max_claim, "\n")
  cat("Every draw is positive:", all(draws > 0), "\n")

  saveRDS(list(lambda = lambda, policy_years = policy_years, n_claims = length(x), model = mod, fit = fit,
               boot = boot, thr_tab = thr_tab, mean_model = mean_model, observed_mean = mean(x)),
          "output/02_severity_model.rds")
  write.csv(data.frame(item = c("Claims per policy-year", "Claims above the threshold", "Share above the threshold",
                                "Shape", "Scale", "Mean claim (model)", "Mean claim (observed)"),
                       value = round(c(lambda, length(y), p_u, fit$xi, fit$sigma, mean_model, mean(x)), 5)),
            "output/02_severity_model_summary.csv", row.names = FALSE)

  # ---- 6. Charts ------------------------------------------------------------------------------------------------------
  png("output/02_gpd_qq.png", width = 1600, height = 1000, res = 150)
  ys <- sort(y)
  pp <- (seq_along(ys) - 0.5) / length(ys)
  theo <- gpd_quantile(pp, fit$sigma, fit$xi)
  plot(theo, ys, log = "xy", pch = 16, xlab = "Fitted GPD quantile (log scale)", ylab = "Observed excess over the threshold (log scale)",
       main = "Tail fit check: observed excesses against the fitted GPD")
  abline(0, 1, lty = 2)
  dev.off()

  png("output/02_mean_excess.png", width = 1600, height = 1000, res = 150)
  grid_u <- seq(5000, quantile(x, 0.9995), length.out = 80)
  grid_u <- grid_u[sapply(grid_u, function(t0) sum(x > t0)) >= 10]
  me <- sapply(grid_u, function(t0) mean(x[x > t0] - t0))
  plot(grid_u, me, type = "l", lwd = 2, xlab = "Threshold", ylab = "Mean excess over the threshold",
       main = "Mean excess plot (a rising line suggests a heavy tail)")
  abline(v = u, lty = 3)
  dev.off()

  png("output/02_threshold_stability.png", width = 1600, height = 1000, res = 150)
  plot(thr_tab$threshold, thr_tab$shape, type = "b", pch = 16, ylim = range(c(thr_tab$shape_5th, thr_tab$shape_95th)),
       xlab = "Threshold", ylab = "Estimated shape", main = "Tail shape at different thresholds (with bootstrap 90% interval)")
  arrows(thr_tab$threshold, thr_tab$shape_5th, thr_tab$threshold, thr_tab$shape_95th, angle = 90, code = 3, length = 0.05)
  abline(h = 1, lty = 2)
  abline(v = u, lty = 3)
  dev.off()

  cat("\nDone. Please send output/step2_log.txt and the three PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
