# Project 6, step 6: which conclusions survive a change in the assumptions?
#
# One assumption is changed at a time: the tail shape, the largest claim allowed, the uncertainty in the claim rate, the
# portfolio size and the reinsurer's risk load, plus one combined adverse case. For each scenario the gross losses are
# simulated again (with a faster method, checked against step 3 for the base case), a smaller grid of designs is priced and
# evaluated, and the cheapest design that meets the risk target is found.
#
# Risk is measured against the premium charged under the BASE assumptions (scaled for portfolio size), not against a
# premium recalculated for each scenario. This answers the question "what if the tail is heavier than we priced for?".
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/06_sensitivities.R")
# Needs the output files from steps 1 to 5 and the latest scripts/assumptions.R and scripts/functions.R. Takes a few minutes.
# Output: output/step6_log.txt, two CSV tables and two PNG charts.

source("scripts/assumptions.R")
source("scripts/functions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step6_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  fmt <- function(v) format(round(v), big.mark = ",")
  for (f in c("output/02_severity_model.rds", "data/freMTPL2sev_clean.csv", "output/03_gross_risk_measures.csv")) {
    if (!file.exists(f)) stop("Run the earlier steps first: ", f, " is missing.", call. = FALSE)
  }
  S2 <- readRDS("output/02_severity_model.rds")
  base_mod <- S2$model
  if (base_mod$u != A$threshold || base_mod$max_claim != A$max_claim) stop("The threshold or largest claim has changed since step 2. Re-run steps 2 to 5.", call. = FALSE)
  x <- read.csv("data/freMTPL2sev_clean.csv")$ClaimAmount
  y <- x[x > A$threshold] - A$threshold
  g3 <- read.csv("output/03_gross_risk_measures.csv")
  n_years <- A$n_sims
  base_py <- A$portfolio_policy_years
  base_premium <- S2$lambda * base_py * severity_mean(base_mod) / A$expected_loss_ratio

  # ---- the grid of designs used in every scenario ------------------------------------------------------------------
  money <- function(v) ifelse(v >= 1e6, paste0(v / 1e6, "m"), paste0(v / 1e3, "k"))
  qs_levels <- seq(0.10, 0.60, by = 0.10)
  rets <- c(100e3, 250e3, 500e3, 750e3, 1e6, 1.5e6, 2e6, 3e6, 4e6, 5e6)
  grid <- rbind(data.frame(name = "No reinsurance", qs = 0, xl_retention = NA, xl_limit = NA),
                data.frame(name = paste0("Quota share ", round(qs_levels * 100), "%"), qs = qs_levels, xl_retention = NA, xl_limit = NA),
                data.frame(name = paste0("Excess of loss ", money(rets)), qs = 0, xl_retention = rets, xl_limit = NA))
  grid$name <- as.character(grid$name)
  check_designs(grid, A)

  # ---- one scenario ---------------------------------------------------------------------------------------------------
  run_scenario <- function(label, xi = base_mod$xi, cap = A$max_claim, cv = A$frequency_cv, py = base_py, k = A$reins_risk_load) {
    sigma <- if (abs(xi - base_mod$xi) < 1e-12) base_mod$sigma else gpd_fit_fixed_xi(y, xi)
    mod <- make_severity(x, A$threshold, sigma, xi, cap)
    lam_total <- S2$lambda * py
    sim <- sim_gross_fast(n_years, lam_total, cv, mod, A$seed)
    prem_ref <- base_premium * py / base_py                       # premium charged at the base assumptions
    A2 <- A
    A2$reins_risk_load <- k
    ev <- eval_designs(grid, sim$S, sim$big, prem_ref, A2)
    tab <- ev$table
    meets <- tab$var_share <= A$target_var_share
    best <- if (any(meets)) tab[meets, ][which.min(tab$expected_cost[meets]), ] else NULL
    get <- function(nm) tab[tab$design == nm, ]
    r <- list(scenario = label, shape = xi, scale = sigma, mean_claims = mean(sim$S), exact_mean = lam_total * severity_mean(mod),
              gross_var = tab$var_share[1], tab = tab,
              best_design = if (is.null(best)) "none in the grid" else best$design,
              best_cost = if (is.null(best)) NA else best$cost_share,
              best_var = if (is.null(best)) NA else best$var_share,
              xl3m_var = get("Excess of loss 3m")$var_share, xl500_var = get("Excess of loss 500k")$var_share,
              qs50_var = get("Quota share 50%")$var_share,
              xl500_eff = (tab$var995[1] - get("Excess of loss 500k")$var995) / get("Excess of loss 500k")$expected_cost,
              qs50_eff = (tab$var995[1] - get("Quota share 50%")$var995) / get("Quota share 50%")$expected_cost,
              xl500_cost = get("Excess of loss 500k")$cost_share)
    r
  }

  b <- list()
  scenarios <- list(
    list(label = "Base case"),
    list(label = "Tail shape 0.5", xi = 0.5), list(label = "Tail shape 0.9", xi = 0.9), list(label = "Tail shape 1.0", xi = 1.0),
    list(label = "Largest claim 5m", cap = 5e6), list(label = "Largest claim 20m", cap = 20e6),
    list(label = "Claim-rate uncertainty 0%", cv = 0), list(label = "Claim-rate uncertainty 10%", cv = 0.10),
    list(label = "Portfolio 50,000", py = 50000), list(label = "Portfolio 200,000", py = 200000),
    list(label = "Reinsurer risk load 0.5", k = 0.5), list(label = "Reinsurer risk load 1.0", k = 1.0),
    list(label = "Combined adverse", xi = 0.9, cap = 20e6, cv = 0.10, k = 0.5))
  cat("== 1. Running", length(scenarios), "scenarios (", fmt(n_years), "simulated years each) ==\n")
  res <- lapply(scenarios, function(s) {
    cat("  ", s$label, "\n")
    do.call(run_scenario, s)
  })

  # ---- 2. Results ----------------------------------------------------------------------------------------------------------
  out <- do.call(rbind, lapply(res, function(r) data.frame(
    scenario = r$scenario, shape = round(r$shape, 3), scale = round(r$scale), mean_claims = round(r$mean_claims),
    gross_var_pct = round(r$gross_var * 100, 1), cheapest_design_meeting_target = r$best_design,
    its_cost_pct = round(r$best_cost * 100, 2), its_var_pct = round(r$best_var * 100, 1),
    xl_3m_var_pct = round(r$xl3m_var * 100, 1), xl_500k_var_pct = round(r$xl500_var * 100, 1),
    qs_50_var_pct = round(r$qs50_var * 100, 1), xl500_cost_pct = round(r$xl500_cost * 100, 2),
    xl500_reduction_per_cost = round(r$xl500_eff, 1), qs50_reduction_per_cost = round(r$qs50_eff, 1), stringsAsFactors = FALSE)))
  cat("\n== 2. Gross risk and the cheapest design that meets the target (net 99.5% cost at most",
      A$target_var_share * 100, "% of the base-assumption premium) ==\n")
  print(out[, c("scenario", "shape", "gross_var_pct", "cheapest_design_meeting_target", "its_cost_pct", "its_var_pct")], row.names = FALSE, right = FALSE)
  cat("\n== 3. How three reference designs hold up (net 99.5% cost, % of premium) ==\n")
  print(out[, c("scenario", "xl_3m_var_pct", "xl_500k_var_pct", "qs_50_var_pct", "xl500_cost_pct")], row.names = FALSE, right = FALSE)
  cat("\n== 4. Protection bought per unit of cost (reduction in the 99.5% cost divided by expected cost) ==\n")
  print(out[, c("scenario", "xl500_reduction_per_cost", "qs50_reduction_per_cost")], row.names = FALSE, right = FALSE)
  write.csv(out, "output/06_sensitivities.csv", row.names = FALSE)
  full <- do.call(rbind, lapply(res, function(r) cbind(scenario = r$scenario, r$tab[, c("design", "expected_cost", "var_share", "cost_share")])))
  write.csv(full, "output/06_all_designs_by_scenario.csv", row.names = FALSE)

  cat("\nWhat changes the answer: the tail shape and the cap change how big the largest claims can be, so they move the gross risk\n")
  cat("and the choice. The reinsurer's price changes the cost but not the protection. Portfolio size and claim-rate uncertainty\n")
  cat("change how much of the risk is spread rather than extreme.\n")

  # ---- 5. Checks ---------------------------------------------------------------------------------------------------------------
  cat("\n== 5. Checks ==\n")
  r0 <- res[[1]]
  g_var <- g3$amount[g3$measure == "Value at risk 99.5%"] / base_premium
  cat("Base case with the faster simulation: mean claims against the exact mean, ratio", round(r0$mean_claims / r0$exact_mean, 4),
      " within 1%:", abs(r0$mean_claims / r0$exact_mean - 1) < 0.01, "\n")
  cat("Base case gross 99.5% value at risk:", round(r0$gross_var * 100, 1), "% against", round(g_var * 100, 1),
      "% from step 3. Within 3 points:", abs(r0$gross_var - g_var) < 0.03, "\n")
  r4 <- if (file.exists("output/04_design_results.csv")) read.csv("output/04_design_results.csv", stringsAsFactors = FALSE) else NULL
  if (!is.null(r4)) {
    v4 <- r4$var995_share_of_premium[r4$design == "Excess of loss 500k"]
    cat("Excess of loss 500k, net 99.5% cost: ", round(r0$xl500_var * 100, 1), "% here against ", round(v4 * 100, 1),
        "% in step 4. Within 3 points: ", abs(r0$xl500_var - v4) < 0.03, "\n", sep = "")
  }
  gv <- sapply(res[c(2, 1, 3, 4)], function(r) r$gross_var)
  cat("Gross 99.5% risk rises with the tail shape (0.5, base, 0.9, 1.0):", all(diff(gv) > 0), "\n")
  cat("A larger claim-rate uncertainty raises the gross risk (0%, base, 10%):", all(diff(sapply(res[c(7, 1, 8)], function(r) r$gross_var)) > 0), "\n")
  cat("A larger portfolio has a lower relative 99.5% risk (50,000 against 200,000):", res[[10]]$gross_var < res[[9]]$gross_var, "\n")
  cat("A higher reinsurer risk load raises the cost of the same design (0.25, 0.5, 1.0):",
      all(diff(sapply(res[c(1, 11, 12)], function(r) r$xl500_cost)) > 0), "\n")
  cat("Mean claims agree with the exact mean in every scenario (within 1.5%):",
      all(sapply(res, function(r) abs(r$mean_claims / r$exact_mean - 1) < 0.015)), "\n")

  # ---- 6. Charts ------------------------------------------------------------------------------------------------------------------
  png("output/06_scenario_var.png", width = 1700, height = 1100, res = 150)
  par(mar = c(5, 14, 4, 2))
  ns <- nrow(out)
  yy <- rev(seq_len(ns))
  xr <- range(c(out$gross_var_pct, out$xl_3m_var_pct, out$xl_500k_var_pct, out$qs_50_var_pct), na.rm = TRUE)
  plot(out$gross_var_pct, yy, pch = 16, xlim = c(xr[1] - 3, xr[2] + 3), ylim = c(0.5, ns + 0.5), yaxt = "n",
       xlab = "Net 99.5% cost as % of the base-assumption premium", ylab = "", main = "Protection under different assumptions")
  axis(2, at = yy, labels = out$scenario, las = 1, cex.axis = 0.8)
  points(out$qs_50_var_pct, yy, pch = 17, col = "grey50")
  points(out$xl_500k_var_pct, yy, pch = 15, col = "steelblue")
  points(out$xl_3m_var_pct, yy, pch = 18, col = "firebrick", cex = 1.2)
  abline(v = A$target_var_share * 100, lty = 2)
  legend("bottomright", legend = c("No reinsurance", "Quota share 50%", "Excess of loss 500k", "Excess of loss 3m (step 5 choice)", "Risk target"),
         pch = c(16, 17, 15, 18, NA), lty = c(NA, NA, NA, NA, 2), col = c("black", "grey50", "steelblue", "firebrick", "black"), cex = 0.75)
  dev.off()

  png("output/06_scenario_cost.png", width = 1700, height = 1000, res = 150)
  par(mar = c(5, 14, 4, 2))
  cst <- out$its_cost_pct
  bp <- barplot(rev(ifelse(is.na(cst), 0, cst)), names.arg = rev(out$scenario), horiz = TRUE, las = 1, col = "grey70", cex.names = 0.8,
                xlim = c(0, max(cst, na.rm = TRUE) * 1.2), xlab = "Expected cost of the cheapest design that meets the target (% of premium)",
                main = "What the target costs under each set of assumptions")
  text(rev(ifelse(is.na(cst), 0, cst)), bp, labels = rev(ifelse(is.na(cst), "none meets", paste0(cst, "%"))), pos = 4, cex = 0.75)
  dev.off()

  cat("\nDone. Please send output/step6_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
