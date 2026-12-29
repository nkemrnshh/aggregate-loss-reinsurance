# Project 6, step 5: choosing a reinsurance design.
#
# Step 4 compared eight designs. Here the search is widened to a grid of quota shares, excess-of-loss retentions,
# a few combinations and a few limited layers, all evaluated on the same simulated years and priced with the same
# assumptions. Then:
#   - the efficient designs are found (no other design is both cheaper and gives a lower net 99.5% cost);
#   - the cheapest design that meets the risk target in scripts/assumptions.R is chosen;
#   - because the 99.5% value comes from a simulation, a bootstrap over the simulated years shows how certain each
#     design's 99.5% figure is, and a second, more careful choice requires the target to be met with room to spare;
#   - a ladder shows the cheapest design for tighter and looser targets, i.e. the price of extra protection.
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/05_design_choice.R")
# Needs the output files from steps 2 to 4 and the latest scripts/assumptions.R and scripts/functions.R.
# Takes a few minutes. Output: output/step5_log.txt, two CSV tables and two PNG charts.

source("scripts/assumptions.R")
source("scripts/functions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step5_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  fmt <- function(v) format(round(v), big.mark = ",")
  for (f in c("output/02_severity_model.rds", "output/03_gross_years.rds", "output/03_large_claims.rds")) {
    if (!file.exists(f)) stop("Run the earlier steps first: ", f, " is missing.", call. = FALSE)
  }
  S2 <- readRDS("output/02_severity_model.rds")
  yrs <- readRDS("output/03_gross_years.rds")
  big <- readRDS("output/03_large_claims.rds")
  mod <- S2$model
  if (mod$u != A$threshold || mod$max_claim != A$max_claim) stop("The threshold or largest claim has changed since step 2. Re-run steps 2 to 4.", call. = FALSE)
  n <- nrow(yrs)
  S <- yrs$loss
  premium <- S2$lambda * A$portfolio_policy_years * severity_mean(mod) / A$expected_loss_ratio

  # ---- 1. The grid of designs --------------------------------------------------------------------------------------
  money <- function(v) ifelse(v >= 1e6, paste0(v / 1e6, "m"), paste0(v / 1e3, "k"))
  qs_levels <- seq(0.05, 0.60, by = 0.05)
  rets <- c(50e3, 75e3, 100e3, 150e3, 200e3, 250e3, 300e3, 400e3, 500e3, 600e3, 750e3, 1e6, 1.5e6, 2e6, 3e6, 4e6, 5e6)
  combo <- expand.grid(ret = c(250e3, 500e3, 1e6), q = c(0.10, 0.20, 0.30))
  lim <- data.frame(ret = c(250e3, 250e3, 250e3), lim = c(750e3, 2e6, 5e6))
  grid <- rbind(
    data.frame(name = "No reinsurance", qs = 0, xl_retention = NA, xl_limit = NA),
    data.frame(name = paste0("Quota share ", round(qs_levels * 100), "%"), qs = qs_levels, xl_retention = NA, xl_limit = NA),
    data.frame(name = paste0("Excess of loss ", money(rets)), qs = 0, xl_retention = rets, xl_limit = NA),
    data.frame(name = paste0("Excess of loss ", money(combo$ret), " + quota share ", round(combo$q * 100), "%"),
               qs = combo$q, xl_retention = combo$ret, xl_limit = NA),
    data.frame(name = paste0("Excess of loss ", money(lim$ret), ", limit ", money(lim$lim)), qs = 0,
               xl_retention = lim$ret, xl_limit = lim$lim))
  grid$name <- as.character(grid$name)
  check_designs(rbind(grid), A)
  cat("== 1. Designs evaluated:", nrow(grid), "==\n")
  cat("Quota shares from", min(qs_levels) * 100, "% to", max(qs_levels) * 100, "%; excess-of-loss retentions from",
      money(min(rets)), "to", money(max(rets)), "; combinations; and three limited layers.\n")
  cat("Pricing: expected recoveries x (1 +", A$reins_expense_load, ") +", A$reins_risk_load, "x standard deviation of recoveries.\n")
  cat("Risk target: net 99.5% cost at most", A$target_var_share * 100, "% of premium (", fmt(premium * A$target_var_share), ").\n")
  ev <- eval_designs(grid, S, big, premium, A)
  tab <- ev$table
  net <- ev$net

  # ---- 2. How certain is each design's 99.5% figure? ------------------------------------------------------------------
  cat("\n== 2. Uncertainty from simulating only", fmt(n), "years (bootstrap over years) ==\n")
  B_var <- 100
  set.seed(A$seed)
  boot <- t(sapply(1:B_var, function(b) {
    idx <- sample.int(n, replace = TRUE)
    apply(net[idx, , drop = FALSE], 2, quantile, probs = 0.995, names = FALSE)
  }))
  tab$var_lo <- apply(boot, 2, quantile, probs = 0.05, names = FALSE) / premium
  tab$var_hi <- apply(boot, 2, quantile, probs = 0.95, names = FALSE) / premium
  cat("Typical width of the 90% interval for the net 99.5% cost, as % of premium:",
      round(median(tab$var_hi - tab$var_lo) * 100, 1), "points (smaller for designs that remove the large claims, larger for gross)\n")
  cat("No reinsurance:", round(tab$var_share[1] * 100, 1), "% (90% interval", round(tab$var_lo[1] * 100, 1), "to", round(tab$var_hi[1] * 100, 1), ")\n")

  # ---- 3. Efficient designs -------------------------------------------------------------------------------------------------
  ord <- order(tab$expected_cost, tab$var995)
  efficient <- logical(nrow(tab))
  best <- Inf
  for (j in ord) {
    if (tab$var995[j] < best - 1e-6) {
      efficient[j] <- TRUE
      best <- tab$var995[j]
    }
  }
  tab$efficient <- efficient
  cat("\n== 3. Efficient designs (no cheaper design has a lower net 99.5% cost) ==\n")
  eff <- tab[efficient, ]
  eff <- eff[order(eff$expected_cost), ]
  print(data.frame(design = eff$design, expected_cost = round(eff$expected_cost), cost_pct_of_premium = round(eff$cost_share * 100, 2),
                   var_pct_of_premium = round(eff$var_share * 100, 1), net_sd = round(eff$net_sd)), row.names = FALSE, right = FALSE)

  # ---- 4. Choice against the target ---------------------------------------------------------------------------------------------
  cat("\n== 4. Cheapest design that meets the target ==\n")
  tab$meets <- tab$var_share <= A$target_var_share
  tab$meets_robust <- tab$var_hi <= A$target_var_share
  pick <- function(flag) {
    cand <- tab[flag, ]
    if (nrow(cand) == 0) return(NULL)
    cand[which.min(cand$expected_cost), ]
  }
  p1 <- pick(tab$meets)
  p2 <- pick(tab$meets_robust)
  show <- function(p, label) {
    if (is.null(p)) {
      cat(label, ": no design in the grid meets the target.\n")
    } else {
      cat(label, ": ", p$design, " | expected cost ", fmt(p$expected_cost), " (", round(p$cost_share * 100, 2), "% of premium) | net 99.5% cost ",
          round(p$var_share * 100, 1), "% of premium (90% interval ", round(p$var_lo * 100, 1), " to ", round(p$var_hi * 100, 1), ") | net SD ",
          fmt(p$net_sd), "\n", sep = "")
    }
  }
  show(p1, "Meets the target on the point estimate")
  show(p2, "Meets the target even at the upper end of the interval")
  cat("Designs meeting the target on the point estimate:", sum(tab$meets), "of", nrow(tab), "\n")

  # ---- 5. Ladder of targets: the price of extra protection ------------------------------------------------------------------------
  cat("\n== 5. Cheapest design for each target ==\n")
  targets <- c(1.05, 1.00, 0.95, 0.90, 0.85, 0.80)
  ladder <- do.call(rbind, lapply(targets, function(tg) {
    cand <- tab[tab$var_share <= tg, ]
    if (nrow(cand) == 0) return(data.frame(target_pct = tg * 100, design = "none in the grid", expected_cost = NA, cost_pct_of_premium = NA, var_pct_of_premium = NA))
    b <- cand[which.min(cand$expected_cost), ]
    data.frame(target_pct = tg * 100, design = b$design, expected_cost = round(b$expected_cost), cost_pct_of_premium = round(b$cost_share * 100, 2),
               var_pct_of_premium = round(b$var_share * 100, 1))
  }))
  print(ladder, row.names = FALSE, right = FALSE)
  cat("Each tighter target needs more reinsurance, so the cost rises as the target falls.\n")

  # ---- 6. Checks ---------------------------------------------------------------------------------------------------------------------
  cat("\n== 6. Checks ==\n")
  if (file.exists("output/04_design_results.csv")) {
    r4 <- read.csv("output/04_design_results.csv", stringsAsFactors = FALSE)
    common <- intersect(r4$design, tab$design)
    d <- sapply(common, function(nm) abs(r4$var995[r4$design == nm] - tab$var995[tab$design == nm]))
    cat("Designs shared with step 4:", length(common), "- net 99.5% costs agree:", all(d < 1), "\n")
  }
  cat("Interval contains the point estimate for every design:", all(tab$var_lo <= tab$var_share + 1e-9 & tab$var_hi >= tab$var_share - 1e-9), "\n")
  cat("Cost never falls as the target tightens:", all(diff(ladder$expected_cost[!is.na(ladder$expected_cost)]) >= -1e-6), "\n")
  cat("Efficient designs have lower net 99.5% cost as cost rises:", all(diff(eff$var995) < 0), "\n")
  half <- n %/% 2
  if (!is.null(p1)) {
    j <- which(tab$design == p1$design)
    h1 <- quantile(net[1:half, j], 0.995, names = FALSE) / premium
    h2 <- quantile(net[(half + 1):n, j], 0.995, names = FALSE) / premium
    cat("The chosen design in the two halves of the simulation:", round(h1 * 100, 1), "% and", round(h2 * 100, 1), "% of premium\n")
  }

  out <- tab
  num <- sapply(out, is.numeric)
  out[num] <- lapply(out[num], function(v) round(v, 4))
  write.csv(out, "output/05_design_grid.csv", row.names = FALSE)
  write.csv(ladder, "output/05_target_ladder.csv", row.names = FALSE)

  # ---- 7. Charts ------------------------------------------------------------------------------------------------------------------------
  png("output/05_frontier.png", width = 1600, height = 1000, res = 150)
  par(mar = c(5, 5, 4, 2))
  plot(tab$expected_cost / 1e6, tab$var_share * 100, pch = 16, col = "grey60", xlab = "Expected cost of reinsurance (millions)",
       ylab = "Net 99.5% cost as % of premium", main = "Cost and protection across all designs")
  fo <- tab[efficient, ]
  fo <- fo[order(fo$expected_cost), ]
  lines(fo$expected_cost / 1e6, fo$var_share * 100, lwd = 2)
  points(fo$expected_cost / 1e6, fo$var_share * 100, pch = 16)
  if (!is.null(p1)) points(p1$expected_cost / 1e6, p1$var_share * 100, pch = 1, cex = 2.5, lwd = 2)
  abline(h = A$target_var_share * 100, lty = 2)
  legend("topright", legend = c("All designs", "Efficient designs", "Cheapest design meeting the target", "Risk target"),
         pch = c(16, 16, 1, NA), lty = c(NA, 1, NA, 2), col = c("grey60", "black", "black", "black"))
  dev.off()

  png("output/05_retention_curves.png", width = 1600, height = 1200, res = 150)
  par(mfrow = c(2, 1), mar = c(4, 5, 3, 2))
  xl <- tab[tab$design %in% paste0("Excess of loss ", money(rets)), ]
  xl$ret <- rets[match(xl$design, paste0("Excess of loss ", money(rets)))]
  plot(xl$ret / 1e3, xl$var_share * 100, log = "x", type = "b", pch = 16, xlab = "", ylab = "Net 99.5% cost, % of premium",
       main = "Excess of loss (no limit): protection against retention")
  arrows(xl$ret / 1e3, xl$var_lo * 100, xl$ret / 1e3, xl$var_hi * 100, angle = 90, code = 3, length = 0.03)
  abline(h = A$target_var_share * 100, lty = 2)
  plot(xl$ret / 1e3, xl$cost_share * 100, log = "x", type = "b", pch = 16, xlab = "Retention (thousands, log scale)",
       ylab = "Expected cost, % of premium", main = "Excess of loss (no limit): cost against retention")
  dev.off()

  cat("\nDone. Please send output/step5_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
