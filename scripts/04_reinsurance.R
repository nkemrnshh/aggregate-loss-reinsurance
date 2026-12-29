# Project 6, step 4: reinsurance designs applied to the simulated years.
#
# The designs are listed in scripts/assumptions.R. A design can have a per-claim excess of loss (the reinsurer pays the
# part of each claim above the retention, up to a limit if there is one) and a quota share (the reinsurer pays a fixed
# share of what is left). For every simulated year the script works out the recoveries, the reinsurance premium
# and the net result.
#
# Pricing (assumptions, because market quotes are not public): the reinsurance premium for each part is
#   expected recoveries x (1 + expense load) + risk load x standard deviation of the recoveries.
# So a layer that is volatile relative to its expected recoveries costs more than a stable one.
#
# Net cost of a year = claims the insurer keeps + the reinsurance premium. Everything is compared with no reinsurance.
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/04_reinsurance.R")
# Needs the output files from steps 2 and 3 and the updated scripts/assumptions.R.
# Output: output/step4_log.txt, output/04_design_results.csv, output/04_designs.rds and two PNG charts.

source("scripts/assumptions.R")
source("scripts/functions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step4_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  check_designs(designs, A)
  fmt <- function(v) format(round(v), big.mark = ",")
  for (f in c("output/02_severity_model.rds", "output/03_gross_years.rds", "output/03_large_claims.rds")) {
    if (!file.exists(f)) stop("Run the earlier steps first: ", f, " is missing.", call. = FALSE)
  }
  S2 <- readRDS("output/02_severity_model.rds")
  yrs <- readRDS("output/03_gross_years.rds")
  big <- readRDS("output/03_large_claims.rds")
  mod <- S2$model
  if (mod$u != A$threshold || mod$max_claim != A$max_claim) {
    stop("The threshold or the largest claim in scripts/assumptions.R has changed since step 2. Re-run steps 2 and 3.", call. = FALSE)
  }
  n <- nrow(yrs)
  S <- yrs$loss
  lam_total <- S2$lambda * A$portfolio_policy_years
  premium <- lam_total * severity_mean(mod) / A$expected_loss_ratio

  cat("== 1. Setup ==\n")
  cat("Simulated years:", fmt(n), " expected annual claims:", fmt(mean(S)), " premium:", fmt(premium), "\n")
  cat("Reinsurer's price = expected recoveries x (1 +", A$reins_expense_load, ") +", A$reins_risk_load, "x standard deviation of recoveries\n")
  cat("Risk target: net 99.5% cost (claims kept + reinsurance premium) at most", A$target_var_share * 100, "% of premium\n")

  # ---- recoveries ------------------------------------------------------------------------------------------------
  xol_by_year <- function(ret, limit) {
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
  xol_exact <- function(ret, limit) {                    # exact expected annual recovery under the severity model
    a <- ret - mod$u
    b <- min(a + (if (is.na(limit)) Inf else limit), mod$m)
    xi <- mod$xi
    sg <- mod$sigma
    area <- if (abs(xi - 1) > 1e-6 && abs(xi) > 1e-8) {
      sg / (xi - 1) * ((1 + xi * b / sg)^((xi - 1) / xi) - (1 + xi * a / sg)^((xi - 1) / xi))
    } else {
      integrate(function(y) (1 + xi * y / sg)^(-1 / xi), a, b)$value
    }
    s_m <- (1 + xi * mod$m / sg)^(-1 / xi)
    lam_total * mod$p_u * (area - (b - a) * s_m) / mod$Fm
  }
  price <- function(R) if (all(R == 0)) 0 else mean(R) * (1 + A$reins_expense_load) + A$reins_risk_load * sd(R)
  tvar <- function(x, p) mean(x[x >= quantile(x, p, names = FALSE)])

  nd <- nrow(designs)
  net_mat <- matrix(0, n, nd, dimnames = list(NULL, designs$name))
  rows <- vector("list", nd)
  checks <- list(qs_exact = TRUE, within_loss = TRUE, nonneg_margin = TRUE, limit_ok = TRUE)
  xol_ratio <- numeric(0)
  for (i in seq_len(nd)) {
    d <- designs[i, ]
    Rx <- if (is.na(d$xl_retention)) rep(0, n) else xol_by_year(d$xl_retention, d$xl_limit)
    Rq <- d$qs * (S - Rx)
    rec <- Rx + Rq
    pm <- price(Rx) + price(Rq)
    net <- S - rec + pm
    net_mat[, i] <- net
    cost <- pm - mean(rec)
    rows[[i]] <- data.frame(design = d$name, expected_recovery = mean(rec), reinsurance_premium = pm,
                            expected_cost = cost, cost_share_of_premium = cost / premium,
                            loading_on_recoveries = if (mean(rec) > 0) cost / mean(rec) else NA,
                            net_mean = mean(net), net_sd = sd(net), var995 = quantile(net, 0.995, names = FALSE),
                            var995_share_of_premium = quantile(net, 0.995, names = FALSE) / premium,
                            tvar995 = tvar(net, 0.995), years_above_premium = mean(net > premium))
    if (d$qs > 0 && is.na(d$xl_retention)) checks$qs_exact <- checks$qs_exact && max(abs(rec - d$qs * S)) < 1e-6
    checks$within_loss <- checks$within_loss && all(rec >= -1e-9) && all(rec <= S + 1e-6)
    checks$nonneg_margin <- checks$nonneg_margin && pm >= mean(rec) - 1e-6
    if (!is.na(d$xl_limit)) {
      checks$limit_ok <- checks$limit_ok && all(pmin(pmax(big$amount - d$xl_retention, 0), d$xl_limit) <= d$xl_limit)
    }
    if (!is.na(d$xl_retention)) xol_ratio <- c(xol_ratio, mean(Rx) / xol_exact(d$xl_retention, d$xl_limit))
  }
  res <- do.call(rbind, rows)
  gross <- res[1, ]
  res$var_reduction <- gross$var995 - res$var995
  res$reduction_per_cost <- ifelse(res$expected_cost > 0, res$var_reduction / res$expected_cost, NA)

  # ---- 2. Results ---------------------------------------------------------------------------------------------------
  cat("\n== 2. Cost and protection of each design ==\n")
  t1 <- data.frame(design = res$design, expected_recovery = round(res$expected_recovery),
                   reinsurance_premium = round(res$reinsurance_premium), expected_cost = round(res$expected_cost),
                   cost_pct_of_premium = round(res$cost_share_of_premium * 100, 2),
                   loading_pct = round(res$loading_on_recoveries * 100, 1))
  print(t1, row.names = FALSE, right = FALSE)
  cat("\n== 3. Net cost (claims kept + reinsurance premium) ==\n")
  t2 <- data.frame(design = res$design, mean = round(res$net_mean), sd = round(res$net_sd), var_99.5 = round(res$var995),
                   var_pct_of_premium = round(res$var995_share_of_premium * 100, 1), tvar_99.5 = round(res$tvar995),
                   var_reduction = round(res$var_reduction), reduction_per_cost = round(res$reduction_per_cost, 1),
                   years_above_premium_pct = round(res$years_above_premium * 100, 2))
  print(t2, row.names = FALSE, right = FALSE)
  write.csv(cbind(res[, 1, drop = FALSE], round(res[, -1], 4)), "output/04_design_results.csv", row.names = FALSE)
  meets <- res$var995_share_of_premium <= A$target_var_share
  cat("\nDesigns that meet the risk target (net 99.5% cost at most", A$target_var_share * 100, "% of premium):\n")
  cat(paste0("  ", res$design[meets], collapse = "\n"), "\n")
  cat("Gross (no reinsurance) 99.5% value at risk is", round(gross$var995_share_of_premium * 100, 1), "% of premium.\n")

  # ---- 4. Checks -----------------------------------------------------------------------------------------------------------
  cat("\n== 4. Checks ==\n")
  g3 <- if (file.exists("output/03_gross_risk_measures.csv")) read.csv("output/03_gross_risk_measures.csv") else NULL
  if (!is.null(g3)) {
    cat("No-reinsurance 99.5% value at risk agrees with step 3:",
        abs(gross$var995 - g3$amount[g3$measure == "Value at risk 99.5%"]) < 1, "\n")
  }
  cat("Simulated expected excess-of-loss recoveries against the exact values (ratios):", paste(round(xol_ratio, 3), collapse = ", "), "\n")
  cat("  all within 10%:", all(abs(xol_ratio - 1) < 0.10), "\n")
  cat("Quota share recoveries equal the share of the gross loss:", checks$qs_exact, "\n")
  cat("Recoveries are never negative or above the gross loss:", checks$within_loss, "\n")
  cat("Each premium is at least the expected recoveries:", checks$nonneg_margin, "\n")
  cat("Limited layers never pay more than their limit on a claim:", checks$limit_ok, "\n")

  saveRDS(list(net = net_mat, designs = designs, results = res, premium = premium, gross_loss = S), "output/04_designs.rds")

  # ---- 5. Charts --------------------------------------------------------------------------------------------------------------
  png("output/04_cost_vs_protection.png", width = 1600, height = 1000, res = 150)
  par(mar = c(5, 5, 4, 2))
  plot(res$expected_cost / 1e6, res$var995 / 1e6, pch = 16, cex = 1.3, xlim = c(0, max(res$expected_cost / 1e6) * 1.5),
       xlab = "Expected cost of reinsurance (millions)", ylab = "Net 99.5% cost: claims kept + reinsurance premium (millions)",
       main = "Cost against protection for each reinsurance design")
  text(res$expected_cost / 1e6, res$var995 / 1e6, labels = res$design, pos = 4, cex = 0.7)
  abline(h = A$target_var_share * premium / 1e6, lty = 2)
  legend("topright", legend = "Risk target", lty = 2)
  dev.off()

  png("output/04_var_by_design.png", width = 1600, height = 1000, res = 150)
  par(mar = c(5, 17, 4, 2))
  vals <- res$var995_share_of_premium * 100
  bp <- barplot(rev(vals), names.arg = rev(res$design), horiz = TRUE, las = 1, col = "grey70", xlim = c(0, max(vals) * 1.15),
                xlab = "Net 99.5% cost as % of premium", main = "Net 99.5% cost by design")
  text(rev(vals), bp, labels = paste0(round(rev(vals), 1), "%"), pos = 4, cex = 0.8)
  abline(v = A$target_var_share * 100, lty = 2)
  dev.off()

  cat("\nDone. Please send output/step4_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
