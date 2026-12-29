# Project 6: aggregate loss simulation and reinsurance design.
# All inputs live here. Every script reads this file with source("scripts/assumptions.R").
# (Save it in your scripts folder under the name assumptions.R.)
#
# IMPORTANT: the claims come from the French motor data, but the portfolio size, the frequency uncertainty
# and the claim cap below are assumptions made for the exercise. Later steps add the reinsurance prices,
# which are also assumptions.

A <- list(
  # Portfolio
  portfolio_policy_years = 100000,  # Assumption. Size of the simulated portfolio in policy-years
  frequency_cv = 0.05,              # Assumption. Uncertainty in the claim rate itself (CV of a gamma multiplier)
  expected_loss_ratio = 0.70,       # Assumption. Premium = expected claims / this ratio (to express risk as a share of premium)
  # Severity
  threshold = 50000,                # Modelling choice. Above this, claim sizes follow a Generalised Pareto tail
  max_claim = 10000000,             # Assumption. Largest claim allowed (no claim above this is simulated)
  # Reinsurance pricing (Assumptions: market quotes are not public)
  reins_expense_load = 0.05,        # Assumption. Reinsurer's expenses, as a share of expected recoveries
  reins_risk_load = 0.25,           # Assumption. Reinsurer's risk charge, times the standard deviation of recoveries
  target_var_share = 1.00,          # Assumption. Risk target: net 99.5% cost (claims kept + reinsurance cost) at most this share of premium
  # Simulation
  n_sims = 100000,                  # Modelling choice. Simulated years
  seed = 2026,                      # Modelling choice
  n_boot = 1000,                    # Modelling choice. Bootstrap refits for the tail
  n_boot_threshold = 200            # Modelling choice. Bootstrap refits for each threshold in the stability table
)

# Reinsurance designs to compare. qs = share of the claims (after any excess of loss) ceded under a quota share.
# xl_retention and xl_limit describe a per-claim excess of loss (NA = none; a missing limit means no limit, up to the
# largest claim allowed). Retentions must be at or above the tail threshold, because only claims above it are kept.
designs <- data.frame(
  name = c("No reinsurance", "Quota share 30%", "Quota share 50%", "Excess of loss 100k", "Excess of loss 250k",
           "Excess of loss 500k", "Excess of loss 250k, limit 750k", "Excess of loss 250k + quota share 30%"),
  qs = c(0, 0.3, 0.5, 0, 0, 0, 0, 0.3),
  xl_retention = c(NA, NA, NA, 100000, 250000, 500000, 250000, 250000),
  xl_limit = c(NA, NA, NA, NA, NA, NA, 750000, NA),
  stringsAsFactors = FALSE)

need <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)

check_assumptions <- function(A) {
  need(A$portfolio_policy_years > 0, "Portfolio size must be above 0.")
  need(A$frequency_cv >= 0 && A$frequency_cv < 1, "Frequency CV must be from 0 up to (but not including) 1.")
  need(A$expected_loss_ratio > 0 && A$expected_loss_ratio < 1, "Expected loss ratio must be above 0 and below 1.")
  need(A$threshold > 0 && A$threshold < A$max_claim, "The threshold must be above 0 and below the largest claim.")
  need(A$reins_expense_load >= 0 && A$reins_risk_load >= 0, "Reinsurance loads cannot be negative.")
  need(A$target_var_share > 0, "The risk target must be above 0.")
  need(A$n_sims >= 1000, "Use at least 1,000 simulated years.")
  need(A$n_boot >= 100 && A$n_boot_threshold >= 50, "Use more bootstrap refits.")
  invisible(TRUE)
}

assumption_table <- function(A) {
  data.frame(
    item = c("Portfolio size (policy-years)", "Uncertainty in the claim rate (CV)", "Expected loss ratio", "Tail threshold",
             "Largest claim allowed", "Simulated years", "Random seed", "Bootstrap refits (main fit)",
             "Bootstrap refits (each threshold)"),
    value = as.character(c(A$portfolio_policy_years, A$frequency_cv, A$expected_loss_ratio, A$threshold, A$max_claim, A$n_sims, A$seed,
                           A$n_boot, A$n_boot_threshold)),
    basis = c("Assumption", "Assumption", "Assumption", "Modelling choice", "Assumption", "Modelling choice", "Modelling choice",
              "Modelling choice", "Modelling choice"),
    stringsAsFactors = FALSE)
}

check_designs <- function(designs, A) {
  need(all(designs$qs >= 0 & designs$qs < 1), "Quota share cessions must be from 0 up to (but not including) 1.")
  xl <- designs$xl_retention[!is.na(designs$xl_retention)]
  need(all(xl >= A$threshold), "Excess-of-loss retentions must be at or above the tail threshold.")
  need(all(xl < A$max_claim), "Excess-of-loss retentions must be below the largest claim allowed.")
  need(designs$name[1] == "No reinsurance" && designs$qs[1] == 0 && is.na(designs$xl_retention[1]),
       "The first design must be 'No reinsurance'.")
  invisible(TRUE)
}
