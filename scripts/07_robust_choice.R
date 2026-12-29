# Project 6, step 7: a design that holds up across the scenarios.
#
# Step 5 chose the cheapest design on the base assumptions (excess of loss above 3 million). Step 6 showed that this choice
# fails the risk target under several other plausible assumptions. This step reads the step 6 results and looks for the
# cheapest design that meets the target in every single-assumption scenario (the base case and the combined adverse case
# are shown separately). It runs no simulation.
#
# Run from the project folder:
#   setwd("path/to/your/project/folder")
#   source("scripts/07_robust_choice.R")
# Needs output/06_all_designs_by_scenario.csv and output/06_sensitivities.csv from step 6.
# Output: output/step7_log.txt, output/07_robustness_table.csv and one PNG chart.

source("scripts/assumptions.R")
if (!dir.exists("output")) dir.create("output")
sink("output/step7_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  check_assumptions(A)
  for (f in c("output/06_all_designs_by_scenario.csv", "output/06_sensitivities.csv")) {
    if (!file.exists(f)) stop("Run step 6 first: ", f, " is missing.", call. = FALSE)
  }
  full <- read.csv("output/06_all_designs_by_scenario.csv", stringsAsFactors = FALSE)
  s6 <- read.csv("output/06_sensitivities.csv", stringsAsFactors = FALSE)
  target <- A$target_var_share
  scen <- unique(full$scenario)
  single <- setdiff(scen, c("Base case", "Combined adverse"))
  designs <- unique(full$design)
  cat("== 1. Setup ==\n")
  cat("Scenarios:", length(scen), "(", length(single), "single-assumption scenarios plus the base case and the combined adverse case )\n")
  cat("Designs:", length(designs), " Risk target: net 99.5% cost at most", target * 100, "% of the base-assumption premium\n")

  one <- function(d) {
    z <- full[full$design == d, ]
    zs <- z[z$scenario %in% single, ]
    base <- z[z$scenario == "Base case", ]
    comb <- z[z$scenario == "Combined adverse", ]
    data.frame(design = d, base_cost_pct = base$cost_share * 100, base_var_pct = base$var_share * 100,
               scenarios_met = sum(zs$var_share <= target), of = nrow(zs),
               worst_var_pct = max(zs$var_share) * 100, worst_cost_pct = max(zs$cost_share) * 100,
               combined_var_pct = comb$var_share * 100, stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, lapply(designs, one))
  tab <- tab[order(tab$base_cost_pct), ]
  cat("\n== 2. Each design across the", length(single), "single-assumption scenarios ==\n")
  print(data.frame(design = tab$design, base_cost_pct = round(tab$base_cost_pct, 2), base_var_pct = round(tab$base_var_pct, 1),
                   met = paste0(tab$scenarios_met, " of ", tab$of), worst_var_pct = round(tab$worst_var_pct, 1),
                   worst_cost_pct = round(tab$worst_cost_pct, 2), combined_var_pct = round(tab$combined_var_pct, 1)),
        row.names = FALSE, right = FALSE)
  write.csv(round(tab[, sapply(tab, is.numeric)], 3), "output/07_robustness_table.csv", row.names = FALSE)

  cat("\n== 3. The choice ==\n")
  step5 <- tab[tab$design == "Excess of loss 3m", ]
  robust_set <- tab[tab$scenarios_met == tab$of, ]
  if (nrow(robust_set) > 0) {
    pick <- robust_set[which.min(robust_set$base_cost_pct), ]
    cat("Cheapest design that meets the target in every single-assumption scenario:", pick$design, "\n")
  } else {
    pick <- tab[order(-tab$scenarios_met, tab$worst_var_pct), ][1, ]
    cat("No design meets the target in every scenario. The one that meets it most often:", pick$design, "\n")
  }
  desc <- function(p, label) {
    cat(label, ": ", p$design, " | base cost ", round(p$base_cost_pct, 2), "% of premium | meets the target in ", p$scenarios_met, " of ", p$of,
        " scenarios | worst net 99.5% cost ", round(p$worst_var_pct, 1), "% | worst cost ", round(p$worst_cost_pct, 2),
        "% | combined adverse case ", round(p$combined_var_pct, 1), "%\n", sep = "")
  }
  desc(step5, "Step 5 choice (best on the base assumptions)")
  desc(pick, "Robust choice")
  cat("Extra cost of the robust choice on the base assumptions:", round(pick$base_cost_pct - step5$base_cost_pct, 2), "% of premium (",
      round((pick$base_cost_pct / step5$base_cost_pct - 1) * 100), "% more than the step 5 choice)\n")
  cat("In the combined adverse case no design in this grid meets the target; the lowest net 99.5% cost is",
      round(min(tab$combined_var_pct), 1), "% of premium (", tab$design[which.min(tab$combined_var_pct)], ").\n")
  cat("A design that survives the single changes still does not make the combined adverse case safe, so that case needs capital or\n")
  cat("a different structure (for example more cover below the retention), not just a lower retention.\n")

  cat("\n== 4. Checks ==\n")
  cat("Every design appears in every scenario:", nrow(full) == length(designs) * length(scen), "\n")
  b3 <- full$var_share[full$design == "Excess of loss 3m" & full$scenario == "Base case"] * 100
  cat("Excess of loss 3m in the base case agrees with step 6:", abs(b3 - s6$xl_3m_var_pct[s6$scenario == "Base case"]) < 0.06, "\n")
  cat("The robust choice meets the target in at least as many scenarios as the step 5 choice:", pick$scenarios_met >= step5$scenarios_met, "\n")
  cheaper <- tab$base_cost_pct < pick$base_cost_pct
  cat("No cheaper design meets the target in every scenario:", all(tab$scenarios_met[cheaper] < tab$of[cheaper]), "\n")

  png("output/07_robustness.png", width = 1600, height = 1000, res = 150)
  par(mar = c(5, 5, 4, 2))
  plot(tab$base_cost_pct, tab$worst_var_pct, pch = 16, col = "grey60", xlab = "Expected cost on the base assumptions (% of premium)",
       ylab = "Worst net 99.5% cost across the single-assumption scenarios (% of premium)",
       main = "Cost against robustness for each design")
  abline(h = target * 100, lty = 2)
  points(step5$base_cost_pct, step5$worst_var_pct, pch = 18, col = "firebrick", cex = 2)
  points(pick$base_cost_pct, pick$worst_var_pct, pch = 15, col = "steelblue", cex = 1.8)
  legend("topright", legend = c("Designs", "Step 5 choice", "Robust choice", "Risk target"), pch = c(16, 18, 15, NA), lty = c(NA, NA, NA, 2),
         col = c("grey60", "firebrick", "steelblue", "black"))
  dev.off()

  cat("\nDone. Please send output/step7_log.txt and output/07_robustness.png.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
