# Project 6, step 1: download and clean the French motor third-party liability data.
#
# The data are freMTPL2freq (one row per policy) and freMTPL2sev (one row per claim) from the CASdatasets
# package (Dutang and Charpentier), taken from the Hugging Face copy mabilton/fremtpl2 (listed as GPL-2.0).
# The same three cleaning rules are used as in the motor pricing project:
#   1. Claims with no matching policy are removed.
#   2. The claim count of each policy is set to the number of rows in the claim file for that policy.
#   3. Exposure is capped at one year.
# The cleaned files stay on your computer in the data folder. Do not upload the data folder to GitHub.
#
# Run from the project folder (forward slashes work on Windows):
#   setwd("path/to/your/project/folder")
#   source("scripts/01_download_clean.R")
# Output: output/step1_log.txt, two CSV summaries, output/01_data_note.md, output/01_severity_tail.png,
#   data/freMTPL2freq_clean.csv and data/freMTPL2sev_clean.csv.

for (d in c("data", "output")) if (!dir.exists(d)) dir.create(d)
sink("output/step1_log.txt", split = TRUE)
options(scipen = 10, timeout = 600)

tryCatch({
  fmt <- function(v) format(round(v), big.mark = ",")
  freq_path <- "data/freMTPL2freq.csv"
  sev_path <- "data/freMTPL2sev.csv"
  repo <- "mabilton/fremtpl2"

  # ---- 1. Get the files -------------------------------------------------------------------------------
  cat("== 1. Download ==\n")
  if (file.exists(freq_path) && file.exists(sev_path)) {
    cat("Both files are already in the data folder, so nothing is downloaded.\n")
  } else {
    files <- tryCatch({
      txt <- paste(readLines(paste0("https://huggingface.co/api/datasets/", repo), warn = FALSE), collapse = "")
      m <- regmatches(txt, gregexpr('"rfilename":\\s*"[^"]+"', txt))[[1]]
      sub('"rfilename":\\s*"([^"]+)"', "\\1", m)
    }, error = function(e) character(0))
    manual <- paste0("Open https://huggingface.co/datasets/", repo, ", go to 'Files and versions', download the frequency and ",
                     "severity CSV files, save them in the data folder as freMTPL2freq.csv and freMTPL2sev.csv, then run this script again.")
    if (length(files) == 0) stop("Could not list the files automatically. ", manual, call. = FALSE)
    cat("Files listed in the repository:", paste(files, collapse = ", "), "\n")
    pick <- function(word) {
      hit <- files[grepl(word, files, ignore.case = TRUE) & grepl("\\.csv$", files, ignore.case = TRUE)]
      if (length(hit) == 0) NA_character_ else hit[1]
    }
    f_freq <- pick("freq")
    f_sev <- pick("sev")
    if (is.na(f_freq) || is.na(f_sev)) stop("The repository has no CSV files with 'freq' and 'sev' in their names. ", manual, call. = FALSE)
    cat("Downloading", f_freq, "and", f_sev, "...\n")
    download.file(paste0("https://huggingface.co/datasets/", repo, "/resolve/main/", URLencode(f_freq)), freq_path, mode = "wb", quiet = TRUE)
    download.file(paste0("https://huggingface.co/datasets/", repo, "/resolve/main/", URLencode(f_sev)), sev_path, mode = "wb", quiet = TRUE)
    cat("Saved to", freq_path, "and", sev_path, "\n")
  }

  # ---- 2. Read and check ------------------------------------------------------------------------------
  cat("\n== 2. Read and check ==\n")
  freq <- read.csv(freq_path, stringsAsFactors = FALSE)
  sev <- read.csv(sev_path, stringsAsFactors = FALSE)
  need_f <- c("IDpol", "ClaimNb", "Exposure")
  need_s <- c("IDpol", "ClaimAmount")
  if (!all(need_f %in% names(freq))) {
    stop("The frequency file is missing columns. Found: ", paste(names(freq), collapse = ", "), call. = FALSE)
  }
  if (!all(need_s %in% names(sev))) {
    stop("The severity file is missing columns. Found: ", paste(names(sev), collapse = ", "), call. = FALSE)
  }
  cat("Frequency file:", fmt(nrow(freq)), "policies (the motor pricing project had 678,013). Columns:",
      paste(names(freq), collapse = ", "), "\n")
  cat("Severity file:", fmt(nrow(sev)), "claims (the motor pricing project had 26,639). Columns:",
      paste(names(sev), collapse = ", "), "\n")
  cat("Duplicate policy IDs in the frequency file:", sum(duplicated(freq$IDpol)), "\n")
  cat("Missing values in IDpol, ClaimNb, Exposure:", sum(is.na(freq$IDpol)), sum(is.na(freq$ClaimNb)), sum(is.na(freq$Exposure)), "\n")
  cat("Missing values in the claim file (IDpol, ClaimAmount):", sum(is.na(sev$IDpol)), sum(is.na(sev$ClaimAmount)), "\n")
  cat("Claim amounts of zero or below:", sum(sev$ClaimAmount <= 0, na.rm = TRUE), "\n")
  cat("Exposure range:", round(min(freq$Exposure), 4), "to", round(max(freq$Exposure), 4), "\n")
  if (anyNA(freq[, need_f]) || anyNA(sev[, need_s])) stop("Missing values in the columns this project needs.", call. = FALSE)

  # ---- 3. Cleaning rules ---------------------------------------------------------------------------------
  cat("\n== 3. Cleaning ==\n")
  claims_before <- nrow(sev)
  orphan <- is.na(match(sev$IDpol, freq$IDpol))
  sev <- sev[!orphan, ]
  cat("Rule 1. Claims with no matching policy removed:", sum(orphan), "(26,639 to 26,444 in the motor pricing project)\n")
  cat("        Claims kept:", fmt(nrow(sev)), "\n")

  pos <- match(sev$IDpol, freq$IDpol)
  cnt <- tabulate(pos, nbins = nrow(freq))
  freq$ClaimNb_raw <- freq$ClaimNb
  changed <- sum(cnt != freq$ClaimNb_raw)
  freq$ClaimNb <- cnt
  expo_raw <- sum(freq$Exposure)
  cat("Rule 2. Claim count set to the number of claim rows. Policies changed:", fmt(changed),
      "(9,117 before). Total claims in the policy file:", fmt(sum(freq$ClaimNb_raw)), "to", fmt(sum(freq$ClaimNb)),
      "(36,102 to 26,444 before)\n")
  freq$Exposure_raw <- freq$Exposure
  over <- sum(freq$Exposure > 1)
  freq$Exposure <- pmin(freq$Exposure, 1)
  cat("Rule 3. Exposure capped at 1. Policies capped:", fmt(over), "(1,224 before). Policy-years:",
      fmt(expo_raw), "to", fmt(sum(freq$Exposure)), "(358,499 to 358,360 before)\n")
  freq_before <- sum(freq$ClaimNb_raw) / expo_raw
  freq_after <- sum(freq$ClaimNb) / sum(freq$Exposure)
  cat("Claim frequency per policy-year:", round(freq_before, 4), "to", round(freq_after, 4), "(0.1007 to 0.0738 before)\n")

  cleaning <- data.frame(item = c("Policies", "Claims in the claim file (raw)", "Claims with no matching policy (removed)",
                                  "Claims kept", "Policies whose claim count changed", "Total claims in the policy file (raw)",
                                  "Policies with exposure above 1 (capped)", "Policy-years before capping", "Policy-years after capping",
                                  "Frequency per policy-year before cleaning", "Frequency per policy-year after cleaning"),
                         value = c(nrow(freq), claims_before, sum(orphan), nrow(sev), changed, sum(freq$ClaimNb_raw), over,
                                   round(expo_raw, 1), round(sum(freq$Exposure), 1), round(freq_before, 4), round(freq_after, 4)))
  write.csv(cleaning, "output/01_cleaning_summary.csv", row.names = FALSE)

  # ---- 4. Claim counts --------------------------------------------------------------------------------------
  cat("\n== 4. Claim counts per policy (after cleaning) ==\n")
  ct <- table(factor(pmin(freq$ClaimNb, 3), levels = 0:3, labels = c("0", "1", "2", "3 or more")))
  print(data.frame(claims = names(ct), policies = as.vector(ct), share = round(as.vector(ct) / nrow(freq), 4)), row.names = FALSE)

  # ---- 5. Claim sizes ---------------------------------------------------------------------------------------
  cat("\n== 5. Claim sizes (amounts are in the data's currency units, which the source does not state) ==\n")
  a <- sev$ClaimAmount
  qs <- quantile(a, c(0.5, 0.9, 0.99, 0.999), names = FALSE)
  total_cost <- sum(a)
  big <- a > 100000
  sev_tab <- data.frame(item = c("Claims", "Mean claim", "Median claim", "90th percentile", "99th percentile", "99.9th percentile",
                                 "Largest claim", "Claims above 50,000", "Claims above 100,000", "Share of cost from claims above 100,000",
                                 "Total claim cost", "Claim cost per policy-year"),
                        value = round(c(length(a), mean(a), qs[1], qs[2], qs[3], qs[4], max(a), sum(a > 50000), sum(big),
                                        sum(a[big]) / total_cost, total_cost, total_cost / sum(freq$Exposure)), 3))
  print(sev_tab, row.names = FALSE)
  write.csv(sev_tab, "output/01_severity_summary.csv", row.names = FALSE)
  cat("\nThe motor pricing project found 41 claims above 100,000 (17.7% of cost), a largest claim of 4.08 million and an\n")
  cat("actual claim cost of 167.2 per policy-year. Large claims drive the cost, which is why this project models them separately.\n")

  # ---- 6. Checks ----------------------------------------------------------------------------------------------
  cat("\n== 6. Checks ==\n")
  cat("No claim without a policy remains:", all(sev$IDpol %in% freq$IDpol), "\n")
  cat("Claim counts equal the claim rows:", sum(freq$ClaimNb) == nrow(sev), "\n")
  cat("Exposure is between 0 and 1:", all(freq$Exposure > 0 & freq$Exposure <= 1), "\n")
  cat("Claim amounts are all positive:", all(sev$ClaimAmount > 0), "\n")
  cat("Policies with claims all have a claim row:", all((freq$ClaimNb > 0) == (cnt > 0)), "\n")

  # ---- 7. Save the cleaned data and a data note -------------------------------------------------------------------
  write.csv(freq, "data/freMTPL2freq_clean.csv", row.names = FALSE)
  write.csv(sev[, c("IDpol", "ClaimAmount")], "data/freMTPL2sev_clean.csv", row.names = FALSE)
  writeLines(c("# Data note",
               "",
               "The data are the French motor third-party liability files freMTPL2freq (one row per policy) and freMTPL2sev (one row per claim)",
               "from the R package CASdatasets (Dutang, C. and Charpentier, A.), taken from https://huggingface.co/datasets/mabilton/fremtpl2",
               "(listed there as GPL-2.0). The data files are not included in this repository. The scripts download them.",
               "",
               "Changes made: claims with no matching policy were removed, each policy's claim count was set to the number of its claims in the",
               "claim file, and exposure was capped at one year. Amounts are in the data's currency units, which the source does not state."),
             "output/01_data_note.md")

  png("output/01_severity_tail.png", width = 1600, height = 1000, res = 150)
  s <- sort(a, decreasing = TRUE)
  plot(s, seq_along(s) / length(s), log = "xy", pch = 16, cex = 0.5, xlab = "Claim amount (log scale)",
       ylab = "Share of claims at or above this amount (log scale)", main = "Claim size: how heavy is the tail?")
  abline(v = c(50000, 100000), lty = 3)
  dev.off()

  cat("\nDone. Please send output/step1_log.txt and output/01_severity_tail.png.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
