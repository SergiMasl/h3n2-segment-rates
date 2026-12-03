## 06d_randomization_summary.R ----------------------------------------------
## Summarise the date-randomization test.
##
## NOTE on na.strings: segment 6's gene is literally called "NA", which R's
## read.csv converts to a missing value by default. That silently poisons any
## subsetting on the gene column. na.strings = "" keeps it as the string it is.
##
## In:   results/date_randomization.csv   (from 06c)
##       results/clock_raw/*.txt          (stage 6 rates, for comparison)
## Out:  results/date_randomization_summary.csv
##
## Usage:  Rscript scripts/06d_randomization_summary.R
## ---------------------------------------------------------------------------

IN_CSV  <- "results/date_randomization.csv"
RAW_DIR <- "results/clock_raw"
OUT_CSV <- "results/date_randomization_summary.csv"

d <- utils::read.csv(IN_CSV, stringsAsFactors = FALSE,
                     na.strings = "", colClasses = "character")

d$segment   <- as.integer(d$segment)
d$replicate <- as.integer(d$replicate)
for (v in c("rate", "se", "r2")) d[[v]] <- suppressWarnings(as.numeric(d[[v]]))

stage6_rate <- function(seg, gene) {
  f <- file.path(RAW_DIR, sprintf("segment%d_%s.txt", seg, gene))
  if (!file.exists(f)) return(NA_real_)
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  m <- regmatches(txt, regexpr("--rate:[[:space:]]*[0-9.eE+-]+", txt))
  if (!length(m)) return(NA_real_)
  as.numeric(sub(".*:[[:space:]]*", "", m))
}

keys <- unique(d[, c("segment", "gene")])
keys <- keys[order(keys$segment), ]

rows <- lapply(seq_len(nrow(keys)), function(i) {
  seg <- keys$segment[i]; gene <- keys$gene[i]
  sub <- d[d$segment == seg, ]

  tru <- sub[sub$replicate == 0, ]
  rnd <- sub[sub$replicate > 0 & !is.na(sub$rate), ]

  obs    <- tru$rate[1]
  obs_se <- tru$se[1]
  obs_lo <- obs - 1.96 * obs_se

  rnd_hi <- if (nrow(rnd)) max(rnd$rate + 1.96 * rnd$se, na.rm = TRUE) else NA_real_
  n_ge   <- if (nrow(rnd)) sum(rnd$rate >= obs, na.rm = TRUE) else NA_integer_

  verdict <- if (is.na(obs_lo) || is.na(rnd_hi)) "??" else
               if (obs_lo > rnd_hi) "PASS" else "FAIL"

  data.frame(segment = seg, gene = gene,
             stage6      = stage6_rate(seg, gene),
             obs_rate    = obs,
             obs_ci_low  = obs_lo,
             n_replicates = nrow(rnd),
             rand_mean   = if (nrow(rnd)) mean(rnd$rate) else NA_real_,
             rand_max    = if (nrow(rnd)) max(rnd$rate)  else NA_real_,
             rand_ci_high = rnd_hi,
             n_rand_ge_obs = n_ge,
             verdict     = verdict,
             stringsAsFactors = FALSE)
})

res <- do.call(rbind, rows)
utils::write.csv(res, OUT_CSV, row.names = FALSE)

cat("\n", strrep("=", 86), "\n", sep = "")
cat("DATE-RANDOMIZATION TEST\n")
cat(strrep("=", 86), "\n\n", sep = "")
cat(sprintf("  %-5s %11s %11s %11s %11s %11s %6s %8s\n",
            "gene", "stage6", "observed", "obs CI lo", "rand mean",
            "rand CI hi", "n>=obs", "verdict"))
for (k in seq_len(nrow(res))) {
  cat(sprintf("  %-5s %11.3e %11.3e %11.3e %11.3e %11.3e %6d %8s\n",
              res$gene[k], res$stage6[k], res$obs_rate[k], res$obs_ci_low[k],
              res$rand_mean[k], res$rand_ci_high[k],
              res$n_rand_ge_obs[k], res$verdict[k]))
}

cat("\n  PASS: the observed rate's 95% CI lies entirely above the CIs of every\n")
cat("        randomized replicate, i.e. the temporal signal is real.\n")
cat("  n>=obs: randomized replicates whose rate reached the observed rate.\n")
cat("        Zero is what you want.\n\n")

dev <- 100 * (res$obs_rate - res$stage6) / res$stage6
cat(sprintf("  stage6 vs observed, mean deviation %.1f%% (range %.1f%% to %.1f%%)\n",
            mean(dev, na.rm = TRUE), min(dev, na.rm = TRUE), max(dev, na.rm = TRUE)))
cat("  Both are root-to-tip regressions on the same trees; `treetime clock`\n")
cat("  takes the alignment length rather than the alignment, so a small\n")
cat("  offset is expected. A large one would mean the shortcut is not\n")
cat("  comparable and the test should be rerun through the full pipeline.\n")

cat("\n  wrote ", OUT_CSV, "\n\n", sep = "")