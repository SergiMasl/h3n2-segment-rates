## 06d_randomization_summary.R ----------------------------------------------
## Summarise the date-randomization test.
##
## Reads TreeTime's logs directly from results/.daterand/ when they are still
## present, and rewrites results/date_randomization.csv from them. The bash
## parsing in an earlier version of 06c mangled the standard error (a greedy
## `.*-` ate through the exponent of 2.20e-04 and left 04), so the logs are
## the authoritative source. Falls back to the CSV if the logs are gone.
##
## NOTE on na.strings: segment 6's gene is literally "NA", which read.csv
## turns into a missing value by default, poisoning any subsetting on gene.
##
## In:   results/.daterand/<base>_{true,NNN}/clock.log   (preferred)
##       results/date_randomization.csv                  (fallback)
##       results/clock_raw/*.txt                         (stage 6, to compare)
## Out:  results/date_randomization.csv  (rewritten when logs are available)
##       results/date_randomization_summary.csv
##
## Usage:  Rscript scripts/06d_randomization_summary.R
## ---------------------------------------------------------------------------

WORK    <- "results/.daterand"
IN_CSV  <- "results/date_randomization.csv"
RAW_DIR <- "results/clock_raw"
OUT_CSV <- "results/date_randomization_summary.csv"

grab <- function(txt, pat) {
  m <- regmatches(txt, regexpr(pat, txt, perl = TRUE))
  if (!length(m)) return(NA_real_)
  as.numeric(sub(pat, "\\1", m, perl = TRUE))
}

P_RATE <- "--rate:[[:space:]]*([0-9.eE+-]+)"
P_SE   <- "\\+/-[[:space:]]*([0-9.eE+-]+)"
P_R2   <- "--r\\^2:[[:space:]]*([0-9.eE+-]+)"

logs <- list.files(WORK, pattern = "^clock\\.log$", recursive = TRUE,
                   full.names = TRUE)

if (length(logs)) {
  cat(sprintf("  re-parsing %d TreeTime logs from %s\n", length(logs), WORK))
  rows <- lapply(logs, function(f) {
    dirn <- basename(dirname(f))                       # segment4_HA_true / _007
    tag  <- sub("^.*_", "", dirn)
    base <- sub("_[^_]+$", "", dirn)                   # segment4_HA
    seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
    gene <- sub("^segment[0-9]+_", "", base)
    txt  <- paste(readLines(f, warn = FALSE), collapse = "\n")
    data.frame(segment   = seg,
               gene      = gene,
               replicate = if (tag == "true") 0L else as.integer(tag),
               rate = grab(txt, P_RATE),
               se   = grab(txt, P_SE),
               r2   = grab(txt, P_R2),
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  d <- d[order(d$segment, d$replicate), ]
  utils::write.csv(d, IN_CSV, row.names = FALSE)
  cat(sprintf("  rewrote %s\n", IN_CSV))
} else {
  cat("  no logs under ", WORK, " -- reading ", IN_CSV, "\n", sep = "")
  d <- utils::read.csv(IN_CSV, stringsAsFactors = FALSE,
                       na.strings = "", colClasses = "character")
  d$segment   <- as.integer(d$segment)
  d$replicate <- as.integer(d$replicate)
  for (v in c("rate", "se", "r2")) d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
}

stage6_rate <- function(seg, gene) {
  f <- file.path(RAW_DIR, sprintf("segment%d_%s.txt", seg, gene))
  if (!file.exists(f)) return(NA_real_)
  grab(paste(readLines(f, warn = FALSE), collapse = "\n"), P_RATE)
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

  data.frame(segment = seg, gene = gene,
             stage6        = stage6_rate(seg, gene),
             obs_rate      = obs,
             obs_se        = obs_se,
             obs_ci_low    = obs_lo,
             n_replicates  = nrow(rnd),
             rand_mean     = if (nrow(rnd)) mean(rnd$rate) else NA_real_,
             rand_max      = if (nrow(rnd)) max(rnd$rate)  else NA_real_,
             rand_ci_high  = rnd_hi,
             n_rand_ge_obs = if (nrow(rnd)) sum(rnd$rate >= obs, na.rm = TRUE) else NA_integer_,
             ratio         = obs / (if (nrow(rnd)) mean(rnd$rate) else NA_real_),
             verdict       = if (is.na(obs_lo) || is.na(rnd_hi)) "??" else
                               if (obs_lo > rnd_hi) "PASS" else "FAIL",
             stringsAsFactors = FALSE)
})

res <- do.call(rbind, rows)
utils::write.csv(res, OUT_CSV, row.names = FALSE)

cat("\n", strrep("=", 92), "\n", sep = "")
cat("DATE-RANDOMIZATION TEST\n")
cat(strrep("=", 92), "\n\n", sep = "")
cat(sprintf("  %-5s %11s %11s %11s %11s %11s %7s %6s %8s\n",
            "gene", "stage6", "observed", "obs CI lo", "rand mean",
            "rand CI hi", "obs/rand", "n>=obs", "verdict"))
for (k in seq_len(nrow(res))) {
  cat(sprintf("  %-5s %11.3e %11.3e %11.3e %11.3e %11.3e %7.1f %6d %8s\n",
              res$gene[k], res$stage6[k], res$obs_rate[k], res$obs_ci_low[k],
              res$rand_mean[k], res$rand_ci_high[k], res$ratio[k],
              res$n_rand_ge_obs[k], res$verdict[k]))
}

cat("\n  PASS: the observed rate's 95% CI lies entirely above the CIs of every\n")
cat("        randomized replicate.\n")
cat("  obs/rand: observed rate as a multiple of the mean randomized rate.\n")
cat("  n>=obs: randomized replicates reaching the observed rate. Want zero.\n\n")

dev <- 100 * (res$obs_rate - res$stage6) / res$stage6
cat(sprintf("  stage6 vs observed: mean %+.1f%% (range %+.1f%% to %+.1f%%)\n",
            mean(dev, na.rm = TRUE), min(dev, na.rm = TRUE), max(dev, na.rm = TRUE)))
cat("  Same regression by two routes; `treetime clock` is given the alignment\n")
cat("  length rather than the alignment, so a small offset is expected.\n")

cat("\n  wrote ", OUT_CSV, "\n\n", sep = "")