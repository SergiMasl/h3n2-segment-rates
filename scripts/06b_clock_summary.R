## 06b_clock_summary.R ------------------------------------------------------
## Parse TreeTime's clock output into the table the paper reads.
##
## In:   results/clock_raw/segment{1..8}_{GENE}.txt   (from 06_dating.sh)
##       results/alignment_stats.csv                  (from 03_align.sh)
## Out:  results/rates_per_segment.csv
##
## Usage:  Rscript scripts/06b_clock_summary.R
## ---------------------------------------------------------------------------

RAW_DIR <- "results/clock_raw"
ALN_CSV <- "results/alignment_stats.csv"
OUT_CSV <- "results/rates_per_segment.csv"

SURFACE <- c("HA", "NA")

files <- sort(list.files(RAW_DIR, pattern = "\\.txt$", full.names = TRUE))
if (!length(files)) stop("No clock files in ", RAW_DIR, " -- run 06_dating.sh first.")

num <- function(txt, pat) {
  m <- regmatches(txt, regexpr(pat, txt, perl = TRUE))
  if (!length(m)) return(NA_real_)
  as.numeric(sub(pat, "\\1", m, perl = TRUE))
}

rows <- lapply(files, function(f) {
  base <- sub("\\.txt$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)
  txt  <- paste(readLines(f, warn = FALSE), collapse = "\n")

  rate <- num(txt, "--rate:\\s*([0-9.eE+-]+)")
  se   <- num(txt, "--rate:\\s*[0-9.eE+-]+\\s*\\+/-\\s*([0-9.eE+-]+)")
  chi2 <- num(txt, "--chi\\^2:\\s*([0-9.eE+-]+)")
  r2   <- num(txt, "--r\\^2:\\s*([0-9.eE+-]+)")

  data.frame(segment = seg, gene = gene,
             class = ifelse(gene %in% SURFACE, "surface", "internal"),
             rate = rate, se = se,
             ci_low  = rate - 1.96 * se,
             ci_high = rate + 1.96 * se,
             r2 = r2, chi2 = chi2,
             stringsAsFactors = FALSE)
})

df <- do.call(rbind, rows)

if (file.exists(ALN_CSV)) {
  aln <- utils::read.csv(ALN_CSV, stringsAsFactors = FALSE)
  df  <- merge(df, aln[, c("segment", "aln_length")], by = "segment", all.x = TRUE)
}

df <- df[order(-df$rate), ]
utils::write.csv(df, OUT_CSV, row.names = FALSE)

## ---- Report ---------------------------------------------------------------

cat("\nPER-SEGMENT SUBSTITUTION RATES  (per site per year)\n\n")
cat(sprintf("  %-5s %-9s %10s %10s %21s %6s\n",
            "gene", "class", "rate", "se", "95% CI", "r2"))
for (k in seq_len(nrow(df))) {
  cat(sprintf("  %-5s %-9s %10.3e %10.2e  [%8.3e, %8.3e] %6.2f\n",
              df$gene[k], df$class[k], df$rate[k], df$se[k],
              df$ci_low[k], df$ci_high[k], df$r2[k]))
}

surf <- df$rate[df$class == "surface"]
int  <- df$rate[df$class == "internal"]

cat("\nSURFACE vs INTERNAL\n")
cat(sprintf("  surface  n=%d  mean %.3e  (%s)\n", length(surf), mean(surf),
            paste(df$gene[df$class == "surface"], collapse = ", ")))
cat(sprintf("  internal n=%d  mean %.3e\n", length(int), mean(int)))
cat(sprintf("  ratio of means: %.2fx\n", mean(surf) / mean(int)))

## Rank position of the surface segments among all eight.
rk <- rank(-df$rate)
cat(sprintf("  surface ranks: %s of %d\n",
            paste(sort(rk[df$class == "surface"]), collapse = " and "), nrow(df)))

## Exact Wilcoxon. Reported with its floor, because at n=2 vs n=6 the design
## cannot produce a two-sided p below 2/choose(8,2) = 0.071 even under perfect
## separation -- so a non-significant result here is a statement about power,
## not about the data.
wt <- suppressWarnings(stats::wilcox.test(surf, int, exact = TRUE))
floor_two <- 2 / choose(nrow(df), length(surf))
cat(sprintf("\n  exact Wilcoxon rank-sum: W = %g, p = %.4f (two-sided)\n",
            unname(wt$statistic), wt$p.value))
cat(sprintf("  minimum attainable two-sided p at n=%d vs n=%d: %.4f\n",
            length(surf), length(int), floor_two))
cat("  -> report effect size and intervals; p-values cannot carry this design.\n")

## Which internal segments does each surface segment actually separate from?
cat("\nINTERVAL OVERLAP (95% CI)\n")
for (s in which(df$class == "surface")) {
  ov <- df[df$class == "internal" &
             df$ci_high > df$ci_low[s] & df$ci_low < df$ci_high[s], "gene"]
  if (!length(ov)) {
    cat(sprintf("  %-4s separates from all internal segments\n", df$gene[s]))
  } else {
    cat(sprintf("  %-4s overlaps: %s\n", df$gene[s], paste(ov, collapse = ", ")))
  }
}

cat("\n  wrote ", OUT_CSV, "\n\n", sep = "")