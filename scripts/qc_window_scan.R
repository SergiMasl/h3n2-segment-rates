## qc_window_scan.R ---------------------------------------------------------
## Is a suspect sequence uniformly divergent, or divergent in a block?
##
## Uniform divergence along the length  -> a real, more-diverged lineage.
## Divergence concentrated in a window  -> recombinant / chimeric / misassembled.
##
## For the target sequence and for every other sequence, computes p-distance
## to the consensus of the remaining taxa in sliding windows, then reports the
## target against the distribution of its peers window by window.
##
## Usage:
##   Rscript scripts/qc_window_scan.R <aligned.fasta> <strain_regex> [window]
##
## Example:
##   Rscript scripts/qc_window_scan.R \
##     data/processed/segment1_PB2_aligned.fasta FREDERICO 100
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: qc_window_scan.R <aligned.fasta> <regex> [window]")
aln_file <- args[1]
pattern  <- args[2]
W        <- if (length(args) >= 3) as.integer(args[3]) else 100

aln <- read.dna(aln_file, format = "fasta", as.matrix = TRUE)
m   <- tolower(as.character(aln))
labs <- rownames(m)

tgt <- grep(pattern, labs)
if (length(tgt) != 1) {
  stop("Pattern '", pattern, "' matched ", length(tgt), " sequences:\n  ",
       paste(labs[tgt], collapse = "\n  "))
}

cat("\n  alignment : ", basename(aln_file), "  (", ncol(m), " columns)\n", sep = "")
cat("  target    : ", labs[tgt], "\n", sep = "")
cat("  window    : ", W, " bp\n\n", sep = "")

bases <- c("a", "c", "g", "t")

## Consensus of everything except the sequence being scored, recomputed per
## sequence so the target is not compared against a consensus it helped define.
consensus_excluding <- function(i) {
  sub <- m[-i, , drop = FALSE]
  apply(sub, 2, function(col) {
    tb <- table(col[col %in% bases])
    if (length(tb)) names(which.max(tb)) else NA_character_
  })
}

win_dist <- function(i) {
  cons <- consensus_excluding(i)
  s    <- m[i, ]
  starts <- seq(1, ncol(m), by = W)
  vapply(starts, function(p) {
    idx <- p:min(p + W - 1, ncol(m))
    ok  <- s[idx] %in% bases & !is.na(cons[idx])
    if (sum(ok) < W / 4) NA_real_ else mean(s[idx][ok] != cons[idx][ok])
  }, numeric(1))
}

starts <- seq(1, ncol(m), by = W)
tgt_d  <- win_dist(tgt)
others <- vapply(setdiff(seq_len(nrow(m)), tgt), win_dist, numeric(length(starts)))

oth_med <- apply(others, 1, median, na.rm = TRUE)
oth_p95 <- apply(others, 1, quantile, probs = 0.95, na.rm = TRUE)

cat(sprintf("  %-12s %9s %9s %9s %7s\n",
            "window", "target", "median", "p95", "ratio"))
for (k in seq_along(starts)) {
  to  <- min(starts[k] + W - 1, ncol(m))
  rat <- if (!is.na(oth_med[k]) && oth_med[k] > 0) tgt_d[k] / oth_med[k] else NA_real_
  flag <- if (!is.na(tgt_d[k]) && !is.na(oth_p95[k]) && tgt_d[k] > oth_p95[k]) " *" else ""
  cat(sprintf("  %5d-%-6d %9.4f %9.4f %9.4f %7.2f%s\n",
              starts[k], to, tgt_d[k], oth_med[k], oth_p95[k], rat, flag))
}

n_flag <- sum(tgt_d > oth_p95, na.rm = TRUE)
n_win  <- sum(!is.na(tgt_d))
cat(sprintf("\n  above the 95th percentile of other sequences in %d of %d windows\n",
            n_flag, n_win))
cat("  (* marks those windows)\n\n")
cat("  Scattered flags across the length  -> genuinely diverged, keep it.\n")
cat("  Flags clustered in a contiguous block -> chimeric, exclude it.\n\n")