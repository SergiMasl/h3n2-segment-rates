## 03c_chimera_scan.R -------------------------------------------------------
## Systematic recombination / chimera screen across all eight alignments.
##
## 03b catches sequences that are divergent OVERALL. It cannot catch a
## sequence whose divergence is concentrated in one block, because averaging
## over the full length dilutes it: a 500 bp block at 20% divergence inside a
## 2400 bp sequence raises the overall p-distance by only ~0.04.
##
## This screen slides a window along each sequence, compares it to the
## consensus of the alignment, and flags sequences carrying a CONTIGUOUS RUN
## of high-divergence windows. That is the signature of a chimeric or
## mis-assembled record. Uniformly diverged sequences -- the oldest strains in
## a long time series -- produce scattered flags, not runs, and are not
## reported.
##
## Found this way during development:
##   A/FREDERICO_WESTPHALEN/LACENRS-2130/2012  PB2, ~500 bp block at 15-21%
##
## In:   data/processed/segment{1..8}_{GENE}_aligned.fasta
## Out:  results/qc_chimera.csv       every sequence, every segment
##       prints candidates
##
## Usage:  Rscript scripts/03c_chimera_scan.R
##         Rscript scripts/03c_chimera_scan.R 100 0.08 3
##           window(bp)  min absolute divergence  min consecutive windows
##
## REPORTS ONLY. Drops nothing.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ape))

args    <- commandArgs(trailingOnly = TRUE)
W       <- if (length(args) >= 1) as.integer(args[1]) else 100
MIN_ABS <- if (length(args) >= 2) as.numeric(args[2]) else 0.08
MIN_RUN <- if (length(args) >= 3) as.integer(args[3]) else 3

ALN_DIR <- "data/processed"
RES_DIR <- "results"
META    <- file.path(ALN_DIR, "metadata.csv")
OUT_CSV <- file.path(RES_DIR, "qc_chimera.csv")

dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)

sanitise <- function(x) {
  x <- gsub("[ /]", "_", x)
  x <- gsub("[(),:;'\"\\[\\]]", "", x)
  gsub("_+", "_", x)
}

bases <- c("a", "c", "g", "t")

files <- sort(list.files(ALN_DIR, pattern = "^segment[1-8]_.*_aligned\\.fasta$",
                         full.names = TRUE))
if (length(files) != 8) {
  stop("Expected 8 aligned FASTA in ", ALN_DIR, ", found ", length(files))
}

cat("\nCHIMERA / RECOMBINATION SCREEN\n")
cat(sprintf("  window %d bp | flag a window at divergence >= %.3f |\n", W, MIN_ABS))
cat(sprintf("  report a sequence at >= %d consecutive flagged windows\n\n", MIN_RUN))

longest_run <- function(v) {
  if (!any(v)) return(list(len = 0L, from = NA_integer_, to = NA_integer_))
  r <- rle(v)
  i <- which(r$values)
  best <- i[which.max(r$lengths[i])]
  ends <- cumsum(r$lengths)
  list(len  = r$lengths[best],
       from = ends[best] - r$lengths[best] + 1L,
       to   = ends[best])
}

rows <- list()

for (f in files) {
  base <- sub("_aligned\\.fasta$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)

  m <- tolower(as.character(read.dna(f, format = "fasta", as.matrix = TRUE)))
  n <- nrow(m); L <- ncol(m)

  ## One consensus per alignment. At n = 52 the self-inclusion bias from not
  ## excluding each sequence in turn is negligible, and it keeps this fast.
  cons <- apply(m, 2, function(col) {
    tb <- table(col[col %in% bases])
    if (length(tb)) names(which.max(tb)) else NA_character_
  })

  consmat <- matrix(rep(cons, each = n), nrow = n)
  ok      <- matrix(m %in% bases, nrow = n) & !is.na(consmat)
  mism    <- ok & (m != consmat)

  starts <- seq(1, L, by = W)
  dw <- vapply(starts, function(p) {
    idx <- p:min(p + W - 1, L)
    num <- rowSums(mism[, idx, drop = FALSE])
    den <- rowSums(ok[,   idx, drop = FALSE])
    ifelse(den < W / 4, NA_real_, num / den)
  }, numeric(n))
  if (is.null(dim(dw))) dw <- matrix(dw, nrow = n)

  win_med <- apply(dw, 2, median, na.rm = TRUE)

  for (i in seq_len(n)) {
    d    <- dw[i, ]
    flag <- !is.na(d) & d >= MIN_ABS & d >= 3 * pmax(win_med, 1e-6)
    run  <- longest_run(flag)
    rows[[length(rows) + 1]] <- data.frame(
      segment      = seg,
      gene         = gene,
      label        = rownames(m)[i],
      max_window_d = round(max(d, na.rm = TRUE), 4),
      overall_d    = round(mean(d, na.rm = TRUE), 4),
      n_flagged    = sum(flag),
      longest_run  = as.integer(run$len),
      block_from   = if (is.na(run$from)) NA_integer_ else starts[run$from],
      block_to     = if (is.na(run$to)) NA_integer_ else
                       min(starts[run$to] + W - 1L, L),
      stringsAsFactors = FALSE
    )
  }
  cat(sprintf("  %-5s scanned  (%d sequences, %d windows)\n", gene, n, length(starts)))
}

qc <- do.call(rbind, rows)

## Map sanitised tip labels back to strain names for the exclusion list.
if (file.exists(META)) {
  meta <- utils::read.csv(META, stringsAsFactors = FALSE)
  key  <- paste0(sanitise(meta$strain), "|", meta$collection_date)
  lut  <- meta$strain[!duplicated(key)]
  names(lut) <- key[!duplicated(key)]
  qc$strain <- unname(lut[qc$label])
  qc$strain[is.na(qc$strain)] <- qc$label[is.na(qc$strain)]
} else {
  qc$strain <- qc$label
}

qc <- qc[, c("segment", "gene", "strain", "label", "overall_d",
             "max_window_d", "n_flagged", "longest_run",
             "block_from", "block_to")]
utils::write.csv(qc, OUT_CSV, row.names = FALSE)

hits <- qc[qc$longest_run >= MIN_RUN, ]
hits <- hits[order(-hits$longest_run, -hits$max_window_d), ]

cat("\n", strrep("=", 76), "\n", sep = "")
cat(sprintf("CANDIDATES  (>= %d consecutive windows at >= %.3f divergence)\n",
            MIN_RUN, MIN_ABS))
cat(strrep("=", 76), "\n", sep = "")

if (nrow(hits) == 0) {
  cat("\n  None. No sequence carries a contiguous high-divergence block.\n\n")
} else {
  cat("\n")
  for (k in seq_len(nrow(hits))) {
    cat(sprintf("  %-36s  %-4s  %d windows  %d-%d bp  max %.3f  overall %.3f\n",
                hits$strain[k], hits$gene[k], hits$longest_run[k],
                hits$block_from[k], hits$block_to[k],
                hits$max_window_d[k], hits$overall_d[k]))
  }
  cat("\n  Inspect any of these with:\n")
  cat("    Rscript scripts/qc_window_scan.R \\\n")
  cat("      data/processed/segment<N>_<GENE>_aligned.fasta <PATTERN> 100\n")
  cat("\n  NOTHING HAS BEEN DROPPED.\n")
}

cat("\n  full table: ", OUT_CSV, "\n\n", sep = "")