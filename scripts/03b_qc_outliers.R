## 03b_qc_outliers.R --------------------------------------------------------
## Sequence-level quality screen on the aligned segments.
##
## Why this exists: neither Organism_Name nor Genotype in the NCBI Virus
## metadata reliably identifies subtype. A record annotated H3N2 can be an
## H1N1pdm09 genome, a chimera, or a lab-adapted construct. Those records are
## the right length and pass every metadata filter, so they can only be caught
## by looking at the sequences themselves.
##
## Method: within each segment alignment, compute every sequence's median
## uncorrected p-distance to the other 51. Divide by the segment's median of
## those values. A genuine strain from either end of the 2000-2025 window
## scores near 1; a wrong-subtype sequence scores several-fold higher.
##
## This script REPORTS ONLY. It drops nothing. Inspect the output, then add
## the strains you choose to data/exclude_strains.txt.
##
## In:   data/processed/segment{1..8}_{GENE}_aligned.fasta
##       data/processed/metadata.csv        (to map tip labels -> strain names)
## Out:  results/qc_distance.csv            every sequence, every segment
##       results/qc_candidates.txt          suggested exclusions, for review
##
## Usage:  Rscript scripts/03b_qc_outliers.R
##         Rscript scripts/03b_qc_outliers.R 5     # use ratio cutoff 5
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ape)
})

ALN_DIR  <- "data/processed"
RES_DIR  <- "results"
META     <- file.path(ALN_DIR, "metadata.csv")
OUT_CSV  <- file.path(RES_DIR, "qc_distance.csv")
OUT_TXT  <- file.path(RES_DIR, "qc_candidates.txt")

args   <- commandArgs(trailingOnly = TRUE)
CUTOFF <- if (length(args) >= 1) as.numeric(args[1]) else 3

dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- Same sanitisation 02_fetch_sequences.R applies to tip labels ---------

sanitise <- function(x) {
  x <- gsub("[ /]", "_", x)
  x <- gsub("[(),:;'\"\\[\\]]", "", x)
  gsub("_+", "_", x)
}

files <- sort(list.files(ALN_DIR, pattern = "^segment[1-8]_.*_aligned\\.fasta$",
                         full.names = TRUE))
if (length(files) != 8) {
  stop("Expected 8 aligned FASTA in ", ALN_DIR, ", found ", length(files),
       ". Run 03_align.sh first.")
}

## ---- Per-segment distance screen ------------------------------------------

cat("\nPER-SEGMENT DISTANCE SCREEN\n")
cat("  median p-distance of each sequence to the other 51,\n")
cat("  as a ratio to that segment's median.\n\n")

all_rows <- list()

for (f in files) {
  base <- sub("_aligned\\.fasta$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)

  aln <- read.dna(f, format = "fasta", as.matrix = TRUE)
  d   <- dist.dna(aln, model = "raw", pairwise.deletion = TRUE,
                  as.matrix = TRUE)
  diag(d) <- NA_real_

  med_each <- apply(d, 1, median, na.rm = TRUE)
  max_each <- apply(d, 1, max,    na.rm = TRUE)
  seg_med  <- median(med_each, na.rm = TRUE)
  ratio    <- med_each / seg_med

  rows <- data.frame(
    segment      = seg,
    gene         = gene,
    label        = names(med_each),
    median_dist  = round(as.numeric(med_each), 5),
    max_dist     = round(as.numeric(max_each), 5),
    segment_med  = round(seg_med, 5),
    ratio        = round(as.numeric(ratio), 2),
    stringsAsFactors = FALSE
  )
  all_rows[[base]] <- rows

  top <- rows[order(-rows$ratio), ][1:5, ]
  cat(sprintf("%-8s segment median %.5f\n", gene, seg_med))
  for (k in seq_len(nrow(top))) {
    flag <- if (top$ratio[k] >= CUTOFF) "  <-- flag" else ""
    cat(sprintf("   %6.2fx  %.5f  %s%s\n",
                top$ratio[k], top$median_dist[k], top$label[k], flag))
  }
  cat("\n")
}

qc <- do.call(rbind, all_rows)
rownames(qc) <- NULL

## ---- Map tip labels back to the original strain names ---------------------
## 01_match_subsample.R filters on metadata strain names, which still contain
## slashes; the FASTA labels are the sanitised form. Join them so the
## exclusion list can be written in the form 01 will actually match.

strain_of <- rep(NA_character_, nrow(qc))
if (file.exists(META)) {
  meta <- utils::read.csv(META, stringsAsFactors = FALSE)
  key  <- paste0(sanitise(meta$strain), "|", meta$collection_date)
  lut  <- meta$strain[!duplicated(key)]
  names(lut) <- key[!duplicated(key)]
  strain_of <- unname(lut[qc$label])
} else {
  warning("No ", META, " -- candidate list will use sanitised labels.")
}
qc$strain <- ifelse(is.na(strain_of), qc$label, strain_of)

qc <- qc[, c("segment", "gene", "strain", "label", "median_dist",
             "max_dist", "segment_med", "ratio")]
utils::write.csv(qc, OUT_CSV, row.names = FALSE)

## ---- Cross-segment summary ------------------------------------------------
## A wrong-subtype genome is flagged in several segments at once. A single
## odd segment is more likely a chimera or a one-off bad record. Both are
## worth excluding, but the distinction is informative, so report it.

flagged <- qc[qc$ratio >= CUTOFF, ]

cat(strrep("=", 72), "\n", sep = "")
cat(sprintf("CANDIDATES  (ratio >= %g in at least one segment)\n", CUTOFF))
cat(strrep("=", 72), "\n", sep = "")

if (nrow(flagged) == 0) {
  cat("\n  None. No sequence exceeds the cutoff in any segment.\n\n")
} else {
  by_strain <- split(flagged, flagged$strain)
  summ <- data.frame(
    strain     = names(by_strain),
    n_segments = vapply(by_strain, nrow, integer(1)),
    max_ratio  = vapply(by_strain, function(x) max(x$ratio), numeric(1)),
    segments   = vapply(by_strain,
                        function(x) paste(x$gene[order(-x$ratio)],
                                          collapse = " "), character(1)),
    stringsAsFactors = FALSE
  )
  summ <- summ[order(-summ$max_ratio), ]

  cat("\n")
  for (k in seq_len(nrow(summ))) {
    cat(sprintf("  %-38s  %d/8 segments  max %6.2fx   %s\n",
                summ$strain[k], summ$n_segments[k],
                summ$max_ratio[k], summ$segments[k]))
  }

  writeLines(summ$strain, OUT_TXT)
  cat("\n  Candidate strain names written to ", OUT_TXT, "\n", sep = "")
  cat("  NOTHING HAS BEEN DROPPED. To act on these, copy the lines you\n")
  cat("  accept into data/exclude_strains.txt and re-run 01 -> 02 -> 03.\n")
}

cat("\n  full table: ", OUT_CSV, "\n\n", sep = "")