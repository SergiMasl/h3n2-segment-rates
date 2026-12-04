## 07b_align_cds.R ----------------------------------------------------------
## Codon-aware alignment of the CDS, for HyPhy.
##
## Method: translate, align the proteins with MAFFT, then project the
## alignment back onto the original codons. Every gap in the protein alignment
## becomes exactly three nucleotide gaps, so no gap can ever fall inside a
## codon. This is what pal2nal does, and it is exact here because 07a already
## established that every sequence is in frame, a multiple of three, and free
## of internal stops -- there are no frameshifts for MACSE to repair.
##
## Terminal stop codons are stripped. HyPhy's codon models do not expect them,
## and a stop in the alignment is a common cause of its "sequence contains
## stop codons" refusal.
##
## In:   data/processed/cds/segment{N}_{GENE}_cds.fasta
## Out:  data/processed/cds/segment{N}_{GENE}_codon_aligned.fasta
##       results/cds_alignment_stats.csv
##
## Usage:  conda activate h3n2
##         Rscript scripts/07b_align_cds.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(Biostrings))

CDS_DIR <- "data/processed/cds"
STATS   <- "results/cds_alignment_stats.csv"
MAFFT   <- Sys.getenv("MAFFT_BIN", unset = "mafft")
THREADS <- Sys.getenv("THREADS", unset = "4")

if (Sys.which(MAFFT) == "") stop("mafft not on PATH. conda activate h3n2")

files <- sort(Sys.glob(file.path(CDS_DIR, "segment[1-8]_*_cds.fasta")))
if (length(files) != 8) stop("Expected 8 CDS files in ", CDS_DIR,
                             ", found ", length(files))

codons_of <- function(s) substring(s, seq(1, nchar(s) - 2, by = 3),
                                      seq(3, nchar(s),     by = 3))

backtranslate <- function(aa_aligned, codons) {
  ch <- strsplit(aa_aligned, "")[[1]]
  out <- character(length(ch)); i <- 0L
  for (k in seq_along(ch)) {
    if (ch[k] == "-") { out[k] <- "---" } else { i <- i + 1L; out[k] <- codons[i] }
  }
  if (i != length(codons))
    stop("Back-translation consumed ", i, " of ", length(codons), " codons")
  paste(out, collapse = "")
}

rows <- list()
cat("\nCODON-AWARE ALIGNMENT\n\n")

for (f in files) {
  base <- sub("_cds\\.fasta$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)

  dna <- readDNAStringSet(f)

  ## Strip a terminal stop codon where present.
  n_stop <- 0L
  keep <- vapply(seq_along(dna), function(i) {
    s  <- dna[[i]]
    aa <- suppressWarnings(as.character(translate(s, if.fuzzy.codon = "X")))
    if (nchar(aa) > 0 && substr(aa, nchar(aa), nchar(aa)) == "*") {
      n_stop <<- n_stop + 1L
      length(s) - 3L
    } else length(s)
  }, numeric(1))
  dna <- subseq(dna, 1, keep)

  aa <- suppressWarnings(translate(dna, if.fuzzy.codon = "X"))
  bad <- grepl("\\*", as.character(aa))
  if (any(bad)) stop(base, ": internal stop codons remain in ",
                     sum(bad), " sequences: ", paste(names(dna)[bad], collapse = ", "))

  aa_in  <- tempfile(fileext = ".faa")
  aa_out <- tempfile(fileext = ".aln")
  writeXStringSet(aa, aa_in)

  st <- system2(MAFFT, c("--localpair", "--maxiterate", "1000",
                         "--amino", "--quiet", "--thread", THREADS,
                         shQuote(aa_in)), stdout = aa_out, stderr = FALSE)
  if (st != 0) stop("MAFFT failed on ", base)

  aln_aa <- readAAStringSet(aa_out)
  aln_aa <- aln_aa[names(dna)]          # restore input order
  unlink(c(aa_in, aa_out))

  nt <- vapply(seq_along(dna), function(i)
    backtranslate(as.character(aln_aa[[i]]), codons_of(as.character(dna[[i]]))),
    character(1))

  out <- DNAStringSet(nt); names(out) <- names(dna)
  L <- unique(width(out))
  if (length(L) != 1) stop(base, ": back-translated lengths differ")
  if (L %% 3 != 0)    stop(base, ": aligned length ", L, " is not a multiple of 3")

  path <- file.path(CDS_DIR, sprintf("%s_codon_aligned.fasta", base))
  writeXStringSet(out, path)

  gapfrac <- sum(vapply(as.character(out),
                        function(s) lengths(regmatches(s, gregexpr("-", s))),
                        numeric(1))) / (length(out) * L)

  cat(sprintf("  %-34s %3d seqs  %4d bp  %4d codons  gaps %.3f  stops stripped %d\n",
              basename(path), length(out), L, L / 3, gapfrac, n_stop))

  rows[[length(rows) + 1]] <- data.frame(
    segment = seg, gene = gene, n_seqs = length(out),
    aln_length_nt = L, n_codons = L / 3,
    gap_fraction = round(gapfrac, 4), terminal_stops_stripped = n_stop,
    stringsAsFactors = FALSE)
}

st <- do.call(rbind, rows)
utils::write.csv(st, STATS, row.names = FALSE)

cat("\n  wrote ", STATS, "\n", sep = "")
cat("\n  Every alignment length is a multiple of 3 and no gap can split a\n")
cat("  codon, because gaps were introduced at the protein level. These are\n")
cat("  the alignments for BUSTED, MEME and FUBAR.\n\n")