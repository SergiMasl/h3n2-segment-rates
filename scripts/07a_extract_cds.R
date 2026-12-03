## 07a_extract_cds.R --------------------------------------------------------
## Pull annotated coding sequences from GenBank for the 416 panel accessions.
##
## Why this exists. The stage 3 alignments are whole genome segments, 5' and
## 3' UTRs included. That is correct for the clock -- you want the rate across
## the segment -- but it is wrong for HyPhy. BUSTED, MEME and FUBAR all model
## codons, and an alignment whose first column is not a codon position yields
## confident nonsense rather than an error.
##
## Rather than guess ORFs, this takes GenBank's own CDS annotations via
## rettype=fasta_cds_na.
##
## Which CDS. Several segments encode more than one product, usually from a
## spliced or shifted frame: PB1/PB1-F2, PA/PA-X, M1/M2, NS1/NEP. The second
## product in each pair is far shorter, so the longest CDS per record is the
## one wanted in every case (PB1 2274 vs PB1-F2 273; M1 982 vs M2 ~294;
## NS1 693 vs NEP ~366). Taking the longest also sidesteps inconsistent gene
## naming across submissions. The gene name actually annotated is recorded so
## you can verify this held.
##
## M and NS therefore represent M1 and NS1 only. The overlapping products are
## in different reading frames and cannot share a codon alignment -- state
## this in the methods.
##
## In:   data/processed/accessions_final.txt, data/processed/metadata.csv
## Out:  data/raw/cds_raw.fasta                      everything as fetched
##       data/processed/cds/segment{N}_{GENE}_cds.fasta   unaligned, per segment
##       results/cds_summary.csv
##
## Usage:  Rscript scripts/07a_extract_cds.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(rentrez); library(Biostrings)
})

ACC_FILE  <- "data/processed/accessions_final.txt"
META_FILE <- "data/processed/metadata.csv"
RAW_CDS   <- "data/raw/cds_raw.fasta"
OUT_DIR   <- "data/processed/cds"
SUMMARY   <- "results/cds_summary.csv"
BATCH     <- 100

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

key <- Sys.getenv("NCBI_API_KEY", unset = "")
delay <- if (nzchar(key)) { set_entrez_key(key); 0.11 } else 0.34

stopifnot(file.exists(ACC_FILE), file.exists(META_FILE))
accs <- readLines(ACC_FILE)
meta <- utils::read.csv(META_FILE, stringsAsFactors = FALSE, na.strings = "")

cat("Accessions:", length(accs), "  strains:", length(unique(meta$strain)), "\n\n")

## ---- Fetch (cached) --------------------------------------------------------

need <- TRUE
if (file.exists(RAW_CDS)) {
  have <- grep("^>", readLines(RAW_CDS), value = TRUE)
  stems <- unique(sub("^>lcl\\|(.+?)_cds_.*$", "\\1", have))
  if (all(sub("\\.\\d+$", "", accs) %in% sub("\\.\\d+$", "", stems))) {
    cat("All accessions present in ", RAW_CDS, " -- skipping fetch.\n\n", sep = "")
    need <- FALSE
  }
}

if (need) {
  batches <- split(accs, ceiling(seq_along(accs) / BATCH))
  cat("Fetching CDS in", length(batches), "batches...\n")
  out <- character(0)
  for (i in seq_along(batches)) {
    cat("  batch ", i, "/", length(batches), "\n", sep = "")
    txt <- NULL
    for (attempt in 1:4) {
      txt <- try(entrez_fetch(db = "nuccore", id = batches[[i]],
                              rettype = "fasta_cds_na", retmode = "text"),
                 silent = TRUE)
      Sys.sleep(delay)
      if (!inherits(txt, "try-error")) break
      cat("    retry ", attempt, "\n", sep = "")
      Sys.sleep(2 * attempt)
    }
    if (inherits(txt, "try-error")) stop("Fetch failed at batch ", i)
    out <- c(out, txt)
  }
  writeLines(paste(out, collapse = ""), RAW_CDS)
  cat("\nWrote ", RAW_CDS, "\n\n", sep = "")
}

## ---- Parse -----------------------------------------------------------------

lines <- readLines(RAW_CDS); lines <- lines[nzchar(lines)]
idx <- which(startsWith(lines, ">"))
if (!length(idx)) stop("No sequences parsed from ", RAW_CDS)

seqs <- vapply(seq_along(idx), function(i) {
  from <- idx[i] + 1
  to   <- if (i < length(idx)) idx[i + 1] - 1 else length(lines)
  if (from > to) "" else paste(lines[from:to], collapse = "")
}, character(1))

hdr <- lines[idx]
cds <- data.frame(
  acc_stem = sub("^>lcl\\|(.+?)_cds_.*$", "\\1", hdr),
  gene     = ifelse(grepl("\\[gene=", hdr),
                    sub("^.*\\[gene=([^]]+)\\].*$", "\\1", hdr), NA_character_),
  seq      = seqs,
  len      = nchar(seqs),
  stringsAsFactors = FALSE
)
cds$acc_stem <- sub("\\.\\d+$", "", cds$acc_stem)
cat("Parsed ", nrow(cds), " CDS records for ",
    length(unique(cds$acc_stem)), " accessions.\n\n", sep = "")

## Longest CDS per record.
cds <- cds[order(cds$acc_stem, -cds$len), ]
best <- cds[!duplicated(cds$acc_stem), ]

## ---- Join to the panel -----------------------------------------------------

meta$acc_stem <- sub("\\.\\d+$", "", meta$accession)
j <- merge(meta, best[, c("acc_stem", "gene", "seq", "len")],
           by = "acc_stem", all.x = TRUE, suffixes = c("", "_cds"))

miss <- j[is.na(j$seq), ]
if (nrow(miss)) {
  cat("WARNING: no CDS returned for", nrow(miss), "accessions:\n")
  print(utils::head(miss[, c("accession", "strain", "gene")], 10))
}

sanitise <- function(x) {
  x <- gsub("[ /]", "_", x); x <- gsub("[(),:;'\"\\[\\]]", "", x)
  gsub("_+", "_", x)
}

## ---- Write per segment, with checks ---------------------------------------

cat("WRITING PER-SEGMENT CDS\n")
rows <- list()

for (s in sort(unique(j$segment))) {
  d <- j[j$segment == s & !is.na(j$seq), ]
  if (!nrow(d)) next
  gene_dir <- d$gene[1]
  annot <- paste(sort(unique(na.omit(d$gene_cds))), collapse = "/")

  dna  <- Biostrings::DNAStringSet(d$seq)
  names(dna) <- sprintf("%s|%s", sanitise(d$strain), d$collection_date)

  mod3  <- sum(d$len %% 3 == 0)
  trimmed <- Biostrings::subseq(dna, 1, width(dna) - (width(dna) %% 3))
  aa    <- suppressWarnings(Biostrings::translate(trimmed, if.fuzzy.codon = "X"))
  inner <- vapply(as.character(aa), function(p)
    grepl("\\*", substr(p, 1, nchar(p) - 1)), logical(1))

  path <- file.path(OUT_DIR, sprintf("segment%d_%s_cds.fasta", s, gene_dir))
  Biostrings::writeXStringSet(dna, path)

  cat(sprintf("  %-26s %3d seqs  len %4d-%4d  mod3 %2d/%2d  internal stops %d  [%s]\n",
              basename(path), length(dna), min(d$len), max(d$len),
              mod3, nrow(d), sum(inner), annot))

  rows[[length(rows) + 1]] <- data.frame(
    segment = s, gene = gene_dir, annotated_genes = annot,
    n_seqs = length(dna), min_len = min(d$len), max_len = max(d$len),
    n_multiple_of_3 = mod3, n_internal_stops = sum(inner),
    stringsAsFactors = FALSE)
}

utils::write.csv(do.call(rbind, rows), SUMMARY, row.names = FALSE)

cat("\n  wrote ", SUMMARY, "\n", sep = "")
cat("\n  Read the checks above before aligning:\n")
cat("   - every segment should have the same sequence count as the panel\n")
cat("   - 'internal stops' must be 0; anything else means a frame problem\n")
cat("   - annotated gene names confirm the longest-CDS rule picked the right\n")
cat("     product (expect M1 for segment 7 and NS1 for segment 8)\n\n")