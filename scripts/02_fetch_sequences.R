## 02_fetch_sequences.R -----------------------------------------------------
## Fetch nucleotide sequences for the 416 accessions selected by
## 01_match_subsample.R and write one unaligned FASTA per segment.
##
## Only the final panel is downloaded (~416 sequences, a few hundred KB),
## not the full GenBank holdings.
##
## Headers are written as:   STRAIN|YYYY-MM-DD
## so IQ-TREE, TreeTime and MrBayes can all parse tip dates from the name.
##
## Outputs:
##   data/raw/sequences_raw.fasta                 everything as fetched
##   data/processed/segment{1..8}_{GENE}.fasta    per segment, renamed headers
##
## Usage:  Rscript scripts/02_fetch_sequences.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(rentrez); library(readr); library(dplyr); library(stringr); library(purrr)
})

ACC_FILE   <- "data/processed/accessions_final.txt"
META_FILE  <- "data/processed/metadata.csv"
RAW_FASTA  <- "data/raw/sequences_raw.fasta"
OUT_DIR    <- "data/processed"
BATCH      <- 100

## NCBI API key raises 3 -> 10 requests/sec. Optional at this size.
key <- Sys.getenv("NCBI_API_KEY", unset = "")
if (nzchar(key)) { set_entrez_key(key); delay <- 0.11 } else { delay <- 0.34 }

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Load the panel -------------------------------------------------------

if (!file.exists(ACC_FILE)) stop("Missing ", ACC_FILE,
                                 " -- run 01_match_subsample.R first.")

accs <- readLines(ACC_FILE)
meta <- read_csv(META_FILE, show_col_types = FALSE)

cat("Accessions to fetch:", length(accs), "\n")
cat("Strains:", n_distinct(meta$strain), "\n\n")

## ---- Fetch ----------------------------------------------------------------
## Cached: if the raw FASTA already holds every accession, skip the download.

need_fetch <- TRUE
if (file.exists(RAW_FASTA)) {
  have <- readLines(RAW_FASTA)
  have <- str_match(have[startsWith(have, ">")], "^>(\\S+)")[, 2]
  if (all(accs %in% have)) {
    cat("All accessions already present in ", RAW_FASTA, " -- skipping fetch.\n",
        sep = "")
    need_fetch <- FALSE
  }
}

if (need_fetch) {
  batches <- split(accs, ceiling(seq_along(accs) / BATCH))
  cat("Fetching in", length(batches), "batches of up to", BATCH, "...\n")

  out <- character(0)
  for (i in seq_along(batches)) {
    cat("  batch ", i, "/", length(batches), "\n", sep = "")
    txt <- NULL
    for (attempt in 1:4) {
      txt <- try(entrez_fetch(db = "nuccore", id = batches[[i]],
                              rettype = "fasta", retmode = "text"),
                 silent = TRUE)
      Sys.sleep(delay)
      if (!inherits(txt, "try-error")) break
      cat("    retry ", attempt, "\n", sep = "")
      Sys.sleep(2 * attempt)
    }
    if (inherits(txt, "try-error") || is.null(txt)) {
      stop("Fetch failed for batch ", i, ". Re-run; completed batches are kept.")
    }
    out <- c(out, txt)
  }

  writeLines(paste(out, collapse = ""), RAW_FASTA)
  cat("\nWrote ", RAW_FASTA, "\n", sep = "")
}

## ---- Parse the FASTA ------------------------------------------------------

lines <- readLines(RAW_FASTA)
lines <- lines[nzchar(lines)]
idx   <- which(startsWith(lines, ">"))

seqs <- tibble(
  header = lines[idx],
  seq = map_chr(seq_along(idx), function(i) {
    from <- idx[i] + 1
    to   <- if (i < length(idx)) idx[i + 1] - 1 else length(lines)
    if (from > to) "" else paste(lines[from:to], collapse = "")
  })
) |>
  mutate(
    accession = str_match(header, "^>(\\S+)")[, 2],
    ## join key without the version suffix, in case of version drift
    acc_stem  = str_remove(accession, "\\.\\d+$"),
    length    = nchar(seq)
  )

cat("\nParsed ", nrow(seqs), " sequences from FASTA.\n", sep = "")

## ---- Join to the panel metadata -------------------------------------------

joined <- meta |>
  mutate(acc_stem = str_remove(accession, "\\.\\d+$")) |>
  left_join(select(seqs, acc_stem, seq, fetched_length = length),
            by = "acc_stem")

missing <- filter(joined, is.na(seq))
if (nrow(missing) > 0) {
  cat("\nWARNING: ", nrow(missing), " accessions returned no sequence:\n", sep = "")
  print(as.data.frame(head(select(missing, accession, strain, gene), 10)))
  cat("Affected strains will be incomplete. Consider dropping them.\n")
}

## Length sanity: fetched length should match the metadata length.
mismatch <- joined |>
  filter(!is.na(seq), abs(fetched_length - length) > 0)
if (nrow(mismatch) > 0) {
  cat("\nNote: ", nrow(mismatch),
      " sequences differ in length from the metadata record ",
      "(usually trailing-N trimming; harmless).\n", sep = "")
}

## ---- Write per-segment FASTA ----------------------------------------------
## Header = STRAIN|DATE. Strain names are sanitised: Newick forbids
## ( ) : ; , and whitespace, and several tools dislike '/' in tip labels.

sanitise <- function(x) {
  x |>
    str_replace_all("[ /]", "_") |>
    str_replace_all("[(),:;'\"\\[\\]]", "") |>
    str_replace_all("_+", "_")
}

cat("\nWriting per-segment FASTA:\n")

written <- joined |>
  filter(!is.na(seq)) |>
  group_by(segment, gene) |>
  group_map(function(d, k) {
    hdr <- sprintf(">%s|%s", sanitise(d$strain), d$collection_date)
    path <- file.path(OUT_DIR, sprintf("segment%d_%s.fasta", k$segment, k$gene))
    writeLines(as.vector(rbind(hdr, d$seq)), path)
    cat(sprintf("  %-28s %3d sequences   mean length %6.0f bp\n",
                basename(path), nrow(d), mean(nchar(d$seq))))
    tibble(segment = k$segment, gene = k$gene, n = nrow(d), path = path)
  }, .keep = TRUE) |>
  bind_rows()

## ---- Checks ---------------------------------------------------------------

cat("\nCHECKS\n")

n_expected <- n_distinct(meta$strain)
ok_counts <- all(written$n == n_expected)
cat(sprintf("  [%s] every segment has %d sequences\n",
            if (ok_counts) "PASS" else "FAIL", n_expected))
if (!ok_counts) {
  print(as.data.frame(filter(written, n != n_expected)))
}

## Tip labels must be identical across segments, or the per-segment trees
## are not comparable and the concatenation will fail.
labels <- map(written$path, function(p) {
  h <- readLines(p); sort(str_remove(h[startsWith(h, ">")], "^>"))
})
ok_labels <- length(unique(map_chr(labels, ~ paste(.x, collapse = "|")))) == 1
cat(sprintf("  [%s] tip labels identical across all 8 segments\n",
            if (ok_labels) "PASS" else "FAIL"))
if (!ok_labels) {
  cat("    Segments differ in their tip sets -- the design requires identical\n")
  cat("    taxa. Check for duplicate or inconsistent strain names.\n")
}

## Ambiguity: heavy N content distorts both rate and selection estimates.
amb <- joined |>
  filter(!is.na(seq)) |>
  mutate(n_frac = str_count(toupper(seq), "[^ACGT]") / nchar(seq)) |>
  filter(n_frac > 0.01)
if (nrow(amb) > 0) {
  cat(sprintf("  [WARN] %d sequences have >1%% ambiguous bases\n", nrow(amb)))
  print(as.data.frame(head(
    select(arrange(amb, desc(n_frac)), strain, gene, n_frac), 5)))
} else {
  cat("  [PASS] no sequence exceeds 1% ambiguous bases\n")
}

cat("\n  Next: scripts/03_align.sh\n\n")
