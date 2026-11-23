## 00_validate_download.R ---------------------------------------------------
## Gate between the NCBI Virus download and everything downstream.
##
## The first download attempt looked fine and was unusable: the subtype filter
## had not applied (half the records were H1N1), the date filter had not
## applied (nothing after 2017), and the result set was the curated RefSeq
## subset rather than the real search. This script catches all three before
## any expensive step runs.
##
## Usage:  Rscript scripts/00_validate_download.R
## Exits non-zero on FAIL so it can gate a Makefile or shell pipeline.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(Biostrings)
})

## ---- Config ---------------------------------------------------------------

FASTA_PATH <- "data/raw/sequences.fasta"
META_PATH  <- "data/raw/metadata.csv"

EXPECTED_SUBTYPE <- "H3N2"
EXPECTED_HOST    <- "Homo sapiens"
YEAR_MIN         <- 2000
YEAR_MAX         <- 2025
MIN_RECORDS      <- 10000   # a real filtered pull is far larger than this
MAX_GAP_YEARS    <- 2       # tolerated consecutive years with zero records

## ---- Reporting helpers ----------------------------------------------------

results <- list()

check <- function(name, passed, detail = "") {
  status <- if (isTRUE(passed)) "PASS" else "FAIL"
  results[[length(results) + 1]] <<- list(name = name, status = status,
                                          detail = detail)
  cat(sprintf("  [%s] %-34s %s\n", status, name, detail))
  invisible(passed)
}

warn <- function(name, detail = "") {
  results[[length(results) + 1]] <<- list(name = name, status = "WARN",
                                          detail = detail)
  cat(sprintf("  [WARN] %-34s %s\n", name, detail))
}

hr <- function(title = NULL) {
  cat("\n", strrep("-", 72), "\n", sep = "")
  if (!is.null(title)) cat(title, "\n", strrep("-", 72), "\n", sep = "")
}

## ---- Load -----------------------------------------------------------------

hr("FILES")

if (!file.exists(META_PATH))  stop("Missing: ", META_PATH,
                                   "\nPut the NCBI Virus CSV there first.")
if (!file.exists(FASTA_PATH)) stop("Missing: ", FASTA_PATH,
                                   "\nPut the NCBI Virus FASTA there first.")

cat(sprintf("  metadata : %s (%.1f MB)\n", META_PATH,
            file.size(META_PATH) / 1024^2))
cat(sprintf("  sequences: %s (%.1f MB)\n", FASTA_PATH,
            file.size(FASTA_PATH) / 1024^2))

meta <- read_csv(META_PATH, show_col_types = FALSE,
                 progress = FALSE, guess_max = 50000)

## NCBI Virus column names shift between releases; normalise the ones we need.
pick <- function(df, ...) {
  for (nm in c(...)) if (nm %in% names(df)) return(nm)
  NA_character_
}
col_acc  <- pick(meta, "Accession")
col_sub  <- pick(meta, "Genotype", "Serotype", "Subtype")
col_host <- pick(meta, "Host")
col_date <- pick(meta, "Collection_Date", "Collection Date")
col_comp <- pick(meta, "Nuc_Completeness", "Completeness")
col_iso  <- pick(meta, "Isolate", "Strain", "Isolate_Name")
col_geo  <- pick(meta, "Geo_Location", "Country", "Geographic Location")

hr("COLUMN MAPPING")
for (p in list(c("accession", col_acc), c("subtype", col_sub),
               c("host", col_host), c("collection date", col_date),
               c("completeness", col_comp), c("isolate/strain", col_iso),
               c("geo location", col_geo))) {
  cat(sprintf("  %-16s -> %s\n", p[1],
              if (is.na(p[2])) "** NOT FOUND **" else p[2]))
}

## ---- Check 1: record count ------------------------------------------------

hr("CHECKS")

n <- nrow(meta)
check("record count",
      n >= MIN_RECORDS,
      sprintf("%s records%s", format(n, big.mark = ","),
              if (n < MIN_RECORDS)
                sprintf(" -- expected >= %s; filters likely did not apply",
                        format(MIN_RECORDS, big.mark = ",")) else ""))

## ---- Check 2: subtype purity ----------------------------------------------

if (!is.na(col_sub)) {
  sub_tab <- sort(table(meta[[col_sub]]), decreasing = TRUE)
  n_target <- sum(meta[[col_sub]] == EXPECTED_SUBTYPE, na.rm = TRUE)
  frac <- n_target / n
  check("subtype purity",
        frac >= 0.99,
        sprintf("%.1f%% %s (%s of %s)", 100 * frac, EXPECTED_SUBTYPE,
                format(n_target, big.mark = ","), format(n, big.mark = ",")))
  if (frac < 0.99) {
    cat("         contaminating subtypes:\n")
    other <- sub_tab[names(sub_tab) != EXPECTED_SUBTYPE]
    for (i in seq_len(min(6, length(other)))) {
      cat(sprintf("           %-10s %s\n", names(other)[i],
                  format(other[i], big.mark = ",")))
    }
  }
} else {
  warn("subtype purity", "no subtype column found -- check manually")
}

## ---- Check 3: host purity -------------------------------------------------

if (!is.na(col_host)) {
  n_host <- sum(meta[[col_host]] == EXPECTED_HOST, na.rm = TRUE)
  check("host purity",
        n_host / n >= 0.99,
        sprintf("%.1f%% %s", 100 * n_host / n, EXPECTED_HOST))
} else {
  warn("host purity", "no host column found")
}

## ---- Check 4: completeness ------------------------------------------------

if (!is.na(col_comp)) {
  n_comp <- sum(tolower(meta[[col_comp]]) == "complete", na.rm = TRUE)
  check("nucleotide completeness",
        n_comp / n >= 0.99,
        sprintf("%.1f%% complete", 100 * n_comp / n))
} else {
  warn("nucleotide completeness", "no completeness column found")
}

## ---- Check 5: date coverage -----------------------------------------------

if (!is.na(col_date)) {
  yr <- suppressWarnings(as.integer(str_extract(meta[[col_date]], "^\\d{4}")))
  n_missing <- sum(is.na(yr))
  in_range  <- yr >= YEAR_MIN & yr <= YEAR_MAX

  check("date range",
        sum(in_range, na.rm = TRUE) / n >= 0.95,
        sprintf("observed %s-%s; %.1f%% inside %d-%d",
                min(yr, na.rm = TRUE), max(yr, na.rm = TRUE),
                100 * sum(in_range, na.rm = TRUE) / n, YEAR_MIN, YEAR_MAX))

  ## Recent years are the ones a mis-set date filter silently drops.
  recent <- sum(yr >= 2018, na.rm = TRUE)
  check("recent years present (2018+)",
        recent > 0,
        sprintf("%s records from 2018 or later", format(recent, big.mark = ",")))

  ## Per-year coverage: every year needs enough records to subsample 6 strains.
  yr_tab <- table(factor(yr[in_range], levels = YEAR_MIN:YEAR_MAX))
  empty  <- names(yr_tab)[yr_tab == 0]
  thin   <- names(yr_tab)[yr_tab > 0 & yr_tab < 50]

  check("no year gaps",
        length(empty) <= MAX_GAP_YEARS,
        if (length(empty)) paste("empty:", paste(empty, collapse = ", "))
        else "all years represented")

  if (length(thin)) {
    warn("thin years (<50 records)", paste(thin, collapse = ", "))
  }

  if (n_missing > 0) {
    warn("missing collection dates",
         sprintf("%s records (%.1f%%) -- these get dropped in stage 1",
                 format(n_missing, big.mark = ","), 100 * n_missing / n))
  }

  cat("\n  records per year:\n")
  for (y in YEAR_MIN:YEAR_MAX) {
    cnt <- as.integer(yr_tab[as.character(y)])
    bar <- strrep("#", min(40, ceiling(cnt / max(1, max(yr_tab)) * 40)))
    cat(sprintf("    %d  %7s  %s\n", y, format(cnt, big.mark = ","), bar))
  }
} else {
  warn("date coverage", "no collection date column found")
}

## ---- Check 6: FASTA headers parse ------------------------------------------

hr("FASTA")

hdr <- readLines(FASTA_PATH, n = 5000)
hdr <- hdr[startsWith(hdr, ">")]

cat("  first 3 headers:\n")
for (h in head(hdr, 3)) cat("    ", substr(h, 1, 100), "\n", sep = "")

## Segment number: either a pipe-delimited field from the custom defline, or
## "segment N" in the free-text definition.
seg_from_header <- function(x) {
  s <- suppressWarnings(as.integer(str_match(x, "segment[ _]?(\\d)")[, 2]))
  s
}
segs <- seg_from_header(hdr)
check("segment parseable from header",
      mean(!is.na(segs)) >= 0.95,
      sprintf("%.1f%% of sampled headers", 100 * mean(!is.na(segs))))

if (any(!is.na(segs))) {
  st <- table(segs)
  cat("  segment distribution in sample:\n")
  for (s in names(st)) cat(sprintf("    segment %s: %s\n", s,
                                   format(st[s], big.mark = ",")))
  check("all 8 segments present",
        length(unique(na.omit(segs))) == 8,
        sprintf("%d distinct segments seen", length(unique(na.omit(segs)))))
}

date_in_header <- mean(str_detect(hdr, "\\d{4}-\\d{2}-\\d{2}"))
if (date_in_header < 0.5) {
  warn("collection date in header",
       sprintf("only %.0f%% -- stage 1 will join dates from the CSV instead",
               100 * date_in_header))
}

## ---- Check 7: strain completeness potential --------------------------------

if (!is.na(col_iso) && !is.na(col_date)) {
  hr("STRAIN COMPLETENESS (estimate)")

  per_strain <- meta |>
    filter(!is.na(.data[[col_iso]]), .data[[col_iso]] != "") |>
    count(strain = .data[[col_iso]], name = "n_records")

  full8 <- sum(per_strain$n_records >= 8)
  cat(sprintf("  distinct strains           : %s\n",
              format(nrow(per_strain), big.mark = ",")))
  cat(sprintf("  strains with >= 8 records  : %s\n",
              format(full8, big.mark = ",")))

  check("enough complete strains",
        full8 >= 200,
        sprintf("%s strains with 8+ records (need ~150 after filtering)",
                format(full8, big.mark = ",")))
}

## ---- Verdict ---------------------------------------------------------------

hr("VERDICT")

statuses <- vapply(results, function(r) r$status, character(1))
n_fail <- sum(statuses == "FAIL")
n_warn <- sum(statuses == "WARN")

cat(sprintf("  %d passed, %d warnings, %d failures\n",
            sum(statuses == "PASS"), n_warn, n_fail))

if (n_fail > 0) {
  cat("\n  FAILED CHECKS:\n")
  for (r in results) {
    if (r$status == "FAIL") cat(sprintf("    - %s: %s\n", r$name, r$detail))
  }
  cat("\n  Do not proceed. Re-pull from NCBI Virus following README Step 2-3.\n")
  cat("  The record count on the results page is the quickest tell: if it\n")
  cat("  reads a few thousand rather than hundreds of thousands, the filters\n")
  cat("  have not applied.\n\n")
  quit(status = 1)
}

if (n_warn > 0) {
  cat("\n  Warnings are not blocking, but read them -- they shape stage 1.\n")
}

cat("\n  Download looks good. Next: scripts/01_match_subsample.R\n\n")