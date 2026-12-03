## 01_match_subsample.R -----------------------------------------------------
## Reduce the full NCBI Virus metadata table (~878k records) to a strain-matched
## panel of ~52 H3N2 strains with all eight genome segments present.
##
## Written against the real column names in data/raw/metadata.csv:
##   Accession, Organism_Name, Isolate_Strain, Segment, Length,
##   Nuc_Completeness, Geo_Location, Host, Collection_Date, Release_Date
##
## Outputs:
##   data/processed/metadata.csv            final panel, one row per seq
##   data/processed/accessions_final.txt    accession list for exact repro
##   data/processed/sampling_summary.csv    realised strains per year
##   data/processed/attrition.csv           record counts at each filter step
##
## Usage:  Rscript scripts/01_match_subsample.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr); library(tidyr)
  library(purrr); library(tibble)
})

## Defined up here because it is used inside summarise() below.
`%||%` <- function(a, b) if (length(a) == 0 || is.na(a[1])) b else a[1]

## ---- Config ---------------------------------------------------------------

IN_CSV       <- "data/raw/metadata.csv"
OUT_DIR      <- "data/processed"

YEAR_MIN     <- 2000
YEAR_MAX     <- 2025
PER_YEAR     <- 2        # PI guidance: ~50 strains total is plenty
SEED         <- 20261123

## Full-length thresholds. NCBI's Nuc_Completeness flag is unusable for
## segmented viruses (it is judged against the whole genome), so completeness
## is enforced by length. Reference lengths are A/Hong Kong/1/1968-like;
## minimums allow terminal truncation but exclude genuine fragments.
SEGMENTS <- tibble::tribble(
  ~segment, ~gene, ~class,      ~ref_len, ~min_len, ~max_len,
  1L, "PB2", "internal", 2341L, 2250L, 2400L,
  2L, "PB1", "internal", 2341L, 2250L, 2400L,
  3L, "PA",  "internal", 2233L, 2150L, 2290L,
  4L, "HA",  "surface",  1778L, 1650L, 1830L,
  5L, "NP",  "internal", 1565L, 1450L, 1620L,
  6L, "NA",  "surface",  1413L, 1350L, 1480L,
  7L, "M",   "internal", 1027L,  950L, 1080L,
  8L, "NS",  "internal",  890L,  820L,  940L
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

attrition <- tibble(step = character(), records = integer(), strains = integer())
note <- function(step, df) {
  n_s <- if ("strain" %in% names(df)) n_distinct(df$strain) else NA_integer_
  attrition <<- add_row(attrition, step = step,
                        records = nrow(df), strains = n_s)
  cat(sprintf("  %-42s %9s records  %7s strains\n", step,
              format(nrow(df), big.mark = ","),
              if (is.na(n_s)) "-" else format(n_s, big.mark = ",")))
  invisible(df)
}

## ---- Load -----------------------------------------------------------------

cat("\nReading ", IN_CSV, " ...\n", sep = "")
if (!file.exists(IN_CSV)) stop("Missing ", IN_CSV, " -- see DATA.md")

raw <- read_csv(
  IN_CSV,
  col_types = cols(.default = col_character(), Length = col_double()),
  progress = FALSE
)

## Nuc_Completeness is optional -- we do not use it (see DATA.md), but older
## downloads include it. Genotype IS required.
if (!"Genotype" %in% names(raw)) {
  stop("No 'Genotype' column in ", IN_CSV, ".\n",
       "Re-download from NCBI Virus with Genotype included -- subtype cannot ",
       "be recovered from Organism_Name, which is a bare 'Influenza A virus' ",
       "for almost every record. See DATA.md.")
}

cat("\nFILTERING\n")
note("0. raw download", raw)

## ---- Filter 1: subtype --------------------------------------------------
## Use the Genotype column, NOT Organism_Name. Organism_Name is a bare
## "Influenza A virus" for the overwhelming majority of records -- only a
## handful of (mostly RefSeq) entries carry the "(A/.../(H3N2))" parenthetical,
## and those skew to older deposits. Matching on it silently truncates the
## series around 2017. Genotype is well populated: ~490k H3N2 records spanning
## 2000-2025 in the November 2026 download.

dat <- raw |> filter(!is.na(Genotype), Genotype == "H3N2")
note("1. subtype H3N2 (from Genotype)", dat)

## ---- Filter 2: host --------------------------------------------------------

dat <- dat |> filter(Host == "Homo sapiens")
note("2. host Homo sapiens", dat)

## ---- Filter 3: segment is 1-8 ----------------------------------------------

dat <- dat |>
  mutate(segment = suppressWarnings(as.integer(Segment))) |>
  filter(!is.na(segment), segment %in% 1:8)
note("3. segment parseable, 1-8", dat)

## ---- Filter 4: usable collection date --------------------------------------
## Dates appear as YYYY-MM-DD, YYYY-MM, or YYYY. Tip dating wants precision,
## so record how precise each one is and prefer full dates when choosing
## between records for the same strain.

dat <- dat |>
  mutate(
    date_precision = case_when(
      str_detect(Collection_Date, "^\\d{4}-\\d{2}-\\d{2}$") ~ "day",
      str_detect(Collection_Date, "^\\d{4}-\\d{2}$")        ~ "month",
      str_detect(Collection_Date, "^\\d{4}$")               ~ "year",
      TRUE                                                  ~ NA_character_
    ),
    year = suppressWarnings(as.integer(str_sub(Collection_Date, 1, 4)))
  ) |>
  filter(!is.na(date_precision), !is.na(year),
         year >= YEAR_MIN, year <= YEAR_MAX)
note("4. usable collection date in range", dat)

cat("\n  date precision:\n")
dat |> count(date_precision) |> arrange(desc(n)) |>
  pwalk(function(date_precision, n)
    cat(sprintf("    %-6s %s\n", date_precision, format(n, big.mark = ","))))

## ---- Filter 5: full-length by segment --------------------------------------

dat <- dat |>
  left_join(SEGMENTS, by = "segment") |>
  filter(Length >= min_len, Length <= max_len)
note("5. full-length for its segment", dat)

## ---- Filter 6b: explicit QC exclusions -------------------------------------
## Strains removed after sequence-level QC (scripts/03b_qc_outliers.R).
## Neither Organism_Name nor Genotype reliably gives subtype, so wrong-subtype
## and chimeric records pass every metadata filter and can only be caught by
## looking at the sequences. One name per line; '#' comments allowed.

EXCLUDE_FILE <- "data/exclude_strains.txt"
if (file.exists(EXCLUDE_FILE)) {
  raw_excl <- trimws(readLines(EXCLUDE_FILE))
  raw_excl <- raw_excl[nzchar(raw_excl) & !startsWith(raw_excl, "#")]
  if (length(raw_excl)) {
    excl <- norm_strain(raw_excl)
    dat  <- dat |> filter(!(strain %in% excl))
    note(sprintf("6b. after %d QC exclusions", length(excl)), dat)
  }
}

## ---- Normalise strain names ------------------------------------------------
## The same isolate can appear with differing whitespace, case and punctuation
## across its eight records. Normalise before grouping. Imperfect
## normalisation drops a strain as incomplete rather than merging two
## different strains -- the safe failure direction.

norm_strain <- function(x) {
  x |>
    str_trim() |>
    str_replace_all("\\s+", " ") |>
    str_remove("\\s*\\(H3N2\\)\\s*$") |>
    str_to_upper()
}

dat <- dat |>
  filter(!is.na(Isolate_Strain), Isolate_Strain != "") |>
  mutate(strain = norm_strain(Isolate_Strain))
note("6. has a strain name", dat)

## ---- Filter 6b: explicit QC exclusions -------------------------------------
## Strains removed after sequence-level QC (scripts/03b_qc_outliers.R).
## Neither Organism_Name nor Genotype reliably gives subtype, so wrong-subtype
## and chimeric records pass every metadata filter and can only be caught by
## looking at the sequences. One name per line; '#' comments allowed.
## Must run after norm_strain() is defined and after dat$strain exists.

EXCLUDE_FILE <- "data/exclude_strains.txt"
if (file.exists(EXCLUDE_FILE)) {
  raw_excl <- trimws(readLines(EXCLUDE_FILE))
  raw_excl <- raw_excl[nzchar(raw_excl) & !startsWith(raw_excl, "#")]
  if (length(raw_excl)) {
    excl <- norm_strain(raw_excl)
    dat  <- dat |> filter(!(strain %in% excl))
    note(sprintf("6b. after %d QC exclusions", length(excl)), dat)
  }
}

## ---- Pick one record per strain x segment ----------------------------------
## Preference order: finer date precision, then longer sequence, then the
## alphabetically first accession (deterministic tie-break).

best <- dat |>
  mutate(prec_rank = match(date_precision, c("day", "month", "year"))) |>
  arrange(strain, segment, prec_rank, desc(Length), Accession) |>
  group_by(strain, segment) |>
  slice(1) |>
  ungroup()
note("7. one record per strain x segment", best)

## ---- Keep strains with all 8 segments --------------------------------------

complete_strains <- best |>
  count(strain, name = "n_seg") |>
  filter(n_seg == 8) |>
  pull(strain)

panel <- best |> filter(strain %in% complete_strains)
note("8. strains with all 8 segments", panel)

if (length(complete_strains) == 0) {
  stop("No strains have all 8 segments. Check the length thresholds in ",
       "SEGMENTS -- lowering them is the usual fix.")
}

## ---- Per-strain summary for subsampling ------------------------------------
## One row per strain: its year, its most common country, and how precise its
## dates are. Prefer strains whose dates are day-resolution, since tip dating
## is only as good as the dates.

strain_tbl <- panel |>
  group_by(strain) |>
  summarise(
    year       = first(year),
    date       = first(Collection_Date[date_precision == "day"]) %||% first(Collection_Date),
    n_day      = sum(date_precision == "day"),
    country    = {
      g <- str_trim(str_remove(Geo_Location, ":.*$"))
      names(sort(table(g[g != ""]), decreasing = TRUE))[1] %||% NA_character_
    },
    total_len  = sum(Length),
    .groups    = "drop"
  )

cat("\nCOMPLETE STRAINS PER YEAR (before subsampling)\n")
yr_avail <- strain_tbl |> count(year, name = "available")
for (y in YEAR_MIN:YEAR_MAX) {
  n <- yr_avail$available[yr_avail$year == y]
  n <- if (length(n) == 0) 0L else n
  flag <- if (n < PER_YEAR) "  <-- short" else ""
  cat(sprintf("  %d  %6s%s\n", y, format(n, big.mark = ","), flag))
}

## ---- Temporal subsample ----------------------------------------------------
## PER_YEAR strains per year. Within a year, spread across countries: take at
## most one strain per country until countries run out, then fill. Prefer
## strains with day-resolution dates.

pick_year <- function(df, k) {
  df <- df |> arrange(desc(n_day), desc(total_len))
  chosen <- character(0)
  used_countries <- character(0)
  ## first pass: one per country
  for (i in seq_len(nrow(df))) {
    if (length(chosen) >= k) break
    ctry <- df$country[i]
    if (is.na(ctry) || !(ctry %in% used_countries)) {
      chosen <- c(chosen, df$strain[i])
      if (!is.na(ctry)) used_countries <- c(used_countries, ctry)
    }
  }
  ## second pass: fill from whatever is left
  if (length(chosen) < k) {
    rest <- setdiff(df$strain, chosen)
    chosen <- c(chosen, head(rest, k - length(chosen)))
  }
  chosen
}

selected <- strain_tbl |>
  group_split(year) |>
  map(~ pick_year(.x, PER_YEAR)) |>
  unlist()

final <- panel |> filter(strain %in% selected)
note("9. after temporal subsample", final)

## ---- Outputs ---------------------------------------------------------------

final_out <- final |>
  select(accession = Accession, strain, segment, gene, class,
         collection_date = Collection_Date, date_precision,
         country = Geo_Location, length = Length,
         genotype = Genotype) |>
  arrange(segment, strain)

write_csv(final_out, file.path(OUT_DIR, "metadata.csv"))
writeLines(sort(unique(final_out$accession)),
           file.path(OUT_DIR, "accessions_final.txt"))

sampling <- final |>
  distinct(strain, year, country = str_trim(str_remove(Geo_Location, ":.*$"))) |>
  count(year, name = "strains_selected") |>
  right_join(tibble(year = YEAR_MIN:YEAR_MAX), by = "year") |>
  mutate(strains_selected = coalesce(strains_selected, 0L),
         target = PER_YEAR,
         shortfall = pmax(0L, target - strains_selected)) |>
  arrange(year)
write_csv(sampling, file.path(OUT_DIR, "sampling_summary.csv"))
write_csv(attrition, file.path(OUT_DIR, "attrition.csv"))

## ---- Report ----------------------------------------------------------------

n_strains <- n_distinct(final_out$strain)

cat("\n", strrep("=", 70), "\n", sep = "")
cat("RESULT\n")
cat(strrep("=", 70), "\n", sep = "")
cat(sprintf("  strains selected : %d  (target %d)\n",
            n_strains, PER_YEAR * (YEAR_MAX - YEAR_MIN + 1)))
cat(sprintf("  sequences        : %d  (= %d x 8)\n", nrow(final_out), n_strains))
cat(sprintf("  years covered    : %d of %d\n",
            sum(sampling$strains_selected > 0), nrow(sampling)))

short <- sampling |> filter(shortfall > 0)
if (nrow(short)) {
  cat("\n  Years below target:\n")
  pwalk(short, function(year, strains_selected, target, shortfall)
    cat(sprintf("    %d  got %d of %d\n", year, strains_selected, target)))
  cat("\n  Options: accept and document, lower YEAR_MIN, or relax the\n")
  cat("  length thresholds in SEGMENTS for the affected segments.\n")
}

cat("\n  per-segment sequence counts (should all equal n strains):\n")
final_out |> count(segment, gene) |>
  pwalk(function(segment, gene, n)
    cat(sprintf("    %d %-4s %4d\n", segment, gene, n)))

cat("\n  wrote:\n")
for (f in c("metadata.csv", "accessions_final.txt",
            "sampling_summary.csv", "attrition.csv")) {
  cat("    ", file.path(OUT_DIR, f), "\n", sep = "")
}

cat("\n  Next: fetch sequences for these accessions, then align.\n")
cat("  See DATA.md, 'Fetching the sequences'.\n\n")
