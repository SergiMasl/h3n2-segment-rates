## 07d_selection_summary.R --------------------------------------------------
## Parse HyPhy JSON into the tables the paper reads.
##
##   FUBAR   posterior probability per codon; a site is called positively
##           selected at Prob[alpha<beta] > 0.9 (the conventional threshold)
##   MEME    likelihood-ratio p-value per codon; called at p <= 0.05
##   BUSTED  one gene-wide p-value per segment
##
## Columns are located by header NAME, not by position, because HyPhy's column
## sets differ between methods and versions.
##
## In:   results/hyphy/segment{N}_{GENE}.{fubar,meme,busted}.json
## Out:  results/selection_summary.csv    one row per segment
##       results/selected_sites.csv       one row per positively selected codon
##
## Usage:  Rscript scripts/07d_selection_summary.R
##         Rscript scripts/07d_selection_summary.R 0.95 0.01   (pp, p cutoffs)
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(jsonlite))

HY_DIR  <- "results/hyphy"
SUMMARY <- "results/selection_summary.csv"
SITES   <- "results/selected_sites.csv"

args   <- commandArgs(trailingOnly = TRUE)
PP_CUT <- if (length(args) >= 1) as.numeric(args[1]) else 0.90
P_CUT  <- if (length(args) >= 2) as.numeric(args[2]) else 0.05

SURFACE <- c("HA", "NA")

## ---- Helpers ---------------------------------------------------------------

mle_table <- function(j) {
  m <- j$MLE
  if (is.null(m) || is.null(m$content) || is.null(m$headers)) return(NULL)
  hdr <- vapply(m$headers, function(h) as.character(h[[1]]), character(1))
  part <- m$content[[1]]
  mat <- if (is.matrix(part)) part else
           do.call(rbind, lapply(part, function(r) as.numeric(unlist(r))))
  if (is.null(mat)) return(NULL)
  mat <- mat[, seq_len(min(ncol(mat), length(hdr))), drop = FALSE]
  colnames(mat) <- hdr[seq_len(ncol(mat))]
  as.data.frame(mat, stringsAsFactors = FALSE)
}

## HyPhy writes JSON incrementally, so a file belonging to a run still in
## progress parses as truncated. Skip those rather than failing the summary.
read_json_safe <- function(f) {
  j <- try(fromJSON(f, simplifyVector = TRUE), silent = TRUE)
  if (inherits(j, "try-error")) return(NULL)
  j
}

col_like <- function(df, patterns) {
  for (p in patterns) {
    j <- which(tolower(names(df)) == tolower(p))
    if (length(j)) return(names(df)[j[1]])
  }
  for (p in patterns) {
    j <- grep(p, names(df), fixed = TRUE)
    if (length(j)) return(names(df)[j[1]])
  }
  NA_character_
}

jsons <- Sys.glob(file.path(HY_DIR, "segment[1-8]_*.*.json"))
if (!length(jsons)) stop("No HyPhy JSON in ", HY_DIR)

bases <- unique(sub("\\.(fubar|meme|busted)\\.json$", "", basename(jsons)))
bases <- bases[order(as.integer(sub("^segment([0-9]+)_.*$", "\\1", bases)))]

rows <- list(); site_rows <- list()

cat("\nPARSING\n")

for (base in bases) {
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)
  cls  <- if (gene %in% SURFACE) "surface" else "internal"

  n_codons <- NA_integer_
  fub_n <- meme_n <- NA_integer_
  mean_a <- mean_b <- dnds <- NA_real_
  busted_p <- busted_lrt <- NA_real_

  ## ---- FUBAR --------------------------------------------------------------
  f <- file.path(HY_DIR, paste0(base, ".fubar.json"))
  if (file.exists(f)) {
    j  <- read_json_safe(f)
    if (is.null(j)) cat(sprintf("  %-16s fubar  (incomplete, still running)\n", base))
    tb <- if (is.null(j)) NULL else mle_table(j)
    if (!is.null(tb)) {
      ca <- col_like(tb, "alpha")
      cb <- col_like(tb, "beta")
      cp <- col_like(tb, c("Prob[alpha<beta]", "alpha<beta"))
      n_codons <- nrow(tb)
      if (!is.na(ca)) mean_a <- mean(tb[[ca]], na.rm = TRUE)
      if (!is.na(cb)) mean_b <- mean(tb[[cb]], na.rm = TRUE)
      if (!is.na(ca) && !is.na(cb) && sum(tb[[ca]], na.rm = TRUE) > 0)
        dnds <- sum(tb[[cb]], na.rm = TRUE) / sum(tb[[ca]], na.rm = TRUE)
      if (!is.na(cp)) {
        hit <- which(tb[[cp]] > PP_CUT)
        fub_n <- length(hit)
        if (length(hit))
          site_rows[[length(site_rows) + 1]] <- data.frame(
            segment = seg, gene = gene, class = cls, method = "FUBAR",
            codon = hit, statistic = round(tb[[cp]][hit], 4),
            stringsAsFactors = FALSE)
      }
    }
    if (!is.null(tb))
      cat(sprintf("  %-16s fubar  %4d codons  %3d sites pp>%.2f\n",
                  base, n_codons, fub_n, PP_CUT))
  }

  ## ---- MEME ---------------------------------------------------------------
  f <- file.path(HY_DIR, paste0(base, ".meme.json"))
  if (file.exists(f)) {
    j  <- read_json_safe(f)
    if (is.null(j)) cat(sprintf("  %-16s meme   (incomplete, still running)\n", base))
    tb <- if (is.null(j)) NULL else mle_table(j)
    if (!is.null(tb)) {
      cpv <- col_like(tb, c("p-value", "p value", "pvalue"))
      if (is.na(n_codons)) n_codons <- nrow(tb)
      if (!is.na(cpv)) {
        hit <- which(tb[[cpv]] <= P_CUT)
        meme_n <- length(hit)
        if (length(hit))
          site_rows[[length(site_rows) + 1]] <- data.frame(
            segment = seg, gene = gene, class = cls, method = "MEME",
            codon = hit, statistic = signif(tb[[cpv]][hit], 4),
            stringsAsFactors = FALSE)
      }
    }
    if (!is.null(tb))
      cat(sprintf("  %-16s meme   %4s codons  %3d sites p<=%.2f\n",
                  base, n_codons, meme_n, P_CUT))
  }

  ## ---- BUSTED -------------------------------------------------------------
  f <- file.path(HY_DIR, paste0(base, ".busted.json"))
  if (file.exists(f)) {
    j <- read_json_safe(f)
    tr <- if (is.null(j)) NULL else j[["test results"]]
    if (!is.null(tr)) {
      pv <- tr[["p-value"]]; lr <- tr[["LRT"]]
      if (!is.null(pv)) busted_p   <- as.numeric(pv)[1]
      if (!is.null(lr)) busted_lrt <- as.numeric(lr)[1]
    }
    cat(sprintf("  %-16s busted p = %s\n", base,
                ifelse(is.na(busted_p),
                       if (is.null(j)) "(incomplete)" else "NA",
                       format.pval(busted_p, digits = 3))))
  }

  rows[[length(rows) + 1]] <- data.frame(
    segment = seg, gene = gene, class = cls, n_codons = n_codons,
    fubar_sites = fub_n, meme_sites = meme_n,
    busted_p = busted_p, busted_lrt = busted_lrt,
    mean_alpha = mean_a, mean_beta = mean_b, dnds = dnds,
    stringsAsFactors = FALSE)
}

sm <- do.call(rbind, rows)
sm$fubar_per_100 <- round(100 * sm$fubar_sites / sm$n_codons, 2)
sm$meme_per_100  <- round(100 * sm$meme_sites  / sm$n_codons, 2)
utils::write.csv(sm, SUMMARY, row.names = FALSE)

if (length(site_rows)) {
  st <- do.call(rbind, site_rows)
  st <- st[order(st$segment, st$method, st$codon), ]
  utils::write.csv(st, SITES, row.names = FALSE)
}

## ---- Report ----------------------------------------------------------------

cat("\nSELECTION BY SEGMENT\n\n")
cat(sprintf("  %-5s %-9s %8s %7s %7s %8s %8s %8s\n",
            "gene", "class", "codons", "FUBAR", "MEME", "per100", "dN/dS", "BUSTED p"))
for (k in seq_len(nrow(sm))) {
  cat(sprintf("  %-5s %-9s %8s %7s %7s %8s %8s %8s\n",
              sm$gene[k], sm$class[k],
              ifelse(is.na(sm$n_codons[k]), "-", sm$n_codons[k]),
              ifelse(is.na(sm$fubar_sites[k]), "-", sm$fubar_sites[k]),
              ifelse(is.na(sm$meme_sites[k]), "-", sm$meme_sites[k]),
              ifelse(is.na(sm$fubar_per_100[k]), "-", sprintf("%.2f", sm$fubar_per_100[k])),
              ifelse(is.na(sm$dnds[k]), "-", sprintf("%.3f", sm$dnds[k])),
              ifelse(is.na(sm$busted_p[k]), "-", format.pval(sm$busted_p[k], digits = 2))))
}

sf <- sm[sm$class == "surface", ]; it <- sm[sm$class == "internal", ]
if (nrow(sf) && nrow(it) && any(!is.na(sm$fubar_per_100))) {
  cat(sprintf("\n  positively selected sites per 100 codons (FUBAR pp>%.2f)\n", PP_CUT))
  cat(sprintf("    surface  mean %.2f   internal mean %.2f\n",
              mean(sf$fubar_per_100, na.rm = TRUE),
              mean(it$fubar_per_100, na.rm = TRUE)))
}

cat("\n  wrote ", SUMMARY, "\n", sep = "")
if (length(site_rows)) cat("  wrote ", SITES, "\n", sep = "")
cat("\n  Note: dN/dS here is the ratio of summed FUBAR beta to summed alpha\n")
cat("  across codons -- a descriptive gene-wide summary, not a fitted\n")
cat("  model parameter. Use BUSTED for the gene-wide test.\n\n")