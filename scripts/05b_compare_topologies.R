## 05b_compare_topologies.R -------------------------------------------------
## Stage 5 results: MCMC convergence, and ML vs Bayesian topology agreement.
##
## Two things the paper needs from the Bayesian run:
##   1. a convergence table (ASDSF, PSRF, ESS) showing the chains are usable
##   2. the method comparison itself -- do ML and Bayesian inference recover
##      the same tree from the same alignment?
##
## Robinson-Foulds counts bipartitions present in one tree but not the other.
## Normalised by its maximum for an unrooted binary tree, 2(n-3), it reads as
## the fraction of possible splits the methods disagree about. The MrBayes
## consensus is majority-rule, so it may contain polytomies; unresolved nodes
## count as disagreement, which makes this a conservative comparison.
##
## In:   results/segment{1..8}_{GENE}.treefile          (ML, stage 4)
##       results/mrbayes/segment{1..8}_{GENE}.con.tre   (Bayesian, stage 5)
##       results/mrbayes/segment{1..8}_{GENE}.pstat
##       results/mrbayes/segment{1..8}_{GENE}.log
##       results/mrbayes/label_map.csv
## Out:  results/mrbayes_convergence.csv
##       results/topology_comparison.csv
##
## Usage:  Rscript scripts/05b_compare_topologies.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ape))

RES <- "results"
MB  <- file.path(RES, "mrbayes")
MAP <- file.path(MB, "label_map.csv")

stopifnot(file.exists(MAP))
lm <- utils::read.csv(MAP, stringsAsFactors = FALSE, na.strings = "")
to_orig <- setNames(lm$original, lm$mrbayes)

read_bayes <- function(f) {
  ## MrBayes consensus trees carry [&prob=...] annotations. treeio handles
  ## them natively; ape::read.nexus can usually cope once they are stripped.
  if (requireNamespace("treeio", quietly = TRUE)) {
    tr <- try(as.phylo(treeio::read.mrbayes(f)), silent = TRUE)
    if (!inherits(tr, "try-error")) return(tr)
  }
  txt <- readLines(f, warn = FALSE)
  txt <- gsub("\\[[^]]*\\]", "", txt)
  tmp <- tempfile(fileext = ".tre")
  writeLines(txt, tmp)
  on.exit(unlink(tmp), add = TRUE)
  ape::read.nexus(tmp)
}

ml_files <- sort(Sys.glob(file.path(RES, "segment[1-8]_*.treefile")))
if (!length(ml_files)) stop("No ML treefiles in ", RES)

conv <- list(); topo <- list()

for (f in ml_files) {
  base <- sub("\\.treefile$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)

  con   <- file.path(MB, paste0(base, ".con.tre"))
  pstat <- file.path(MB, paste0(base, ".pstat"))
  mblog <- file.path(MB, paste0(base, ".log"))
  if (!file.exists(con)) { cat("  skip", base, "-- no consensus tree\n"); next }

  ## ---- Convergence --------------------------------------------------------
  asdsf <- NA_real_
  if (file.exists(mblog)) {
    hits <- grep("Average standard deviation of split frequencies",
                 readLines(mblog, warn = FALSE), value = TRUE)
    if (length(hits)) {
      v <- regmatches(hits[length(hits)],
                      regexpr("[0-9]*\\.?[0-9]+\\s*$", hits[length(hits)]))
      if (length(v)) asdsf <- as.numeric(trimws(v))
    }
  }

  min_ess <- avg_ess <- max_psrf <- NA_real_
  if (file.exists(pstat)) {
    p <- try(utils::read.delim(pstat, skip = 1, check.names = FALSE,
                               stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(p, "try-error")) {
      gi <- function(pat) {
        j <- grep(pat, names(p), ignore.case = TRUE)
        if (!length(j)) return(NULL)
        suppressWarnings(as.numeric(p[[j[1]]]))
      }
      me <- gi("^minESS"); ae <- gi("^avgESS"); ps <- gi("PSRF")
      if (!is.null(me)) min_ess <- min(me, na.rm = TRUE)
      if (!is.null(ae)) avg_ess <- min(ae, na.rm = TRUE)   # worst parameter
      if (!is.null(ps)) max_psrf <- max(ps, na.rm = TRUE)
    }
  }

  conv[[length(conv) + 1]] <- data.frame(
    segment = seg, gene = gene, asdsf = asdsf,
    worst_minESS = min_ess, worst_avgESS = avg_ess, max_PSRF = max_psrf,
    ess_ok = !is.na(avg_ess) && avg_ess > 200,
    psrf_ok = !is.na(max_psrf) && max_psrf < 1.01,
    stringsAsFactors = FALSE)

  ## ---- Topology -----------------------------------------------------------
  tml <- ape::read.tree(f)
  tbi <- read_bayes(con)
  tbi$tip.label <- ifelse(tbi$tip.label %in% names(to_orig),
                          to_orig[tbi$tip.label], tbi$tip.label)

  shared <- intersect(tml$tip.label, tbi$tip.label)
  if (length(shared) < length(tml$tip.label)) {
    cat(sprintf("  %s: only %d of %d tips matched -- check label_map.csv\n",
                base, length(shared), length(tml$tip.label)))
  }
  tml2 <- ape::keep.tip(tml, shared)
  tbi2 <- ape::keep.tip(tbi, shared)

  rf  <- as.numeric(ape::dist.topo(tml2, tbi2, method = "PH85"))
  n   <- length(shared)
  mx  <- 2 * (n - 3)

  ## Split-set comparison. A split present in the Bayesian consensus but
  ## absent from the ML tree is a genuine conflict; a split present only
  ## in the ML tree is usually a node the majority-rule consensus left
  ## unresolved. RF = ml_only + bi_only, so this partitions the distance.
  bip <- function(tr) {
    tr   <- ape::unroot(tr)
    p    <- ape::prop.part(tr)
    labs <- attr(p, "labels")
    ref  <- labs[1]
    out  <- character(0)
    for (i in seq_along(p)) {
      s <- labs[p[[i]]]
      if (ref %in% s) s <- setdiff(labs, s)
      if (length(s) > 1 && length(s) < length(labs) - 1)
        out <- c(out, paste(sort(s), collapse = "|"))
    }
    unique(out)
  }
  sp_ml   <- bip(tml2)
  sp_bi   <- bip(tbi2)
  ml_only <- length(setdiff(sp_ml, sp_bi))
  bi_only <- length(setdiff(sp_bi, sp_ml))
  if (ml_only + bi_only != rf)
    cat(sprintf("  %s: split partition %d+%d does not equal RF %d\n",
                base, ml_only, bi_only, rf))

  topo[[length(topo) + 1]] <- data.frame(
    segment = seg, gene = gene, n_tips = n,
    rf = rf, rf_max = mx, rf_norm = round(rf / mx, 4),
      bayes_polytomies = (n - 2) - ape::Nnode(tbi2), splits_ml_only = ml_only, splits_conflicting = bi_only,
      bayes_is_binary = ape::is.binary(tbi2),
    stringsAsFactors = FALSE)
}

cv <- do.call(rbind, conv); cv <- cv[order(cv$segment), ]
tp <- do.call(rbind, topo); tp <- tp[order(tp$segment), ]

utils::write.csv(cv, file.path(RES, "mrbayes_convergence.csv"), row.names = FALSE)
utils::write.csv(tp, file.path(RES, "topology_comparison.csv"), row.names = FALSE)

cat("\nMCMC CONVERGENCE\n\n")
cat(sprintf("  %-5s %10s %12s %12s %10s %6s\n",
            "gene", "ASDSF", "worst minESS", "worst avgESS", "max PSRF", "ok"))
for (k in seq_len(nrow(cv))) {
  ok <- if (isTRUE(cv$ess_ok[k]) && isTRUE(cv$psrf_ok[k])) "yes" else "no"
  cat(sprintf("  %-5s %10.5f %12.1f %12.1f %10.4f %6s\n",
              cv$gene[k], cv$asdsf[k], cv$worst_minESS[k],
              cv$worst_avgESS[k], cv$max_PSRF[k], ok))
}
cat("\n  Thresholds: avgESS > 200 on every parameter, PSRF < 1.01.\n")
cat("  Columns show the WORST parameter per segment, not the average.\n")

cat("\nML vs BAYESIAN TOPOLOGY\n\n")
cat(sprintf("  %-5s %7s %8s %9s %10s\n",
            "gene", "n_tips", "RF", "RF max", "normalised"))
for (k in seq_len(nrow(tp))) {
  cat(sprintf("  %-5s %7d %8.0f %9.0f %9.1f%%\n",
              tp$gene[k], tp$n_tips[k], tp$rf[k], tp$rf_max[k],
              100 * tp$rf_norm[k]))
}
cat(sprintf("\n  mean normalised RF: %.1f%%\n", 100 * mean(tp$rf_norm)))
cat("  0% = identical topologies. The Bayesian consensus is majority-rule,\n")
cat("  so unresolved nodes inflate RF -- this is a conservative comparison.\n\n")
