## 10_figures.R -------------------------------------------------------------
## Builds every figure from the saved result tables. Run it to iterate quickly;
## the plotting code moves into paper.Rmd chunks for the submission, since the
## course formatting guide requires the code to live in the markdown document.
##
## Colours: Okabe-Ito blue (#0072B2) and vermillion (#D55E00). Validated
## colourblind-safe -- worst adjacent pair dE 21.9 under protanopia, 31.2 under
## normal vision. Gene names appear as axis labels or direct labels in every
## figure, so identity is never carried by colour alone.
##
## In:   results/rates_per_segment.csv, selection_summary.csv,
##       selected_sites.csv, date_randomization_summary.csv,
##       tree_summary.csv, topology_comparison.csv (optional),
##       results/treetime/segment4_HA/timetree.nexus, results/dates.csv
## Out:  figures/fig1_ha_timetree.pdf ... fig5_date_randomization.pdf  (+ .png)
##
## Usage:  Rscript scripts/10_figures.R
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2); library(ape)
})

RES <- "results"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

## Segment 6's gene is literally "NA": na.strings = "" keeps it a string.
rd <- function(p) if (file.exists(p))
  utils::read.csv(p, stringsAsFactors = FALSE, na.strings = "") else NULL

CLASS_COL <- c(surface = "#D55E00", internal = "#0072B2")
YEAR_LO   <- "#9ECAE1"; YEAR_HI <- "#08306B"   # single hue, light -> dark

theme_pub <- function(base = 10) {
  theme_minimal(base_size = base) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
      axis.title       = element_text(colour = "grey20"),
      axis.text        = element_text(colour = "grey25"),
      legend.position  = "top",
      legend.title     = element_blank(),
      legend.key.size  = unit(0.8, "lines"),
      plot.title       = element_blank(),
      plot.margin      = margin(4, 8, 4, 4)
    )
}

save_fig <- function(p, name, w, h) {
  ## The built-in pdf device, not cairo_pdf: R needs XQuartz for cairo and
  ## without it cairo_pdf fails with a warning rather than an error, so no
  ## PDF is written and the script appears to succeed.
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         device = "pdf")
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
  cat(sprintf("  %-28s %4.1f x %4.1f in\n", paste0(name, ".pdf/.png"), w, h))
}

cat("\nBUILDING FIGURES\n")

## ---- Figure 1: HA time-scaled tree ---------------------------------------
## TreeTime writes branch lengths in years. Annotations are stripped and the
## root date recovered from the tip dates, which avoids depending on NEXUS
## annotation parsing.

f1 <- function() {
  nex <- file.path(RES, "treetime", "segment4_HA", "timetree.nexus")
  dts <- file.path(RES, "dates.csv")
  if (!file.exists(nex) || !file.exists(dts)) {
    cat("  fig1  skipped (need timetree.nexus and dates.csv)\n"); return(invisible())
  }
  if (!requireNamespace("ggtree", quietly = TRUE)) {
    cat("  fig1  skipped (ggtree not installed)\n"); return(invisible())
  }
  ## %<+% is an infix operator; ggtree:: cannot reach it, the package must
  ## be attached.
  suppressPackageStartupMessages(library(ggtree))

  txt <- gsub("\\[[^]]*\\]", "", readLines(nex, warn = FALSE))
  tmp <- tempfile(fileext = ".nex"); writeLines(txt, tmp)
  tr  <- ape::read.nexus(tmp); unlink(tmp)

  d <- rd(dts)
  yr <- setNames(d$date, d$name)

  ## Root year: tip year minus its distance from the root, which is constant
  ## up to rounding on a time tree.
  dep <- ape::node.depth.edgelength(tr)[seq_len(ape::Ntip(tr))]
  names(dep) <- tr$tip.label
  common <- intersect(names(yr), names(dep))
  root_year <- stats::median(yr[common] - dep[common])

  dat <- data.frame(label = tr$tip.label,
                    year = as.numeric(yr[tr$tip.label]),
                    stringsAsFactors = FALSE)

  p <- ggtree(tr, size = 0.3, colour = "grey35") %<+% dat +
    geom_tippoint(aes(colour = year), size = 1.6) +
    scale_colour_gradient(low = YEAR_LO, high = YEAR_HI,
                          name = NULL, breaks = seq(2000, 2025, 5)) +
    theme_tree2() +
    labs(x = "Year") +
    theme(legend.position = "right",
          legend.key.height = unit(1.2, "cm"),
          panel.grid.major.x = element_line(linewidth = 0.25, colour = "grey90"))

  ## Convert the x axis from "years since root" to calendar years.
  ## ggtree's x is years since the root; relabel on round calendar years.
  yr_breaks <- seq(ceiling(root_year / 5) * 5,
                   floor(root_year + max(dep)), by = 5)
  p <- p + scale_x_continuous(breaks = yr_breaks - root_year,
                              labels = yr_breaks)
  cat(sprintf("        inferred root date %.1f\n", root_year))

  save_fig(p, "fig1_ha_timetree", 6.5, 7.0)
}

## ---- Figure 2: per-segment substitution rate with 95% CI -----------------

f2 <- function() {
  r <- rd(file.path(RES, "rates_per_segment.csv"))
  if (is.null(r)) { cat("  fig2  skipped (no rates_per_segment.csv)\n"); return(invisible()) }

  r$gene <- factor(r$gene, levels = r$gene[order(r$rate)])
  p <- ggplot(r, aes(x = rate, y = gene, colour = class)) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0,
                   linewidth = 0.6) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = CLASS_COL) +
    scale_x_continuous(limits = c(0, NA),
                       labels = function(x) format(x, scientific = TRUE)) +
    labs(x = expression("substitutions site"^-1~"year"^-1), y = NULL) +
    theme_pub()
  save_fig(p, "fig2_rates_by_segment", 6.0, 3.6)
}

## ---- Figure 3: clock rate against dN/dS ----------------------------------
## The headline figure. Two measures separate the genome differently: rates
## spread continuously, dN/dS splits it into two groups, and NS1 sits with the
## surface glycoproteins on dN/dS while remaining slow on the clock.

f3 <- function() {
  r <- rd(file.path(RES, "rates_per_segment.csv"))
  s <- rd(file.path(RES, "selection_summary.csv"))
  if (is.null(r) || is.null(s)) {
    cat("  fig3  skipped (need rates_per_segment.csv and selection_summary.csv)\n")
    return(invisible())
  }
  m <- merge(r[, c("gene", "class", "rate", "ci_low", "ci_high")],
             s[, c("gene", "dnds", "fubar_sites", "n_codons")], by = "gene")

  ## The lower cluster crowds, so nudge those four labels apart by hand
  ## rather than taking a dependency on ggrepel.
  nud <- c(PB2 = 0.012, NP = 0.012, PB1 = -0.013, PA = 0.012,
           M = 0.012, NS = 0.013, HA = 0.013, `NA` = 0.013)
  m$ny <- m$dnds + unname(nud[m$gene])
  m$nx <- ifelse(m$gene %in% c("PB2", "PB1"), m$rate + 1.1e-4, m$rate)

  p <- ggplot(m, aes(x = rate, y = dnds, colour = class)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.22, ymax = 0.44,
             fill = "grey95", colour = NA) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0,
                   linewidth = 0.4, alpha = 0.6) +
    geom_point(aes(size = fubar_sites)) +
    geom_text(aes(x = nx, y = ny, label = gene), size = 3,
              show.legend = FALSE) +
    scale_colour_manual(values = CLASS_COL, name = NULL) +
    scale_size_continuous(range = c(2, 6), breaks = c(0, 2, 10),
                          name = "selected\nsites") +
    scale_x_continuous(limits = c(0, NA),
                       labels = function(x) format(x, scientific = TRUE)) +
    coord_cartesian(ylim = c(0.07, 0.42)) +
    labs(x = expression("substitution rate (site"^-1~"year"^-1*")"),
         y = "dN/dS (summed FUBAR beta / alpha)") +
    theme_pub() +
    theme(legend.position = "right",
          legend.title = element_text(size = 8, colour = "grey30"))
  save_fig(p, "fig3_rate_vs_dnds", 6.5, 4.2)
}

## ---- Figure 4: positively selected codons along HA -----------------------

f4 <- function() {
  st <- rd(file.path(RES, "selected_sites.csv"))
  s  <- rd(file.path(RES, "selection_summary.csv"))
  cds <- "data/processed/cds/segment4_HA_cds.fasta"
  if (is.null(st) || is.null(s)) {
    cat("  fig4  skipped (no selected_sites.csv)\n"); return(invisible())
  }
  ha <- st[st$gene == "HA" & st$method == "FUBAR", ]
  if (!nrow(ha)) { cat("  fig4  skipped (no HA FUBAR sites)\n"); return(invisible()) }
  ncod <- s$n_codons[s$gene == "HA"][1]

  ## H3 numbering is the mature-protein numbering: position 1 is the first
  ## residue after the signal peptide. Rather than assume a 16-residue signal
  ## peptide, locate the HA1 N-terminal motif QKLPGND in the translated ORF
  ## and derive the offset. Printed so it can be checked.
  offset <- NA_integer_
  if (file.exists(cds) && requireNamespace("Biostrings", quietly = TRUE)) {
    dna <- Biostrings::readDNAStringSet(cds)
    aa  <- suppressWarnings(as.character(
             Biostrings::translate(Biostrings::subseq(dna[1], 1,
               Biostrings::width(dna[1]) - Biostrings::width(dna[1]) %% 3),
               if.fuzzy.codon = "X")))
    ## Anchor on motifs with a known position in the MATURE HA1 sequence.
    ## QKLPGNDNSTATLCLGHHAVPNG... is HA1 residue 1 onward, but position 5
    ## varies between strains (this panel's reference has QKLPVND), so the
    ## conserved ATLCLGHHA block at HA1 residues 11-19 is the reliable anchor.
    anchors <- list(c("ATLCLGHHA", 11), c("CLGHHA", 13), c("QKLP", 1))
    for (a in anchors) {
      hit <- regexpr(a[1], aa, fixed = TRUE)
      if (hit[1] > 0) { offset <- as.integer(hit[1]) - as.integer(a[2]); break }
    }
    if (is.na(offset))
      cat(sprintf("        HA translation begins: %s\n", substr(aa, 1, 40)))
  } else {
    cat("        Biostrings unavailable; cannot derive H3 numbering\n")
  }
  if (is.na(offset)) {
    cat("  fig4  could not locate the HA1 N-terminus; plotting ORF numbering\n")
    offset <- 0L
  } else {
    cat(sprintf("        signal peptide %d residues -> H3 number = ORF - %d\n",
                offset, offset))
  }

  HA1_END_ORF <- 329L + offset          # H3 329 is the last HA1 residue
  KOEL7 <- c(145, 155, 156, 158, 159, 189, 193)

  ha$h3    <- ha$codon - offset
  ha$chain <- ifelse(ha$codon <= HA1_END_ORF, "HA1", "HA2")
  ha$lab   <- ifelse(ha$chain == "HA1", as.character(ha$h3),
                     paste0("HA2 ", ha$codon - HA1_END_ORF))
  ha$koel  <- ha$chain == "HA1" & ha$h3 %in% KOEL7
  ha$lab[ha$koel] <- paste0(ha$lab[ha$koel], "*")

  p <- ggplot(ha, aes(x = codon, y = statistic)) +
    annotate("rect", xmin = 1, xmax = HA1_END_ORF, ymin = -Inf, ymax = Inf,
             fill = "grey96", colour = NA) +
    geom_vline(xintercept = HA1_END_ORF, linetype = "22",
               colour = "grey55", linewidth = 0.4) +
    geom_segment(aes(xend = codon, y = 0.895, yend = statistic,
                     colour = koel), linewidth = 0.5) +
    geom_point(aes(colour = koel, shape = koel), size = 2.2) +
    geom_text(aes(label = lab), vjust = -1.0, size = 2.6, colour = "grey20") +
    scale_colour_manual(values = c(`FALSE` = "#D55E00", `TRUE` = "#0072B2"),
                        labels = c("positively selected",
                                   "Koel-7 antigenic position"),
                        name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                       labels = c("positively selected",
                                  "Koel-7 antigenic position"),
                       name = NULL) +
    annotate("text", x = 300, y = 0.898, label = "HA1",
             size = 3, colour = "grey45") +
    annotate("text", x = (HA1_END_ORF + ncod) / 2, y = 0.898, label = "HA2",
             size = 3, colour = "grey45") +
    scale_x_continuous(limits = c(1, ncod), expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(0.893, 1.005), breaks = c(0.9, 0.95, 1.0)) +
    labs(x = "codon position in the HA open reading frame",
         y = "posterior Prob(beta > alpha)") +
    theme_pub()

  save_fig(p, "fig4_ha_selected_sites", 6.8, 3.4)
  cat(sprintf("        %d of %d sites are Koel-7 antigenic positions\n",
              sum(ha$koel), nrow(ha)))
}

## ---- Figure 5: date-randomization test -----------------------------------

f5 <- function() {
  dr <- rd(file.path(RES, "date_randomization.csv"))
  sm <- rd(file.path(RES, "date_randomization_summary.csv"))
  if (is.null(dr) || is.null(sm)) {
    cat("  fig5  skipped (no date_randomization*.csv)\n"); return(invisible())
  }
  dr$rate <- suppressWarnings(as.numeric(dr$rate))
  ## A shuffled replicate can return a rate of 0 or a negative slope, which a
  ## log axis cannot show. Drop them and say how many, rather than letting
  ## ggplot discard them silently.
  rnd <- dr[dr$replicate > 0 & !is.na(dr$rate), ]
  n_drop <- sum(rnd$rate <= 0)
  if (n_drop) cat(sprintf("        %d of %d shuffled replicates had rate <= 0 (not plotted)\n",
                          n_drop, nrow(rnd)))
  rnd <- rnd[rnd$rate > 0, ]
  obs <- sm[, c("gene", "obs_rate")]

  ord <- obs$gene[order(obs$obs_rate)]
  rnd$gene <- factor(rnd$gene, levels = ord)
  obs$gene <- factor(obs$gene, levels = ord)

  lab_rnd <- sprintf("dates shuffled (%d of %d replicates)", nrow(rnd), nrow(rnd) + n_drop); rnd$what <- lab_rnd
  obs$what <- "observed"

  p <- ggplot() +
    geom_jitter(data = rnd, aes(x = rate, y = gene, colour = what),
                width = 0, height = 0.18, size = 0.9, alpha = 0.8) +
    geom_point(data = obs, aes(x = obs_rate, y = gene, colour = what),
               size = 2.8, shape = 18) +
    scale_colour_manual(values = setNames(c("grey60", "#D55E00"), c(lab_rnd, "observed")), name = NULL) +
    guides(colour = guide_legend(override.aes = list(
      size = c(1.8, 2.8), shape = c(16, 18)))) +
    scale_x_log10(labels = function(x) format(x, scientific = TRUE)) +
    labs(x = expression("substitutions site"^-1~"year"^-1~"(log scale)"),
         y = NULL) +
    theme_pub()
  save_fig(p, "fig5_date_randomization", 6.2, 3.8)
}

## ---- Optional: ML vs Bayesian topology -----------------------------------

f6 <- function() {
  tp <- rd(file.path(RES, "topology_comparison.csv"))
  if (is.null(tp)) {
    cat("  fig6  skipped (run 05b_compare_topologies.R first)\n"); return(invisible())
  }
  tp$gene <- factor(tp$gene, levels = tp$gene[order(tp$rf_norm)])
  p <- ggplot(tp, aes(x = 100 * rf_norm, y = gene)) +
    geom_col(fill = "#0072B2", width = 0.6) +
    labs(x = "normalised Robinson-Foulds distance (%)", y = NULL) +
    theme_pub()
  save_fig(p, "fig6_ml_vs_bayes_rf", 6.0, 3.2)
}

## Each figure is wrapped so one failure cannot stop the rest.
for (fn in list(f1 = f1, f2 = f2, f3 = f3, f4 = f4, f5 = f5, f6 = f6)) {
  r <- try(fn(), silent = TRUE)
  if (inherits(r, "try-error"))
    cat("  FAILED:", trimws(sub("^Error[^:]*:", "", as.character(r))), "\n")
}

cat("\n  figures/ written. Look at the PNGs before we move them into paper.Rmd.\n\n")