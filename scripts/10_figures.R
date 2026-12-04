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
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h,
         device = grDevices::cairo_pdf)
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

  p <- ggtree::ggtree(tr, size = 0.3, colour = "grey35") %<+% dat +
    ggtree::geom_tippoint(aes(colour = year), size = 1.6) +
    scale_colour_gradient(low = YEAR_LO, high = YEAR_HI,
                          name = NULL, breaks = seq(2000, 2025, 5)) +
    ggtree::theme_tree2() +
    labs(x = "Year") +
    theme(legend.position = "right",
          legend.key.height = unit(1.2, "cm"),
          panel.grid.major.x = element_line(linewidth = 0.25, colour = "grey90"))

  ## Convert the x axis from "years since root" to calendar years.
  p <- p + scale_x_continuous(
    breaks = seq(0, ceiling(max(dep)), by = 5),
    labels = function(b) round(root_year + b))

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

  p <- ggplot(m, aes(x = rate, y = dnds, colour = class)) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0,
                   linewidth = 0.4, alpha = 0.6) +
    geom_point(aes(size = fubar_sites)) +
    geom_text(aes(label = gene), vjust = -1.1, size = 3, show.legend = FALSE) +
    scale_colour_manual(values = CLASS_COL) +
    scale_size_continuous(range = c(2, 6), breaks = c(0, 2, 10),
                          name = "selected sites") +
    scale_x_continuous(limits = c(0, NA),
                       labels = function(x) format(x, scientific = TRUE)) +
    expand_limits(y = c(0.05, 0.42)) +
    labs(x = expression("substitution rate (site"^-1~"year"^-1*")"),
         y = "dN/dS (summed FUBAR beta / alpha)") +
    theme_pub() +
    theme(legend.position = "right", legend.title = element_text(size = 8))
  save_fig(p, "fig3_rate_vs_dnds", 6.5, 4.2)
}

## ---- Figure 4: positively selected codons along HA -----------------------

f4 <- function() {
  st <- rd(file.path(RES, "selected_sites.csv"))
  s  <- rd(file.path(RES, "selection_summary.csv"))
  if (is.null(st) || is.null(s)) {
    cat("  fig4  skipped (no selected_sites.csv)\n"); return(invisible())
  }
  ha <- st[st$gene == "HA" & st$method == "FUBAR", ]
  if (!nrow(ha)) { cat("  fig4  skipped (no HA FUBAR sites)\n"); return(invisible()) }
  ncod <- s$n_codons[s$gene == "HA"][1]

  p <- ggplot(ha, aes(x = codon, y = statistic)) +
    geom_segment(aes(xend = codon, y = 0.9, yend = statistic),
                 colour = "#D55E00", linewidth = 0.5) +
    geom_point(colour = "#D55E00", size = 2) +
    geom_text(aes(label = codon), vjust = -0.9, size = 2.6, colour = "grey25") +
    scale_x_continuous(limits = c(1, ncod), expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(0.9, 1.01), breaks = c(0.9, 0.95, 1.0)) +
    labs(x = "codon position in HA", y = "posterior Prob(beta > alpha)") +
    theme_pub()
  save_fig(p, "fig4_ha_selected_sites", 6.5, 3.0)
  cat("        (antigenic sites A-E not yet marked -- needs H3 numbering)\n")
}

## ---- Figure 5: date-randomization test -----------------------------------

f5 <- function() {
  dr <- rd(file.path(RES, "date_randomization.csv"))
  sm <- rd(file.path(RES, "date_randomization_summary.csv"))
  if (is.null(dr) || is.null(sm)) {
    cat("  fig5  skipped (no date_randomization*.csv)\n"); return(invisible())
  }
  dr$rate <- suppressWarnings(as.numeric(dr$rate))
  rnd <- dr[dr$replicate > 0 & !is.na(dr$rate), ]
  obs <- sm[, c("gene", "obs_rate")]

  ord <- obs$gene[order(obs$obs_rate)]
  rnd$gene <- factor(rnd$gene, levels = ord)
  obs$gene <- factor(obs$gene, levels = ord)

  p <- ggplot() +
    geom_jitter(data = rnd, aes(x = rate, y = gene), width = 0, height = 0.18,
                colour = "grey65", size = 0.9, alpha = 0.8) +
    geom_point(data = obs, aes(x = obs_rate, y = gene),
               colour = "#D55E00", size = 2.6, shape = 18) +
    scale_x_log10(labels = function(x) format(x, scientific = TRUE)) +
    labs(x = expression("substitutions site"^-1~"year"^-1~"(log scale)"),
         y = NULL) +
    theme_pub() +
    theme(legend.position = "none")
  save_fig(p, "fig5_date_randomization", 6.0, 3.6)
  cat("        grey = 20 shuffled-date replicates, orange diamond = observed\n")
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

f2(); f3(); f4(); f5(); f6(); f1()

cat("\n  figures/ written. Look at the PNGs before we move them into paper.Rmd.\n\n")