#!/usr/bin/env bash
## 06_dating.sh -------------------------------------------------------------
## Tip-dated molecular clock, per segment, with TreeTime.
##
## This is the core analysis. Tree length (stage 4) shows relative divergence;
## this converts it into a substitution rate per site per year with a
## confidence interval, and reports how much temporal signal each segment
## actually carries.
##
## Design note -- the clock filter is DISABLED on purpose. TreeTime's default
## drops tips that sit too far from the root-to-tip regression, but it would
## drop different tips in different segments, and the whole comparison rests
## on all eight segments having identical taxa. Outliers are reported instead
## of removed; see results/clock_summary.csv.
##
## In:   data/processed/segment{1..8}_{GENE}_aligned.fasta
##       results/segment{1..8}_{GENE}.treefile
## Out:  results/dates.csv                    tip -> decimal year
##       results/treetime/<segment>/          full TreeTime output per segment
##       results/clock_raw/<segment>.txt      molecular_clock.txt, verbatim
##
## Usage:  conda activate h3n2
##         bash scripts/06_dating.sh
##         FORCE=1 bash scripts/06_dating.sh
## ---------------------------------------------------------------------------

set -euo pipefail

ALN_DIR="data/processed"
RES_DIR="results"
TT_DIR="${RES_DIR}/treetime"
RAW_DIR="${RES_DIR}/clock_raw"
DATES="${RES_DIR}/dates.csv"

FORCE="${FORCE:-0}"
REROOT="${REROOT:-least-squares}"

mkdir -p "$TT_DIR" "$RAW_DIR"

for tool in treetime Rscript; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "ERROR: $tool not on PATH. Did you 'conda activate h3n2'?" >&2
    exit 1
  }
done

echo "TreeTime : $(treetime --version 2>&1 | head -1)"
echo "reroot   : $REROOT"
echo "clock    : filter disabled (identical taxa across segments)"
echo

shopt -s nullglob
alns=( "$ALN_DIR"/segment[1-8]_*_aligned.fasta )
[ "${#alns[@]}" -eq 8 ] || { echo "ERROR: need 8 alignments, found ${#alns[@]}" >&2; exit 1; }

## ---- Tip dates -------------------------------------------------------------
## Labels are STRAIN|YYYY-MM-DD, but a few records carry YYYY-MM or YYYY only.
## Convert everything to decimal year so TreeTime treats them consistently, and
## so partial dates land mid-period rather than on 1 January.

DATES_R="$(mktemp -t mkdates.XXXXXX).R"
trap 'rm -f "$DATES_R"' EXIT
cat > "$DATES_R" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
aln <- args[1]; out <- args[2]

labs <- sub("^>", "", grep("^>", readLines(aln), value = TRUE))
dt   <- sub("^.*\\|", "", labs)

dec <- vapply(dt, function(s) {
  p <- strsplit(s, "-")[[1]]
  y <- as.numeric(p[1])
  if (length(p) == 3) {
    d0 <- as.Date(s)
    y + (as.numeric(format(d0, "%j")) - 0.5) /
        (365 + as.integer(format(as.Date(paste0(y, "-12-31")), "%j") == "366"))
  } else if (length(p) == 2) {
    y + (as.numeric(p[2]) - 0.5) / 12
  } else {
    y + 0.5
  }
}, numeric(1))

write.csv(data.frame(name = labs, date = round(dec, 4)),
          out, row.names = FALSE, quote = FALSE)
cat(sprintf("  %d tips, %.3f to %.3f\n", length(dec), min(dec), max(dec)))
RSCRIPT

echo "TIP DATES"
Rscript --vanilla "$DATES_R" "${alns[0]}" "$DATES"
echo "  wrote $DATES"
echo

## ---- TreeTime per segment --------------------------------------------------

echo "CLOCK"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  tree="${RES_DIR}/${base}.treefile"
  out="${TT_DIR}/${base}"

  [ -s "$tree" ] || { echo "ERROR: missing $tree -- run 04 first." >&2; exit 1; }

  if [ -s "${out}/molecular_clock.txt" ] && [ "$FORCE" != "1" ]; then
    echo "  $base  (exists, skipping -- FORCE=1 to redo)"
    continue
  fi

  printf '  %-16s ' "$base"
  rm -rf "$out"; mkdir -p "$out"
  start=$SECONDS

  if treetime --aln "$aln" --tree "$tree" --dates "$DATES" \
              --outdir "$out" \
              --clock-filter 0 \
              --reroot "$REROOT" \
              --covariation \
              --confidence \
      > "${out}/treetime.stdout.log" 2>&1
  then
    printf 'done  %3ds\n' $(( SECONDS - start ))
  else
    printf 'FAILED  see %s\n' "${out}/treetime.stdout.log"
  fi

  if [ -s "${out}/molecular_clock.txt" ]; then
    cp "${out}/molecular_clock.txt" "${RAW_DIR}/${base}.txt"
  fi
done

## ---- Dump what TreeTime reported ------------------------------------------
## Output formats differ between TreeTime versions, so print the clock files
## verbatim rather than guessing at a parser. We build the summary table once
## we have seen the real format.

echo
echo "================================================================"
echo "MOLECULAR CLOCK OUTPUT, VERBATIM"
echo "================================================================"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  echo
  echo "--- $base ---"
  if [ -s "${RAW_DIR}/${base}.txt" ]; then
    cat "${RAW_DIR}/${base}.txt"
  else
    echo "  (no molecular_clock.txt -- check ${TT_DIR}/${base}/treetime.stdout.log)"
    tail -15 "${TT_DIR}/${base}/treetime.stdout.log" 2>/dev/null | sed 's/^/    /'
  fi
done

echo
echo "  per-segment output : ${TT_DIR}/<segment>/"
echo "  clock files        : ${RAW_DIR}/"
echo