#!/usr/bin/env bash
## 06c_date_randomization.sh ------------------------------------------------
## Date-randomization test: is the temporal signal real?
##
## Root-to-tip regression will return a rate and a tight confidence interval
## from data with no temporal structure at all, because tips are not
## independent -- they share ancestry, so the effective sample size is far
## below 52. The standard check is to shuffle the collection dates among tips
## and re-estimate. If the real rate sits inside the cloud of randomized
## rates, that segment's estimate is an artefact.
##
## Criterion (Duchene et al. 2015): the observed rate and its CI should fall
## entirely outside the CIs of the randomized replicates.
##
## Uses `treetime clock`, not the full pipeline: it does the root-to-tip
## regression only, which is all this test needs and runs in a second or two.
## The script first re-estimates with the TRUE dates by the same route and
## prints it beside the full-run rate, so you can confirm the shortcut agrees
## with stage 6 before trusting the comparison.
##
## In:   results/segment{1..8}_{GENE}.treefile, results/dates.csv
##       results/clock_raw/*.txt            (stage 6 rates, for comparison)
## Out:  results/date_randomization.csv
##
## Usage:  conda activate h3n2
##         bash scripts/06c_date_randomization.sh
##         NREP=50 bash scripts/06c_date_randomization.sh
## ---------------------------------------------------------------------------

set -euo pipefail

RES_DIR="results"
DATES="${RES_DIR}/dates.csv"
ALN_STATS="${RES_DIR}/alignment_stats.csv"
OUT_CSV="${RES_DIR}/date_randomization.csv"
WORK="${RES_DIR}/.daterand"

NREP="${NREP:-20}"
SEED="${SEED:-20261203}"
REROOT="${REROOT:-least-squares}"

command -v treetime >/dev/null 2>&1 || { echo "ERROR: treetime not on PATH." >&2; exit 1; }
command -v Rscript  >/dev/null 2>&1 || { echo "ERROR: Rscript not on PATH." >&2; exit 1; }
[ -s "$DATES" ] || { echo "ERROR: $DATES missing -- run 06_dating.sh first." >&2; exit 1; }

rm -rf "$WORK"; mkdir -p "$WORK"

echo "Date randomization"
echo "  replicates : $NREP per segment"
echo "  seed       : $SEED"
echo

## ---- Shuffled date files ---------------------------------------------------

SHUF_R="$(mktemp -t shufdates.XXXXXX).R"
trap 'rm -f "$SHUF_R"' EXIT
cat > "$SHUF_R" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
d <- utils::read.csv(args[1], stringsAsFactors = FALSE)
out <- args[2]; n <- as.integer(args[3]); set.seed(as.integer(args[4]))
for (i in seq_len(n)) {
  s <- d
  s$date <- sample(d$date)
  utils::write.csv(s, file.path(out, sprintf("dates_%03d.csv", i)),
                   row.names = FALSE, quote = FALSE)
}
cat(sprintf("  %d shuffled date files\n", n))
RSCRIPT
Rscript --vanilla "$SHUF_R" "$DATES" "$WORK" "$NREP" "$SEED"
echo

## ---- Helper: run `treetime clock`, echo the rate and r^2 -------------------

run_clock () {               # $1 tree  $2 dates  $3 outdir  $4 seq length
  local log="$3/clock.log"
  mkdir -p "$3"
  if treetime clock --tree "$1" --dates "$2" --outdir "$3" \
                    --sequence-length "$4" --reroot "$REROOT" --covariation \
       > "$log" 2>&1
  then
    local rate se r2
    rate=$(grep -o -- '--rate:[[:space:]]*[0-9.eE+-]*' "$log" | head -1 \
           | sed 's/.*:[[:space:]]*//')
    se=$(grep -o -- '+/-[[:space:]]*[0-9.eE+-]*' "$log" | head -1 \
         | sed 's|^+/-[[:space:]]*||')
    r2=$(grep -o -- '--r\^2:[[:space:]]*[0-9.eE+-]*' "$log" | head -1 \
         | sed 's/.*:[[:space:]]*//')
    echo "${rate:-NA},${se:-NA},${r2:-NA}"
  else
    echo "NA,NA,NA"
  fi
}

## ---- Loop ------------------------------------------------------------------

echo "segment,gene,replicate,rate,se,r2" > "$OUT_CSV"

shopt -s nullglob
trees=( "$RES_DIR"/segment[1-8]_*.treefile )
[ "${#trees[@]}" -eq 8 ] || { echo "ERROR: need 8 treefiles, found ${#trees[@]}" >&2; exit 1; }

for tree in "${trees[@]}"; do
  base="$(basename "$tree" .treefile)"
  seg="${base%%_*}"; seg="${seg#segment}"
  gene="${base#*_}"

  len=$(awk -F, -v s="$seg" 'NR>1 && $1==s {print $4}' "$ALN_STATS" 2>/dev/null)
  len="${len:-1500}"

  printf '  %-16s ' "$base"

  ## True dates, same route as the replicates.
  res=$(run_clock "$tree" "$DATES" "$WORK/${base}_true" "$len")
  echo "$seg,$gene,0,$res" >> "$OUT_CSV"
  true_rate="${res%%,*}"
  printf 'true %-10s ' "$true_rate"

  for i in $(seq 1 "$NREP"); do
    rep=$(printf '%03d' "$i")
    res=$(run_clock "$tree" "$WORK/dates_${rep}.csv" "$WORK/${base}_${rep}" "$len")
    echo "$seg,$gene,$i,$res" >> "$OUT_CSV"
    printf '.'
  done
  printf ' done\n'
done

## ---- Verdict ---------------------------------------------------------------

SUMM_R="$(mktemp -t daterand.XXXXXX).R"
cat > "$SUMM_R" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
d <- utils::read.csv(args[1], stringsAsFactors = FALSE)
raw_dir <- args[2]

d$rate <- suppressWarnings(as.numeric(d$rate))
d$se   <- suppressWarnings(as.numeric(d$se))

cat("\n", strrep("=", 78), "\n", sep = "")
cat("DATE-RANDOMIZATION TEST\n")
cat(strrep("=", 78), "\n\n", sep = "")
cat(sprintf("  %-5s %12s %12s %12s %12s %10s\n",
            "gene", "stage6", "clock(true)", "rand mean", "rand max", "verdict"))

for (g in unique(d$gene)) {
  sub  <- d[d$gene == g, ]
  tr   <- sub$rate[sub$replicate == 0]
  tse  <- sub$se[sub$replicate == 0]
  rnd  <- sub[sub$replicate > 0, ]
  rnd  <- rnd[!is.na(rnd$rate), ]

  seg <- sub$segment[1]
  f <- file.path(raw_dir, sprintf("segment%d_%s.txt", seg, g))
  full <- NA_real_
  if (file.exists(f)) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    m <- regmatches(txt, regexpr("--rate:\\s*[0-9.eE+-]+", txt))
    if (length(m)) full <- as.numeric(sub(".*:\\s*", "", m))
  }

  ## Pass: the observed CI lies entirely above every randomized CI.
  obs_lo  <- tr - 1.96 * tse
  rnd_hi  <- max(rnd$rate + 1.96 * rnd$se, na.rm = TRUE)
  verdict <- if (is.na(obs_lo) || !nrow(rnd)) "??" else
               if (obs_lo > rnd_hi) "PASS" else "FAIL"

  cat(sprintf("  %-5s %12.3e %12.3e %12.3e %12.3e %10s\n",
              g, full, tr, mean(rnd$rate), max(rnd$rate), verdict))
}

cat("\n  PASS = the observed rate's 95%% CI lies entirely above the CIs of all\n")
cat("         randomized replicates, i.e. real temporal signal.\n")
cat("  Compare the stage6 and clock(true) columns: they use the same\n")
cat("  regression and should agree closely. If they do not, the shortcut\n")
cat("  is not equivalent and the comparison needs rerunning the full route.\n\n")
RSCRIPT
Rscript --vanilla "$SUMM_R" "$OUT_CSV" "${RES_DIR}/clock_raw"
rm -f "$SUMM_R"

echo "  per-replicate rates: $OUT_CSV"
echo "  (working files in $WORK -- safe to delete)"
echo