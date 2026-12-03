#!/usr/bin/env bash
## 03_align.sh --------------------------------------------------------------
## Per-segment nucleotide alignment with MAFFT.
##
## These whole-segment alignments (coding region plus 5'/3' UTR) are the input
## for the trees (stage 4), the Bayesian run (stage 5) and the tip-dated clock
## (stage 6). They are NOT suitable for HyPhy: the codon methods in stage 7
## need in-frame CDS, which is built separately.
##
## In:   data/processed/segment{1..8}_{GENE}.fasta
## Out:  data/processed/segment{1..8}_{GENE}_aligned.fasta
##       results/03_align.log
##       results/alignment_stats.csv
##
## Usage:   conda activate h3n2
##          bash scripts/03_align.sh
##          STRATEGY=auto bash scripts/03_align.sh     # faster, less accurate
## ---------------------------------------------------------------------------

set -euo pipefail

IN_DIR="data/processed"
OUT_DIR="data/processed"
RES_DIR="results"
LOG="${RES_DIR}/03_align.log"
STATS="${RES_DIR}/alignment_stats.csv"

THREADS="${THREADS:-4}"
STRATEGY="${STRATEGY:-linsi}"   # linsi = L-INS-i (accurate); auto = MAFFT --auto
EXPECTED_N=52

mkdir -p "$RES_DIR"

## ---- Preflight ------------------------------------------------------------

for tool in mafft seqkit; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "ERROR: $tool not on PATH. Did you 'conda activate h3n2'?" >&2
    exit 1
  }
done

case "$STRATEGY" in
  linsi) MAFFT_ARGS=(--localpair --maxiterate 1000) ;;
  auto)  MAFFT_ARGS=(--auto) ;;
  *)     echo "ERROR: STRATEGY must be 'linsi' or 'auto', got '$STRATEGY'" >&2
         exit 1 ;;
esac

{
  echo "03_align.sh"
  echo "date      : $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "mafft     : $(mafft --version 2>&1 | head -1)"
  echo "seqkit    : $(seqkit version 2>&1 | head -1)"
  echo "strategy  : $STRATEGY  (${MAFFT_ARGS[*]})"
  echo "threads   : $THREADS"
  echo
} > "$LOG"

## ---- Collect inputs -------------------------------------------------------
## Match segment1..8 but skip anything already aligned, so re-running is safe.

shopt -s nullglob
inputs=()
for f in "$IN_DIR"/segment[1-8]_*.fasta; do
  case "$f" in *_aligned.fasta) continue ;; esac
  inputs+=("$f")
done

if [ "${#inputs[@]}" -ne 8 ]; then
  echo "ERROR: expected 8 input FASTA files in $IN_DIR, found ${#inputs[@]}" >&2
  printf '  %s\n' "${inputs[@]}" >&2
  exit 1
fi

## ---- Align ----------------------------------------------------------------

echo "ALIGNING"
for f in "${inputs[@]}"; do
  base="$(basename "$f" .fasta)"
  out="${OUT_DIR}/${base}_aligned.fasta"

  printf '  %-24s ' "$base"
  echo "=== $base ===" >> "$LOG"

  start=$SECONDS
  mafft "${MAFFT_ARGS[@]}" --thread "$THREADS" --preservecase "$f" \
    > "$out" 2>> "$LOG"
  elapsed=$(( SECONDS - start ))

  len=$(seqkit fx2tab -nl "$out" | head -1 | awk '{print $NF}')
  printf '%6s bp   %3ds\n' "$len" "$elapsed"
done

## ---- Checks ---------------------------------------------------------------

echo
echo "CHECKS"
fail=0

echo "segment,gene,n_seqs,aln_length,multiple_of_3,gap_fraction" > "$STATS"

for f in "${inputs[@]}"; do
  base="$(basename "$f" .fasta)"
  out="${OUT_DIR}/${base}_aligned.fasta"
  seg="${base%%_*}"; seg="${seg#segment}"
  gene="${base#*_}"

  read -r n min max <<< "$(seqkit stats -T "$out" | awk 'NR==2 {print $4, $6, $8}')"

  # An alignment must be rectangular: every sequence the same length.
  if [ "$min" != "$max" ]; then
    echo "  [FAIL] $base: ragged alignment ($min..$max bp)"
    fail=1
  fi

  if [ "$n" -ne "$EXPECTED_N" ]; then
    echo "  [FAIL] $base: $n sequences, expected $EXPECTED_N"
    fail=1
  fi

  if [ $(( max % 3 )) -eq 0 ]; then mod3="yes"; else mod3="no"; fi

  gapfrac=$(awk '/^>/ {next}
                 {t += length($0); g += gsub(/-/, "-")}
                 END {if (t > 0) printf "%.4f", g/t; else printf "NA"}' "$out")

  echo "$seg,$gene,$n,$max,$mod3,$gapfrac" >> "$STATS"
done

## Tip labels must be identical across all eight alignments, or the
## per-segment rate estimates are not comparable and concatenation will fail.
ref_labels=""
ref_name=""
for f in "${inputs[@]}"; do
  base="$(basename "$f" .fasta)"
  out="${OUT_DIR}/${base}_aligned.fasta"
  labels="$(grep '^>' "$out" | sed 's/^>//' | sort)"
  if [ -z "$ref_labels" ]; then
    ref_labels="$labels"
    ref_name="$base"
  elif [ "$labels" != "$ref_labels" ]; then
    echo "  [FAIL] $base: tip labels differ from $ref_name"
    diff <(printf '%s\n' "$ref_labels") <(printf '%s\n' "$labels") | head -6
    fail=1
  fi
done

if [ "$fail" -eq 0 ]; then
  echo "  [PASS] 8 alignments, $EXPECTED_N sequences each, identical tip labels"
fi

echo
if command -v column >/dev/null 2>&1; then
  column -s, -t "$STATS"
else
  awk -F, '{printf "%-8s %-5s %-7s %-11s %-14s %s\n", $1,$2,$3,$4,$5,$6}' "$STATS"
fi
echo
echo "  log   : $LOG"
echo "  stats : $STATS"
echo
echo "  Next: eyeball one alignment before trusting all eight, e.g."
echo "    seqkit head -n 3 ${OUT_DIR}/segment4_HA_aligned.fasta | less -S"

exit "$fail"
