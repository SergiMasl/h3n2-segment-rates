#!/usr/bin/env bash
## 04_modelfinder_trees.sh --------------------------------------------------
## Model selection and maximum-likelihood trees, per segment and concatenated.
##
## For each of the eight segments:
##   ModelFinder (-m MFP)        best-fit substitution model by BIC
##   ML tree                     1000 ultrafast bootstraps + 1000 SH-aLRT
##
## Then one concatenated analysis partitioned by segment (-p), which assumes a
## single shared history. Reassortment violates that assumption, so this tree
## is the null the per-segment trees are compared against, not "the" phylogeny.
##
## In:   data/processed/segment{1..8}_{GENE}_aligned.fasta
## Out:  results/segment{N}_{GENE}.treefile  .iqtree  .log  .contree
##       results/concat_partitioned.*
##       results/model_selection.csv
##       results/tree_summary.csv
##
## Usage:   conda activate h3n2
##          bash scripts/04_modelfinder_trees.sh
##          FORCE=1 bash scripts/04_modelfinder_trees.sh    # redo everything
##          BOOT=100 bash scripts/04_modelfinder_trees.sh   # quick test run
## ---------------------------------------------------------------------------

set -euo pipefail

ALN_DIR="data/processed"
RES_DIR="results"
CONCAT_DIR="${RES_DIR}/concat_input"
MODELS_CSV="${RES_DIR}/model_selection.csv"
TREES_CSV="${RES_DIR}/tree_summary.csv"

IQ="${IQTREE:-iqtree3}"
BOOT="${BOOT:-1000}"
THREADS="${THREADS:-AUTO}"
SEED="${SEED:-20261203}"
FORCE="${FORCE:-0}"

## Plain string, not an array: macOS still ships bash 3.2, where an empty
## "${arr[@]}" trips `set -u`. Unquoted $REDO expands to nothing when empty.
REDO=""
if [ "$FORCE" = "1" ]; then REDO="--redo"; fi

mkdir -p "$RES_DIR"

## ---- Preflight ------------------------------------------------------------

command -v "$IQ" >/dev/null 2>&1 || {
  echo "ERROR: '$IQ' not on PATH. Did you 'conda activate h3n2'?" >&2
  echo "       If your binary is named differently: IQTREE=iqtree bash $0" >&2
  exit 1
}
command -v Rscript >/dev/null 2>&1 || {
  echo "ERROR: Rscript not on PATH (needed for the tree summary)." >&2; exit 1; }

echo "IQ-TREE : $("$IQ" --version 2>&1 | head -1)"
echo "boot    : $BOOT ultrafast + $BOOT SH-aLRT"
echo "seed    : $SEED"
echo

shopt -s nullglob
alns=( "$ALN_DIR"/segment[1-8]_*_aligned.fasta )
if [ "${#alns[@]}" -ne 8 ]; then
  echo "ERROR: expected 8 aligned FASTA, found ${#alns[@]}. Run 03_align.sh first." >&2
  exit 1
fi

## ---- Per-segment trees ----------------------------------------------------

echo "PER-SEGMENT TREES"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"      # segment4_HA
  prefix="${RES_DIR}/${base}"

  if [ -s "${prefix}.treefile" ] && [ "$FORCE" != "1" ]; then
    echo "  $base  (exists, skipping -- FORCE=1 to redo)"
    continue
  fi

  printf '  %-16s ' "$base"
  start=$SECONDS
  "$IQ" -s "$aln" \
        -m MFP \
        -B "$BOOT" --alrt "$BOOT" \
        -T "$THREADS" \
        --seed "$SEED" \
        --prefix "$prefix" \
        --quiet $REDO \
    || { echo "FAILED -- see ${prefix}.log"; exit 1; }
  printf 'done  %3ds\n' $(( SECONDS - start ))
done

## ---- Concatenated, partitioned by segment ---------------------------------
## -p gives an edge-linked proportional partition model: one set of branch
## lengths, each partition free to scale. ModelFinder picks a model per
## partition.

echo
echo "CONCATENATED (partitioned by segment)"
rm -rf "$CONCAT_DIR"; mkdir -p "$CONCAT_DIR"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  gene="${base#*_}"
  cp "$aln" "${CONCAT_DIR}/${gene}.fasta"
done

concat_prefix="${RES_DIR}/concat_partitioned"
if [ -s "${concat_prefix}.treefile" ] && [ "$FORCE" != "1" ]; then
  echo "  (exists, skipping -- FORCE=1 to redo)"
else
  printf '  running  '
  start=$SECONDS
  "$IQ" -p "$CONCAT_DIR" \
        -m MFP \
        -B "$BOOT" --alrt "$BOOT" \
        -T "$THREADS" \
        --seed "$SEED" \
        --prefix "$concat_prefix" \
        --quiet $REDO \
    || { echo "FAILED -- see ${concat_prefix}.log"; exit 1; }
  printf 'done  %3ds\n' $(( SECONDS - start ))
fi

## ---- Collect model selection ----------------------------------------------

echo
echo "MODEL SELECTION"
echo "segment,gene,aln_length,best_model_BIC,log_likelihood,n_identical_seqs" > "$MODELS_CSV"

for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  seg="${base%%_*}"; seg="${seg#segment}"
  gene="${base#*_}"
  iqfile="${RES_DIR}/${base}.iqtree"

  model=$(grep -m1 'Best-fit model according to BIC' "$iqfile" 2>/dev/null \
          | sed 's/.*: *//' | tr -d '\r' || true)
  logl=$(grep -m1 'Log-likelihood of the tree' "$iqfile" 2>/dev/null \
          | sed 's/.*: *//' | awk '{print $1}' || true)
  alnlen=$(grep -m1 'Input data:' "$iqfile" 2>/dev/null \
          | sed 's/.*with *//' | awk '{print $1}' || true)
  ident=$(grep -c 'is identical to' "${RES_DIR}/${base}.log" 2>/dev/null || true)

  echo "$seg,$gene,${alnlen:-NA},${model:-NA},${logl:-NA},${ident:-0}" >> "$MODELS_CSV"
done

## ---- Tree summary: polytomies and zero-length branches --------------------
## Conserved segments contain sequences identical between strains collected
## years apart. Those give zero-length branches. The asymmetry between the
## conserved internal segments and HA/NA is a result in its own right, and it
## also matters for stage 6: TreeTime wants a binary tree.

SUMMARY_R="$(mktemp -t treesummary.XXXXXX).R"
trap 'rm -f "$SUMMARY_R"' EXIT
cat > "$SUMMARY_R" <<'RSCRIPT'
suppressPackageStartupMessages(library(ape))
args    <- commandArgs(trailingOnly = TRUE)
res_dir <- args[1]; out_csv <- args[2]

files <- list.files(res_dir, pattern = "^segment[1-8]_.*\\.treefile$",
                    full.names = TRUE)
files <- sort(files)

rows <- lapply(files, function(f) {
  base <- sub("\\.treefile$", "", basename(f))
  seg  <- as.integer(sub("^segment([0-9]+)_.*$", "\\1", base))
  gene <- sub("^segment[0-9]+_", "", base)
  tr   <- read.tree(f)
  el   <- tr$edge.length
  tol  <- 1e-8
  data.frame(
    segment          = seg,
    gene             = gene,
    n_tips           = length(tr$tip.label),
    n_branches       = length(el),
    n_zero_branches  = sum(el < tol),
    pct_zero         = round(100 * sum(el < tol) / length(el), 1),
    total_tree_length = round(sum(el), 5),
    is_binary        = is.binary(tr)
  )
})

df <- do.call(rbind, rows)
df <- df[order(df$segment), ]
write.csv(df, out_csv, row.names = FALSE)
print(df, row.names = FALSE)
RSCRIPT

Rscript --vanilla "$SUMMARY_R" "$RES_DIR" "$TREES_CSV"

## ---- Report ---------------------------------------------------------------

echo
echo "MODELS"
if command -v column >/dev/null 2>&1; then
  column -s, -t "$MODELS_CSV"
else
  awk -F, '{printf "%-8s %-5s %-11s %-22s %-16s %s\n", $1,$2,$3,$4,$5,$6}' "$MODELS_CSV"
fi

echo
echo "  models : $MODELS_CSV"
echo "  trees  : $TREES_CSV"
echo "  per-segment treefiles: ${RES_DIR}/segment{1..8}_*.treefile"
echo "  concatenated         : ${concat_prefix}.treefile"
echo
echo "  Next: stage 5 (MrBayes) or stage 6 (tip-dated clock)."