#!/usr/bin/env bash
## 07c_selection.sh ---------------------------------------------------------
## Tests for positive selection, per segment, with HyPhy.
##
##   FUBAR   site-level, Bayesian, fast           -> which codons, overall
##   MEME    site-level, episodic, slower         -> codons under episodic
##                                                   selection on a subset of
##                                                   branches
##   BUSTED  gene-wide, episodic, slowest         -> does this gene show any
##                                                   episodic selection at all
##
## Run in that order so the cheap results arrive first.
##
## Labels. IQ-TREE tip labels carry '|' and '-' from STRAIN|YYYY-MM-DD, which
## HyPhy can mishandle. Sanitised copies of both the alignment and the tree are
## written to results/hyphy/input/ with matching labels, via ape so that
## branch lengths in scientific notation are not mangled.
##
## Trees. The stage 4 ML trees are reused; HyPhy re-optimises branch lengths
## under its codon model, so only the topology is taken from them.
##
## In:   data/processed/cds/segment{N}_{GENE}_codon_aligned.fasta
##       results/segment{N}_{GENE}.treefile
## Out:  results/hyphy/<base>.<method>.json
##       results/hyphy/<base>.<method>.log
##
## Usage:  conda activate h3n2
##         bash scripts/07c_selection.sh
##         nohup bash scripts/07c_selection.sh > hyphy.out 2>&1 &
##         METHODS="fubar" bash scripts/07c_selection.sh
##         ONLY=segment4_HA bash scripts/07c_selection.sh
## ---------------------------------------------------------------------------

set -euo pipefail

CDS_DIR="data/processed/cds"
RES_DIR="results"
HY_DIR="${RES_DIR}/hyphy"
IN_DIR="${HY_DIR}/input"

METHODS="${METHODS:-fubar meme busted}"
CPU="${CPU:-4}"
ONLY="${ONLY:-}"
FORCE="${FORCE:-0}"

command -v hyphy  >/dev/null 2>&1 || { echo "ERROR: hyphy not on PATH. conda activate h3n2" >&2; exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not on PATH." >&2; exit 1; }

mkdir -p "$HY_DIR" "$IN_DIR"

echo "HyPhy   : $(hyphy --version 2>&1 | head -1)"
echo "methods : $METHODS"
echo "CPU     : $CPU"
echo

shopt -s nullglob
alns=( "$CDS_DIR"/segment[1-8]_*_codon_aligned.fasta )
[ "${#alns[@]}" -eq 8 ] || { echo "ERROR: need 8 codon alignments, found ${#alns[@]}. Run 07b first." >&2; exit 1; }

## ---- Sanitised inputs ------------------------------------------------------

PREP_R="$(mktemp -t hyprep.XXXXXX).R"
trap 'rm -f "$PREP_R"' EXIT
cat > "$PREP_R" <<'RSCRIPT'
suppressPackageStartupMessages({library(ape); library(Biostrings)})
a <- commandArgs(trailingOnly = TRUE)
aln_in <- a[1]; tree_in <- a[2]; aln_out <- a[3]; tree_out <- a[4]

## 02_fetch_sequences.R and 07a_extract_cds.R sanitise strain names by
## slightly different rules, so labels can disagree on strains carrying
## parentheses or spaces. Match on a canonical form that discards every
## non-alphanumeric character, then adopt the tree's labels for both files.
canon <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
safe  <- function(x) gsub("_+", "_", gsub("[^A-Za-z0-9]", "_", x))

dna <- readDNAStringSet(aln_in)
tr  <- read.tree(tree_in)

dk <- canon(names(dna))
tk <- canon(tr$tip.label)

if (anyDuplicated(dk)) stop("Alignment labels collide once canonicalised")
if (anyDuplicated(tk)) stop("Tree labels collide once canonicalised")

idx <- match(tk, dk)
if (any(is.na(idx))) {
  bad <- tr$tip.label[is.na(idx)]
  stop("Tips with no alignment match: ", paste(head(bad, 5), collapse = ", "),
       "\n  alignment labels look like: ",
       paste(head(names(dna), 2), collapse = ", "))
}

dna <- dna[idx]
tr$tip.label  <- safe(tr$tip.label)
names(dna)    <- tr$tip.label

writeXStringSet(dna, aln_out)
write.tree(tr, tree_out)
RSCRIPT

echo "PREPARING INPUTS"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _codon_aligned.fasta)"
  tree="${RES_DIR}/${base}.treefile"
  [ -s "$tree" ] || { echo "ERROR: missing $tree -- run 04 first." >&2; exit 1; }
  Rscript --vanilla "$PREP_R" "$aln" "$tree" \
          "${IN_DIR}/${base}.fasta" "${IN_DIR}/${base}.nwk"
  printf '  %s\n' "$base"
done
echo

## ---- Run -------------------------------------------------------------------

for method in $METHODS; do
  ## ${method^^} is bash 4; macOS ships bash 3.2.
  echo "=== $(printf '%s' "$method" | tr '[:lower:]' '[:upper:]') ==="
  for aln in "${alns[@]}"; do
    base="$(basename "$aln" _codon_aligned.fasta)"
    [ -n "$ONLY" ] && [ "$ONLY" != "$base" ] && continue

    json="${HY_DIR}/${base}.${method}.json"
    log="${HY_DIR}/${base}.${method}.log"

    if [ -s "$json" ] && [ "$FORCE" != "1" ]; then
      echo "  $base  (exists, skipping)"
      continue
    fi

    printf '  %-16s %s  ' "$base" "$(date +%H:%M)"
    start=$SECONDS
    if hyphy CPU="$CPU" "$method" \
         --alignment "${IN_DIR}/${base}.fasta" \
         --tree "${IN_DIR}/${base}.nwk" \
         --output "$json" > "$log" 2>&1
    then
      printf 'done %6ds\n' $(( SECONDS - start ))
    else
      printf 'FAILED after %ds -- see %s\n' $(( SECONDS - start )) "$log"
      tail -5 "$log" | sed 's/^/      /'
    fi
  done
  echo
done

echo "  json outputs: ${HY_DIR}/"
ls -la "$HY_DIR"/*.json 2>/dev/null | awk '{printf "    %8s  %s\n", $5, $9}'
echo
echo "  Next: parse the JSON into tables (07d)."
echo