#!/usr/bin/env bash
## 05_mrbayes.sh ------------------------------------------------------------
## Bayesian phylogeny per segment, as a method comparison against the
## maximum-likelihood trees from stage 4.
##
## Full 52-taxon set: at this size MrBayes is tractable, so both methods see
## identical data and the comparison is clean.
##
## Substitution model. ModelFinder selected restricted models per segment
## (K3Pu, TIM, TVM, TPM2, HKY). MrBayes cannot parameterise those directly --
## it offers nst=1, 2, or 6 -- so every segment is run under GTR+I+G
## (nst=6, rates=invgamma), which contains all of them as special cases. The
## cost is a few extra free parameters, which at 52 taxa and 900-2400 sites
## is not a practical concern. Set MIXED=1 to use nst=mixed instead, which
## averages over substitution models within the MCMC.
##
## Convergence. Rather than a fixed chain length, the runs use a stop rule and
## halt when the average standard deviation of split frequencies falls below
## 0.01, capped at NGEN generations. Report ASDSF, PSRF and ESS.
##
## Taxon labels. NEXUS treats '-' as punctuation and MrBayes is unhappy with
## '|', so labels are rewritten STRAIN_YYYY_MM_DD. The mapping back to the
## original tip labels is written to results/mrbayes/label_map.csv.
##
## In:   data/processed/segment{1..8}_{GENE}_aligned.fasta
## Out:  results/mrbayes/<base>.con.tre  .pstat  .tstat  .lstat  .mcmc  .log
##       results/mrbayes/label_map.csv
##
## Usage:  conda activate h3n2
##         bash scripts/05_mrbayes.sh
##         nohup bash scripts/05_mrbayes.sh > mb.out 2>&1 &   # long runs
##         NGEN=2000000 bash scripts/05_mrbayes.sh
##         ONLY=segment4_HA bash scripts/05_mrbayes.sh
## ---------------------------------------------------------------------------

set -euo pipefail

ALN_DIR="data/processed"
MB_DIR="results/mrbayes"

NGEN="${NGEN:-10000000}"
SAMPLEFREQ="${SAMPLEFREQ:-1000}"
DIAGNFREQ="${DIAGNFREQ:-5000}"
STOPVAL="${STOPVAL:-0.01}"
NRUNS="${NRUNS:-2}"
NCHAINS="${NCHAINS:-4}"
BURNIN="${BURNIN:-0.25}"
SEED="${SEED:-20261203}"
MIXED="${MIXED:-0}"
FORCE="${FORCE:-0}"
ONLY="${ONLY:-}"

command -v mb >/dev/null 2>&1 || { echo "ERROR: mb not on PATH. conda activate h3n2" >&2; exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not on PATH." >&2; exit 1; }

mkdir -p "$MB_DIR"

if [ "$MIXED" = "1" ]; then LSET="lset nst=mixed rates=invgamma;"
else                        LSET="lset nst=6 rates=invgamma;"; fi

echo "MrBayes  : $(mb -v 2>&1 | grep -i -m1 version || echo 'version unknown')"
echo "model    : ${LSET}"
echo "chains   : $NRUNS runs x $NCHAINS chains"
echo "stop     : ASDSF < $STOPVAL, cap $NGEN generations"
echo

shopt -s nullglob
alns=( "$ALN_DIR"/segment[1-8]_*_aligned.fasta )
[ "${#alns[@]}" -eq 8 ] || { echo "ERROR: need 8 alignments, found ${#alns[@]}" >&2; exit 1; }

## ---- FASTA -> NEXUS, with a MrBayes block ---------------------------------

NEX_R="$(mktemp -t mknexus.XXXXXX).R"
trap 'rm -f "$NEX_R"' EXIT
cat > "$NEX_R" <<'RSCRIPT'
suppressPackageStartupMessages(library(ape))
a <- commandArgs(trailingOnly = TRUE)
aln_file <- a[1]; out_nex <- a[2]; base <- a[3]
lset <- a[4]; ngen <- a[5]; samplefreq <- a[6]; diagnfreq <- a[7]
stopval <- a[8]; nruns <- a[9]; nchains <- a[10]; burnin <- a[11]; seed <- a[12]
map_file <- a[13]

aln  <- read.dna(aln_file, format = "fasta", as.matrix = TRUE)
orig <- rownames(aln)
safe <- gsub("[^A-Za-z0-9_]", "_", orig)
safe <- gsub("_+", "_", safe)
if (anyDuplicated(safe)) stop("Label sanitisation produced duplicates.")
rownames(aln) <- safe

if (!file.exists(map_file)) {
  utils::write.csv(data.frame(original = orig, mrbayes = safe),
                   map_file, row.names = FALSE)
}

write.nexus.data(aln, file = out_nex, format = "dna", interleaved = FALSE)

block <- c(
  "",
  "begin mrbayes;",
  "  set autoclose=yes nowarn=yes;",
  sprintf("  set seed=%s swapseed=%s;", seed, seed),
  sprintf("  %s", lset),
  "  prset statefreqpr=dirichlet(1,1,1,1);",
  sprintf("  mcmcp ngen=%s samplefreq=%s printfreq=10000 diagnfreq=%s",
          ngen, samplefreq, diagnfreq),
  sprintf("        nruns=%s nchains=%s savebrlens=yes", nruns, nchains),
  sprintf("        stoprule=yes stopval=%s", stopval),
  sprintf("        filename=%s;", base),
  "  mcmc;",
  sprintf("  sump burninfrac=%s;", burnin),
  sprintf("  sumt burninfrac=%s contype=halfcompat;", burnin),
  "end;",
  ""
)
cat(paste(block, collapse = "\n"), file = out_nex, append = TRUE)
RSCRIPT

echo "PREPARING NEXUS"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  Rscript --vanilla "$NEX_R" "$aln" "${MB_DIR}/${base}.nex" "$base" \
          "$LSET" "$NGEN" "$SAMPLEFREQ" "$DIAGNFREQ" "$STOPVAL" \
          "$NRUNS" "$NCHAINS" "$BURNIN" "$SEED" "${MB_DIR}/label_map.csv"
  printf '  %s\n' "${base}.nex"
done
echo

## ---- Run -------------------------------------------------------------------

echo "RUNNING  (this is the slow stage)"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  [ -n "$ONLY" ] && [ "$ONLY" != "$base" ] && continue

  if [ -s "${MB_DIR}/${base}.con.tre" ] && [ "$FORCE" != "1" ]; then
    echo "  $base  (exists, skipping -- FORCE=1 to redo)"
    continue
  fi

  printf '  %-16s %s  ' "$base" "$(date +%H:%M)"
  start=$SECONDS
  if ( cd "$MB_DIR" && mb "${base}.nex" > "${base}.log" 2>&1 ); then
    gens=$(grep -oE 'Average standard deviation of split frequencies: [0-9.]+' \
           "${MB_DIR}/${base}.log" | tail -1 | grep -oE '[0-9.]+$' || echo "?")
    printf 'done %5ds   final ASDSF %s\n' $(( SECONDS - start )) "${gens:-?}"
  else
    printf 'FAILED  see %s\n' "${MB_DIR}/${base}.log"
  fi
done

## ---- What came out ---------------------------------------------------------

echo
echo "================================================================"
echo "CONVERGENCE, VERBATIM"
echo "================================================================"
for aln in "${alns[@]}"; do
  base="$(basename "$aln" _aligned.fasta)"
  [ -s "${MB_DIR}/${base}.pstat" ] || continue
  echo
  echo "--- $base ---"
  head -20 "${MB_DIR}/${base}.pstat"
done

echo
echo "  trees : ${MB_DIR}/<base>.con.tre"
echo "  labels: ${MB_DIR}/label_map.csv"
echo
echo "  Next: compare ML and Bayesian topologies (Robinson-Foulds, tanglegram)."
echo