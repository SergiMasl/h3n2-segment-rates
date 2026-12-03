#!/bin/bash 
#SBATCH --job-name=k2_binf63501
#SBATCH --partition=Centaurus 
#SBATCH --cpus-per-task=8 
#SBATCH --mem=96G 
#SBATCH --time=01:00:00 
#SBATCH --output=k2_%j.out 
#SBATCH --error=k2_%j.err 

# generate_manifest.sh -- build the file manifest in the format used by the
# course's "Midterm File Descriptions" example.
#
# Run from the project root:
#     bash scripts/generate_manifest.sh > FILE_DESCRIPTIONS.txt
#     cat FILE_DESCRIPTIONS.txt
#
# Works on macOS (md5) and Linux (md5sum).

set -uo pipefail

md5of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  else md5 -q "$1"; fi
}

sizeof() { ls -lh "$1" | awk '{print $5}'; }
nseq()   { grep -c '^>' "$1" 2>/dev/null || echo "?"; }
nrows()  { echo $(( $(wc -l < "$1") - 1 )); }

entry() {
  local path="$1" desc="$2" fmt="$3" src="$4"
  [ -f "$path" ] || return 0
  printf 'FILE:\t%s\n'        "$path"
  printf 'MD5SUM:\t%s\n'      "$(md5of "$path")"
  printf 'DESCRIPTION:\t%s\n' "$desc"
  printf 'FORMAT:\t%s\n'      "$fmt"
  printf 'SIZE:\t%s\n'        "$(sizeof "$path")"
  printf 'SOURCE:\t%s\n'      "$src"
  printf '\n\n'
}

# ---------------------------------------------------------------------------

NCBI="https://www.ncbi.nlm.nih.gov/labs/virus/vssi/"

entry "data/raw/metadata.csv" \
"This file contains the complete metadata table for all human influenza A virus nucleotide records collected between 2000 and 2025 ($(nrows data/raw/metadata.csv 2>/dev/null) records). Columns include: Accession, Organism_Name, Genotype, Isolate_Strain, Segment, Length, Geo_Location, Host, Collection_Date, Release_Date. This is the unfiltered pool from which the 52-strain analysis panel was selected." \
"CSV (comma-delimited)" \
"NCBI Virus, $NCBI (downloaded 2026-11-23; filters: Influenza A virus taxid:11320, Host = Homo sapiens taxid:9606, Collection Date 2000-01-01 to 2025-12-31)"

entry "data/raw/sequences_raw.fasta" \
"This file contains the unaligned DNA sequences for all 416 GenBank accessions in the final analysis panel (52 H3N2 strains x 8 genome segments), with original GenBank definition lines as headers." \
"FASTA" \
"GenBank, retrieved via NCBI E-utilities using the accession list in accessions_final.txt"

entry "data/processed/metadata.csv" \
"This file contains taxon and sequence information for the 52 H3N2 strains in the final panel ($(nrows data/processed/metadata.csv 2>/dev/null) rows = 52 strains x 8 segments). Columns include: accession, strain, segment, gene, class (surface or internal), collection_date, date_precision, country, length, genotype." \
"CSV (comma-delimited)" \
"Created by S. Maslinikov (derived from data/raw/metadata.csv by scripts/01_match_subsample.R)"

entry "data/processed/accessions_final.txt" \
"This file contains the 416 versioned GenBank accession numbers for the final panel, one per line. It allows exact reconstruction of the dataset, since GenBank grows continuously and re-running the selection pipeline on a later download would produce a different panel." \
"TXT (one accession per line)" \
"Created by S. Maslinikov"

entry "data/processed/sampling_summary.csv" \
"This file contains the realised sampling per collection year: strains selected, the target of 2 per year, and any shortfall. Documents the even temporal subsampling across 2000-2025." \
"CSV (comma-delimited)" \
"Created by S. Maslinikov"

entry "data/processed/attrition.csv" \
"This file contains record and strain counts at each filtering step, from 878,452 raw records down to the final 416 sequences. Steps include subtype, host, segment parsing, collection date, per-segment length threshold, strain name presence, one record per strain per segment, the all-eight-segments requirement, and temporal subsampling." \
"CSV (comma-delimited)" \
"Created by S. Maslinikov"

# ---- the eight per-segment FASTA files ------------------------------------

for f in data/processed/segment1_PB2.fasta data/processed/segment2_PB1.fasta \
         data/processed/segment3_PA.fasta  data/processed/segment4_HA.fasta \
         data/processed/segment5_NP.fasta  data/processed/segment6_NA.fasta \
         data/processed/segment7_M.fasta   data/processed/segment8_NS.fasta; do
  [ -f "$f" ] || continue
  base=$(basename "$f")
  gene=$(echo "$base" | sed -E 's/^segment[0-9]+_([A-Za-z0-9]+)\.fasta$/\1/')
  segn=$(echo "$base" | sed -E 's/^segment([0-9]+)_.*$/\1/')
  case "$gene" in
    HA) prot="hemagglutinin"; class="a surface glycoprotein" ;;
    NA) prot="neuraminidase"; class="a surface glycoprotein" ;;
    PB2) prot="polymerase basic 2"; class="an internal protein" ;;
    PB1) prot="polymerase basic 1"; class="an internal protein" ;;
    PA)  prot="polymerase acidic";  class="an internal protein" ;;
    NP)  prot="nucleoprotein";      class="an internal protein" ;;
    M)   prot="matrix proteins M1 and M2"; class="internal proteins" ;;
    NS)  prot="nonstructural protein NS1 and nuclear export protein NEP"; class="internal proteins" ;;
  esac
  entry "$f" \
"This file contains the unaligned DNA sequences for influenza A genome segment $segn ($gene), encoding $prot, $class, for 52 human seasonal H3N2 strains sampled across 2000-2025. Sequence headers are formatted STRAIN|YYYY-MM-DD so collection dates can be parsed directly as tip dates. All eight segment files share an identical set of 52 taxon labels." \
"FASTA" \
"GenBank (accessions listed in accessions_final.txt); subsetting and header formatting by S. Maslinikov"
done
