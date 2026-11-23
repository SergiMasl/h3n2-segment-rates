# Roadmap

Pipeline stages, what each produces, and what can go wrong. Course deadlines
are at the bottom.

---

## Stage 0 -> Validate the download

**Script:** `00_validate_download.R`
**In:** `data/raw/sequences.fasta`, `data/raw/metadata.csv`
**Out:** a pass/fail report

---

## Stage 1 -> Match and subsample

**Script:** `01_match_subsample.R`
**Out:** `data/processed/segment{1..8}_*.fasta`, `data/processed/metadata.csv`

1. Parse FASTA headers; join to metadata on accession.
2. Group records by strain name; keep only strains with all 8 segments.
3. Score each strain: prefer clinical/original over egg-passaged specimens,
   prefer longer sequences, prefer fewer ambiguous bases.
4. Subsample ~6 strains per year, 2000–2025, spreading across geographic
   regions within each year.
5. Rewrite headers as `strain|YYYY-MM-DD` so every downstream tool can parse
   tip dates from the name alone.

---

## Stage 2 -> Align

**Script:** `02_align.sh`
**Out:** `data/processed/segment{1..8}_aligned.fasta`

MAFFT per segment, codon-aware for coding regions (translate -> align ->
back-translate, or MACSE).

---

## Stage 3 -> Model selection and ML trees

**Script:** `03_modelfinder_trees.sh`
**Out:** `results/segment{1..8}.treefile`, `.iqtree`, `.log`;
`results/concat_partitioned.treefile`

- ModelFinder (`-m MFP`) per segment -> best-fit model by BIC
- ML tree per segment, 1000 ultrafast bootstraps + SH-aLRT
- One concatenated tree partitioned by segment

---

## Stage 4 -> Bayesian tree (method comparison)

**Script:** `04_mrbayes.sh`
**Out:** `results/mrbayes/*.con.tre`, `*.pstat`

---

## Stage 5 -> Tip-dated molecular clock

**Script:** `05_dating.sh`
**Out:** `results/rates_per_segment.csv`, time-scaled trees

TreeTime per segment, using collection dates. Produces a substitution rate with
a confidence interval for each of the eight segments.

---
