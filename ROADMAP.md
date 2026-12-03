Roadmap

Pipeline stages, what each produces, and what can go wrong. Deadlines at the bottom.

Stages 0–2 are complete. Script numbering below reflects the actual files.

Stage 0 — Validate the download ✅

Script: 00_validate_download.R
In: data/raw/metadata.csv
Out: pass/fail report, exits non-zero on failure

Checks subtype composition, host, date coverage, record count, per-year distribution, and segment parseability.

Gate: do not continue until this passes. The first download attempt looked fine and was unusable — wrong subtype mix, nothing after 2017, and a result set two orders of magnitude too small. See DATA.md for the two filters that cause this.

Stage 1 — Match and subsample ✅

Script: 01_match_subsample.R
Out: data/processed/metadata.csv, accessions_final.txt, sampling_summary.csv, attrition.csv

Filter to H3N2 using the Genotype column (not Organism_Name — see DATA.md).
Filter to Homo sapiens, segments 1–8, parseable collection dates in range.
Enforce full-length per segment by sequence length, since NCBI's completeness flag is unusable for segmented viruses.
Normalise strain names; keep one record per strain × segment, preferring day-resolution dates, then longer sequences.
Keep only strains with all 8 segments.
Subsample 2 strains per year, spreading across countries within each year.

Realised: 878,452 → 416 sequences, 52 strains, all 26 years covered. 41,692 complete strains were available to choose from.

Observed: 2020 yielded only 239 complete strains against 6,914 in 2022. This is the genuine collapse in influenza circulation under COVID-19 distancing measures, not a data artefact. Worth a sentence in the methods.

Stage 2 — Fetch sequences ✅

Script: 02*fetch_sequences.R
Out: data/raw/sequences_raw.fasta, data/processed/segment{1..8}*{GENE}.fasta

Fetches only the 416 selected accessions. Headers written as STRAIN|YYYY-MM-DD so IQ-TREE, MrBayes and TreeTime can all parse tip dates from the label.

Checks passed: 52 sequences per segment; tip labels identical across all eight segments; no sequence above 1% ambiguous bases.

Mean lengths: PB2 2333, PB1 2332, PA 2222, HA 1755, NP 1563, NA 1459, M 1020, NS 882 bp.

Stage 3 — Align

Script: 03_align.sh
Out: data/processed/segment{1..8}\_aligned.fasta

MAFFT per segment, codon-aware for coding regions (translate → align → back-translate, or MACSE).

Watch for: segments 7 (M) and 8 (NS) have overlapping reading frames, so a single codon-aware alignment cannot be in-frame for both products. Decide which reading frame you align to (M1 and NS1 are the conventional choices) and state it in the methods. This is the step most likely to silently produce garbage that HyPhy will happily analyse.

Check: alignment lengths are multiples of 3 for coding regions; eyeball at least one alignment in a viewer before trusting all eight.

Stage 4 — Model selection and ML trees

Script: 04_modelfinder_trees.sh
Out: results/segment{1..8}.treefile, .iqtree, .log; results/concat_partitioned.treefile

ModelFinder (-m MFP) per segment → best-fit model by BIC
ML tree per segment, 1000 ultrafast bootstraps + SH-aLRT
One concatenated tree partitioned by segment

Note: the concatenated tree assumes a single shared history, which reassortment violates. Frame it as the null the per-segment trees are tested against, not as "the" phylogeny.

Record: the selected model per segment — it goes in a methods table.

Also record: polytomy counts per segment. Conserved segments (M, NS) will contain identical sequences producing zero-length branches; HA and NA likely will not. That asymmetry is a result in itself, visible before any clock analysis runs.

Stage 5 — Bayesian tree (method comparison)

Script: 05_mrbayes.sh
Out: results/mrbayes/_.con.tre, _.pstat

At 52 taxa the full taxon set is tractable — no reduced subset needed, so both methods see identical data and the comparison is clean.

Report: average ESS > 200 and PSRF < 1.01 in a convergence table.

Stage 6 — Tip-dated molecular clock ← the core result

Script: 06_dating.sh
Out: results/rates_per_segment.csv, time-scaled trees

TreeTime per segment using collection dates. Produces a substitution rate with a confidence interval for each of the eight segments.

This is the analysis the whole project rests on. Everything else supports it.

Watch for:

weak temporal signal on the shorter segments (M ~1,020 bp, NS ~882 bp)
artificially narrow CIs — run a date-randomization test as a sanity check
outlier tips distorting the root-to-tip regression; TreeTime flags these
polytomies: TreeTime wants a binary tree. Either let it resolve them or use ape::multi2di(tree, random = TRUE) with a fixed seed.

Check and report: root-to-tip regression R² per segment. Low R² means that segment's rate estimate should be treated cautiously.

Stage 7 — Selection tests

Script: 07_selection.sh
Out: results/hyphy/\*.json

Per segment: BUSTED (gene-wide), MEME and FUBAR (site-level). Then check whether positively selected HA sites fall in the classical H3 antigenic sites A–E. This needs H3 numbering, so map against an H3N2 reference (A/Aichi/2/1968 or A/Hong Kong/1/1968) — not an H1N1 one.

Note: this is the one component not covered in class. Already flagged to the instructor.

Stage 8 — Topology concordance (optional)

Script: 08_concordance.sh
Out: results/rf_distances.csv, gCF/sCF values

Robinson-Foulds distances between per-segment trees; gene and site concordance factors via IQ-TREE --gcf/--scf. Reads as a reassortment signal.

First thing to cut if time runs short. Interesting, not required.

Stage 9 — Statistical comparison

Formal test of surface (HA, NA) vs. internal (six) rates.

Caveat to state plainly: n = 2 vs. n = 6. No test is well powered at that size. Report effect size and confidence intervals alongside any p-value, and avoid significance language the design cannot support.

Fallback if the clock analyses show overlapping CIs: a relative rates test, per the instructor's suggestion. The natural form here is not the classic three-taxon Tajima test but a paired comparison across loci — for every strain pair, compute patristic distance in segment A and segment B from the same tips, then test whether surface-segment distances are systematically larger. Same taxa in both, so it is a clean paired design and it sidesteps the clock entirely.

PAML branch models were considered and dropped as too much work alongside eight clock analyses.

Stage 10 — Figures
Figure Content
1 Annotated time-scaled tree (HA), tips coloured by year or region
2 Per-segment substitution rate with CIs, surface vs. internal coloured
3 Surface vs. internal comparison
4 HA positively selected sites, antigenic sites A–E marked
5 (optional) Per-segment topology comparison / tanglegram

ggtree + ggplot2. Every figure needs a standalone caption and a cross-reference in the text — explicitly in the rubric.

Stage 11 — Write-up

paper.Rmd → PDF. Submit both.

Format requirements from the course formatting guide:

bibliography: references.bib in the YAML header
[@citekey] inline citations
captions via chunk options (fig.cap=) so cross-references auto-number
bookdown::pdf_document2 output, and \@ref(fig:label) in the text — plain pdf_document does not support cross-referencing
knitr::kable() or gt for tables
echo=FALSE on plotting chunks; eval=FALSE on shell-command chunks
no stray code in the rendered PDF
Deadlines
When What
Second week of November Project idea submitted ✅
Before Thanksgiving break Meet with instructor ✅
Last day of class Data downloaded and ready ✅
Final exam date Paper + .Rmd submitted — counts as the final exam
Scope control

If time runs short, cut in this order:

Stage 8 (concordance / reassortment)
Stage 5 (MrBayes) — but this costs the method-comparison angle
Reduce taxa below 52

Do not cut Stage 6. It is the project.
