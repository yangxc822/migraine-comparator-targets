# Comparator-adjusted migraine target prioritisation

This repository contains the analysis code, aggregate result tables, reference
metadata, and publication figures for:

**Separating regional specificity from target-level corroboration in migraine:
a comparator-adjusted, multi-layer evidence analysis**

## Study summary

The analysis uses FinnGen release 12 to compare 21 clinically defined migraine
lead regions with six prespecified pain, psychiatric, and broad-pain endpoints.
It then adds exact-RSID external direction checks, GTEx cis-eQTL instruments,
Open Targets annotations, ChEMBL mechanisms, and a ClinicalTrials.gov stopped
study audit.

Key aggregate findings:

- 126 primary lead-comparator contrasts, with 110 migraine-predominant,
  11 similar, and five power-limited.
- No comparator-predominant contrast after false discovery rate control.
- Comparator-correlation stress tests from 0 to 0.95 retained all 17 original
  Tier 1/2 members, although the total Tier 1/2 set expanded to 18-19 regions
  and exact labels changed at high correlation.
- 17 Tier 1 or Tier 2 regions among 19 non-MHC primary leads.
- 14 exact external RSID matches, all with concordant direction.
- Ten annotated protein-coding genes, six with usable cis-eQTL instruments.
- None of 54 gene-level specificity contrasts was significant before or after FDR.
- 147 candidate gene-tissue pairs across 43 GTEx tissues, including 31 with
  multiple independent eQTLs.
- Five of 26 evaluable multi-instrument MR models reached primary P<0.05, but no
  model met all IVW, weighted-median, Egger-intercept, and heterogeneity criteria.
- Full-locus `coloc.susie` was run in 17 gene-tissue pairs using 2,601-7,303
  shared SNPs per test and EUR LD from the 1000 Genomes 30x GRCh38 reference.
- Both SuSiE models converged in all 17 pairs, seven produced paired credible
  sets, and only REEP3 in testis reached PP.H4 >= 0.80 (0.880).
- That REEP3-testis result is hypothesis-generating only: its credible sets had
  low PIPs, the tissue relevance is uncertain, and no robust MR convergence was
  observed.
- Five safety or toxicity records among 174 stopped studies.

## Subsequently added sensitivity analyses

The analyses in this section were subsequently added as sensitivity analyses
after the originally planned comparator-first analysis. They were not used to
define the original Tier 1/2 region set.

- Open Targets L2G mapped 19 primary leads to 17 FinnGen R12 migraine credible sets.
- Four leads had a top L2G score above 0.80; six predicted leads changed from
  the nearest-gene annotation.
- Pairwise LDSC used 1,178,952 HapMap3 variants.
- Migraine genetic correlations ranged from 0.461 with anxiety to 0.812 with
  other headache.
- A comparator-only GenomicSEM model attributed 54.3% of migraine genetic
  variance to shared liability and 45.7% to a specific residual.
- Seven primary leads mapped to the published Hautakangas 123-locus set; five
  of the seven original Tier 1/2 regions remained Tier 1/2.
- Synthetic `coloc.susie` calibration recovered high PP.H4 in all six estimable
  shared-causal simulations and no high PP.H4 in seven estimable distinct-causal
  simulations.
- A source-mismatch raw-data probe using GTEx v8 LRP1 skin eQTL and Choquet
  migraine gave PP.H4 0.144 and PP.H3 0.844; it is not treated as a passed
  positive control because the benchmark used GTEx v10 artery tissue.
- Two raw GTEx v10 positive controls used established PHACTR1 and LRP1
  eQTL-migraine pairs.
- PHACTR1 in artery coronary gave PP.H4 0.999996 and LRP1 in artery tibial gave
  PP.H4 0.999746, each with one credible set in both datasets.
- The credible-set leads were identical across QTL and migraine in both pairs:
  rs9349379 and rs11172113.
- These controls used portal-exposed significant QTL variants rather than
  complete GTEx v10 nominal all-pairs files. This boundary is reported in
  Table S19d.

## Data sources

The repository does not redistribute the large public source snapshots. The
download and checksum scripts recreate the source layout from:

- FinnGen release 12 summary statistics
- GTEx version 8 cis-eQTL data across the adult tissue archive
- eQTL Catalogue GTEx v8 complete nominal summary statistics
- GTEx version 8 CAVIAR fine-mapping results
- 1000 Genomes 30x phased GRCh38 EUR LD
- GWAS Catalog study GCST90000016
- Open Targets Platform
- ChEMBL release 37
- ClinicalTrials.gov API version 2

Source URLs, byte counts, and SHA-256 hashes are recorded in
`data/download_manifest.json` and `data/raw_sha256.json`.

## Reproduce the analysis

Use Python 3.12 or newer and R 4.6 or newer. The analysis uses pandas,
python-docx, and base R.

```powershell
python analysis/download_all_data.py
python analysis/download_api_snapshots.py
python analysis/01_finngen.py
python analysis/02_targets_local.py
python analysis/03_external_replication.py
python analysis/03_drug_trials.py
python analysis/04_trial_drug_evidence.py
python analysis/05_pathway_controls.py
python analysis/06_publication_metrics.py
python analysis/08_tissue_eqtl_screen.py
Rscript analysis/09_multitool_mr.R
python analysis/14_prepare_finemapped_coloc.py
Rscript analysis/19_build_grch38_credible_ld.R
Rscript analysis/15_coloc_from_prepared.R
Rscript analysis/20_extract_full_locus_inputs.R
Rscript analysis/21_full_locus_coloc_susie.R
python analysis/22_comparator_correlation_sensitivity.py
python analysis/24_l2g_opentargets.py
python analysis/25_hautakangas_beta_sensitivity.py
python analysis/26_positive_control_coloc.py
Rscript analysis/26_positive_control_coloc.R --iterations=10
Rscript analysis/26_real_positive_control_coloc.R
Rscript analysis/30_gt_ex_v10_positive_control_susie.R
python analysis/27_prepare_ldsc_sumstats.py
python analysis/28_ldsc_genetic_correlation.py
Rscript analysis/29_genomic_sem_model.R
python analysis/16_extended_evidence_summary.py
Rscript analysis/07_publication_figures.R
Rscript analysis/07b_revise_figure2.R
Rscript analysis/07c_revise_figure3.R
Rscript analysis/17_extended_evidence_figure.R
python analysis/18_extended_data_manifest.py
```

## Repository scope

Included:

- Analysis and download scripts
- Aggregate result tables
- Publication figures in PNG and vector SVG formats
- Analysis reports and evidence limitations
- Figure source data and draw.io files
- Tissue-wide eQTL, multi-instrument MR, and full-locus SuSiE coloc outputs
- L2G, LDSC, GenomicSEM, Hautakangas effect, and positive-control sensitivity outputs

Excluded:

- Manuscript source, supplementary Word files, cover letter, and PDFs
- Raw multi-gigabyte summary statistics
- Local ChEMBL SQLite database
- Temporary renderer files and caches

## Data availability

The original public data remain available from FinnGen, GTEx, the eQTL
Catalogue, 1000 Genomes, GWAS Catalog, Open Targets, ChEMBL, and
ClinicalTrials.gov. Disease- and phenotype-association analyses use aggregate
summary statistics; no individual-level disease or clinical records are used.
The only individual-level data used by the workflow are publicly released,
de-identified 1000 Genomes reference genotypes, used solely as an
ancestry-matched population reference for linkage-disequilibrium estimation
and not linked to phenotype or health records. This repository retains the
analysis code and aggregate outputs needed to audit and reproduce the reported
results without redistributing restricted or very large source snapshots.

## License

No open-source license has been assigned yet. Add one before public release if
reuse is intended.
