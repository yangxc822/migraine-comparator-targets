# Public source-data layout

Large public source snapshots are not redistributed in this reviewer package.
The download scripts recreate the expected relative layout beneath `data/raw/`
in the extracted package root.

Expected source groups:

- FinnGen release 12 summary statistics and tabix indexes
- GTEx version 8 eQTL, independent-signal, covariate, and fine-mapping files
- eQTL Catalogue GTEx v8 complete nominal summary statistics
- 1000 Genomes high-coverage 30x GRCh38 phased genotypes
- GWAS Catalog study GCST90000016 files
- Open Targets API snapshots
- ChEMBL release 37 data and mappings
- ClinicalTrials.gov stopped-study snapshot

Integrity records:

- `download_manifest.json`
- `extended_download_manifest.json`
- `raw_sha256.json`

The analysis used region-level queries against the phased 30x GRCh38 1000
Genomes data. No local workstation path is required; scripts resolve paths
relative to the extracted package root.

Disease- and phenotype-association analyses used aggregate summary statistics,
not individual-level disease or clinical records. The phased 1000 Genomes
reference genotypes were used solely to estimate ancestry-matched population
linkage disequilibrium and were not linked to phenotype data.
