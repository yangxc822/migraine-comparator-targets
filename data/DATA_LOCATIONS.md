# Downloaded source data

The complete public data snapshots are stored outside the code archive to avoid
redistributing large source files.

Local root:

`C:\Users\12963\.codex\visualizations\2026\12\03\01a23c24-ac84-74a3-8dcb-977a6456e6fb\data\raw`

Downloaded or region-queried content:

- FinnGen release 12 summary statistics and tabix indexes
- GTEx version 8 eQTL and covariate files
- eQTL Catalogue GTEx v8 complete nominal summary statistics, queried by
  GRCh38 region
- 1000 Genomes 30x phased GRCh38 EUR genotypes, queried by GRCh38 region
- GWAS Catalog GCST90000016 files
- ChEMBL release 37 SQLite archive and mapping files
- Open Targets API snapshots
- ClinicalTrials.gov stopped-study snapshot
- GTEx version 8 CAVIAR fine-mapping archive
- eQTL Catalogue GTEx metadata
- Full-locus input extracts, EUR LD matrices, and SuSiE result tables under
  `data/full_locus`

Integrity records:

- `data/download_manifest.json`
- `data/raw_sha256.json`
- `data/下载清单.md`
- `data/extended_download_manifest.json`

The extracted ChEMBL database is stored at:

`C:\Users\12963\.codex\visualizations\2026\12\03\01a23c24-ac84-74a3-8dcb-977a6456e6fb\data\processed\chembl\chembl_37.db`

The sites-only phase-1 VCF from the abandoned LD route is quarantined in
`data/raw/incomplete_1000g/` and was not used. The full-locus analysis used
region-level queries against the phased 30x GRCh38 1000 Genomes VCF.
