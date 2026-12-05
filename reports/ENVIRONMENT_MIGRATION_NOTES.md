# Extended analysis environment

The final extended analyses used:

- Python 3.15
- R 4.6.2
- LDSC Python package 2.0.1
- GenomicSEM 0.0.5
- coloc 5.2.3

The installed LDSC 2.0.1 package required compatibility adjustments for the installed pandas version:

- `delim_whitespace=True` was replaced with `sep=r"\\s+"`.
- string allele concatenation was made position-based after merging.
- two NumPy array results were converted with scalar extraction before `float()`.

These adjustments affect parsing and RNG compatibility, not the LDSC regression formulas.

The official reference archives are in `reference_inputs/`. Full raw FinnGen, GTEx, eQTL Catalogue, Open Targets, ChEMBL, and ClinicalTrials.gov snapshots are not duplicated. Their source locations and retrieval manifests are in `aggregate_data/`.
