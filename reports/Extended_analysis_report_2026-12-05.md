## Material Passport

- Origin Skill: experiment-agent
- Origin Mode: run
- Origin Date: 2026-12-05
- Verification Status: ANALYZED
- Version Label: jhp_extended_analysis_v1

## Experiment Result

- **ID**: JHP-extended-analyses-20261205
- **Type**: analysis
- **Status**: completed
- **Working Directory**: `C:\Users\12963\.codex\visualizations\2026\12\03\01a23c24-ac84-74a3-8dcb-977a6456e6fb`
- **Commands**:
  - `py analysis/24_l2g_opentargets.py`
  - `py analysis/25_hautakangas_beta_sensitivity.py`
  - `py analysis/26_positive_control_coloc.py`
  - `Rscript analysis/26_positive_control_coloc.R --iterations=10`
  - `py analysis/27_prepare_ldsc_sumstats.py`
  - `py analysis/28_ldsc_genetic_correlation.py`
  - `Rscript analysis/29_genomic_sem_model.R`
- **Exit Code**: 0 for all final runs

### Output Summary

#### L2G

- Open Targets returned 17 FinnGen R12 migraine credible sets.
- These contained 19 primary leads; two MHC leads had no usable set.
- Four leads had a top L2G score above 0.80: PHACTR1, IRAG1, PRDM16, and BRINP1.
- Eight leads exceeded 0.50.
- The top L2G target matched the nearest-gene annotation for 12 leads and differed for six.
- CACNA1A retained CACNA1A as its top target but with an L2G score of 0.347.

#### LDSC

- Pairwise LDSC used 1,178,952 HapMap3 variants and 1000 Genomes Phase 3 European LD scores.
- Migraine observed-scale h2 was 0.024 (SE 0.002).
- Migraine genetic correlations:
  - other headache 0.812 (0.039)
  - broad pain 0.712 (0.032)
  - IBS 0.678 (0.071)
  - back pain 0.619 (0.036)
  - depression 0.476 (0.040)
  - anxiety 0.461 (0.042)

#### GenomicSEM

- A shared comparator factor was measured by six comparator phenotypes.
- Migraine was regressed on the shared factor.
- The model used observed-scale genetic covariance without a prevalence-based liability transform.
- Standardized migraine path: 0.737 (SE 0.035).
- Variance captured by shared comparator liability: 54.3%.
- Migraine-specific residual fraction: 45.7%.
- Fit was acceptable but imperfect: CFI 0.904, SRMR 0.096.

#### Hautakangas effect substitution

- Seven of 21 primary leads mapped to the published 123-locus set.
- Mapping types: two exact RSIDs, four published-region matches, one nearest-within-500-kb match.
- Evaluable contrasts: 42.
- Relations: 33 migraine-predominant, four similar, five power-limited.
- Five of seven original Tier 1/2 regions remained Tier 1/2.
- Two original Tier 1/2 regions changed tier.
- The two exact-RSID matches produced 11 predominant contrasts among 12.

#### Positive-control colocalisation

- Frozen Open Targets evidence contained 101 unique target-outcome pairs with PP.H4 at least 0.80 in migraine or headache contexts.
- Ten shared-causal simulations were run on a 300-variant AR(0.7) LD matrix.
- Six positive simulations were estimable; all six had PP.H4 at least 0.80.
- Seven distinct-causal simulations were estimable.
- None of the distinct-causal runs had PP.H4 at least 0.50.
- Six of seven distinct-causal runs had PP.H3 at least 0.80.
- Non-estimable simulations were treated as uninformative, not PASS.

### Anomalies and Boundaries

- The Hautakangas main meta-analysis does not provide complete genome-wide summary statistics in GWAS Catalog.
- The Hautakangas sensitivity therefore used published locus-level effects and matched only 7 of 21 primary leads.
- The LDSC and GenomicSEM analyses used European reference LD and FinnGen R12 phenotypes.
- The GenomicSEM single-factor model is a sensitivity synthesis, not a causal decomposition.
- Open Targets positive pairs were used as frozen external benchmarks, not reanalyzed as newly generated raw QTL data.
- The synthetic coloc.susie calibration is methodological and is not biological evidence.
- A raw-data source-mismatch probe using GTEx v8 skin LRP1 and Choquet migraine gave PP.H4 0.144 and PP.H3 0.844. PHACTR1 produced no paired credible sets. This does not test the same GTEx v10 tissue pair reported by Open Targets.

### Output Files

- `tables/tableS16_l2g_annotations.csv`
- `tables/tableS17_hautakangas_locus_mapping.csv`
- `tables/tableS18_hautakangas_beta_sensitivity_tiers.csv`
- `data/hautakangas_beta_sensitivity_contrasts.csv`
- `tables/tableS19_positive_control_coloc.csv`
- `data/positive_control_coloc_simulations.csv`
- `data/positive_control_coloc_simulation_summary.json`
- `data/positive_control_real_migraine_coloc.csv`
- `tables/tableS20_ldsc_genetic_correlations.csv`
- `data/ldsc_genetic_correlation_matrix.csv`
- `data/genomic_sem_ldsc_output.RData`
- `tables/tableS21_genomic_sem_model.csv`
- `data/genomic_sem_summary.json`

### Reproducibility

- LDSC and GenomicSEM were executed in this workspace from FinnGen R12 summary statistics.
- The L2G, LDSC, and LDSC-sensitivity analyses are deterministic for frozen inputs.
- The positive-control simulation is stochastic and used seed `20261205`.
- Verification status is `ANALYZED`; no independent external replication of the new analyses was performed.
