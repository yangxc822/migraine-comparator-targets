# Extended tissue, MR, and colocalisation analysis

## Analyses added

- All 49 adult GTEx tissues were screened for candidate eGenes.
- 43 tissues contained at least one candidate eGene.
- 147 candidate gene-tissue pairs were retained.
- 31 gene-tissue pairs had at least two independent cis-eQTLs.
- 26 pairs produced an evaluable multi-instrument MR model after allele matching.
- 156 primary-versus-comparator specificity tests were performed.
- Comparator-correlation sensitivity repeated all 126 effect differences at
  assumed raw correlations of 0.00, 0.25, 0.50, 0.75, and 0.95.
- Full-locus `coloc.susie` was run in all 17 gene-tissue pairs.
- Each test used every available biallelic SNP in a 1 Mb window around the lead
  that was shared by GTEx, FinnGen, and the 1000 Genomes 30x phased GRCh38
  reference after exact allele matching, MAF >= 0.01, and genotype missingness
  <= 2%.
- No top-SNP cap or LD pruning was applied. EUR LD was estimated from phased
  genotypes in 503 ancestry-matched samples.

## Multi-instrument MR

The inverse-variance estimate used multiplicative random effects. The weighted
median used 1,000 parametric bootstrap resamples. MR-Egger was fitted when at
least three instruments were available.

- 5/26 primary migraine models reached P<0.05.
- 17 models used two instruments and nine used three or more.
- 2/9 models with at least three instruments had concordant IVW and weighted
  median significance.
- 0/26 models met all four criteria: IVW P<0.05, weighted-median P<0.05 in the
  same direction, MR-Egger intercept P>=0.05, and Cochran Q P>=0.05.
- 5/156 specificity contrasts passed FDR correction.

## Comparator-correlation sensitivity

The primary analysis used zero covariance between migraine and comparator
log-odds estimates. Under shared controls, the aligned difference can have a
positive or negative covariance term depending on effect directions.

| Assumed raw correlation | Migraine-predominant | Similar | Comparator-predominant | Tier 1/2 | Original Tier 1/2 retained |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 110 | 11 | 0 | 17 | 17 |
| 0.25 | 112 | 9 | 0 | 18 | 17 |
| 0.50 | 112 | 9 | 0 | 18 | 17 |
| 0.75 | 115 | 6 | 0 | 19 | 17 |
| 0.95 | 117 | 4 | 0 | 19 | 17 |

All original Tier 1/2 regions were retained. At the 0.95 stress bound, six
region labels changed, and two exploratory regions entered the expanded Tier
1/2 set. The candidate set is therefore robust, while exact tier labels depend
on the unknown covariance structure.

## Colocalisation

Both eQTL and FinnGen SuSiE models converged in all 17 pairs, and the median
number of shared SNPs was 4,356 (range 2,601-7,303). Seven pairs produced at
least one credible set in both datasets, giving 11 credible-set comparisons.
PP.H4 reached 0.80 or higher for one pair:

| Gene | Tissue | PP.H4 | Shared SNPs | Interpretation |
|---|---|---:|---:|---|
| REEP3 | Testis | 0.880 | 4,336 | Sole PP.H4>=0.80 result; PP.H3=0.116, maximum eQTL/FinnGen PIPs 0.041/0.084; hypothesis-generating, not a drug target |

The next highest PP.H4 was 0.360 for REEP3 in cultured fibroblasts. LRP1 in
sun-exposed skin produced one eQTL and four FinnGen credible sets, but PP.H4 was
0.031 and PP.H3 was 0.953. PHACTR1 produced one eQTL credible set and no FinnGen
credible set. Ten pairs did not produce a paired credible set.

## Interpretation

The full-locus result overturns the earlier credible-set colocalisation signals
for PHACTR1, LRP1, and PINX1. The one surviving PP.H4>=0.80 result is REEP3 in
testis, but its low PIPs and uncertain therapeutic relevance make it
hypothesis-generating only. No tissue combines a robust
multi-instrument MR signal with strong full-locus colocalisation. Because the LD
reference is external 1000 Genomes EUR rather than Finnish or in-sample LD, a
missing credible set is not proof that no causal effect exists.

## Machine-readable outputs

- `tables/tableS8_tissue_eqtl_screen.csv`
- `tables/tableS9_tissue_eqtl_summary.csv`
- `tables/tableS10_multitool_mr_primary.csv`
- `tables/table6_extended_target_evidence.csv`
- `data/multitool_mr_results.csv`
- `data/multitool_mr_specificity.csv`
- `data/full_locus/results/full_locus_coloc_susie_summary.csv`
- `data/full_locus/results/full_locus_coloc_susie_pairs.csv`
- `figures/Figure7_tissue_mr_coloc.png`
