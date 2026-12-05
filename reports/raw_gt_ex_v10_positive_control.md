# Raw GTEx v10 positive control

## Question

Can the study `coloc.susie` implementation recover established shared
eQTL-migraine signals?

## Positive pairs

| Gene | GTEx v10 tissue | Outcome | Frozen benchmark PP.H4 |
|---|---|---|---|
| PHACTR1 | Artery coronary | GCST90000016 migraine | 1.0 |
| LRP1 | Artery tibial | GCST90000016 migraine | 0.99994 |

## Analysis

The analysis used all significant single-tissue GTEx v10 eQTL variants exposed
by the portal. Variants were matched exactly to GCST90000016 by chromosome,
position, and alleles. Allele flips were handled. The eQTL standard error was
derived from the normalized effect size and P value.

LD was estimated in 503 1000 Genomes EUR samples. SuSiE used up to 10 signals,
500 iterations, fixed residual variance, `p1=1e-4`, `p2=1e-4`, and `p12=1e-5`.

## Results

| Gene | Matched variants | QTL/disease credible sets | PP.H4 | PP.H3 | Shared lead |
|---|---:|---|---:|---:|---|
| PHACTR1 | 52 | 1/1 | 0.999996 | 4.27e-6 | 6:12903725:A:G, rs9349379 |
| LRP1 | 115 | 1/1 | 0.999746 | 2.54e-4 | 12:57133500:T:C, rs11172113 |

## Interpretation

Both established pairs were estimable, and both returned near-certain shared
causal support with identical top variants in the QTL and migraine datasets.
This excludes the explanation that the pipeline cannot return a credible-set
pair at any locus.

The primary negative molecular results therefore reflect the available migraine
QTL data, tissue coverage, LD reference, and signal resolution rather than a
universal implementation failure.

## Boundary

Complete GTEx v10 nominal all-pair files were not public. These analyses
therefore used the significant QTL variant sets exposed by the portal. They
validate established signal recovery, but they are not presented as complete
full-locus replications.
