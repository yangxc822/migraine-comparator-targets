# Raw GTEx v10 positive controls

## Purpose

These analyses test whether the study coloc.susie implementation can recover
established shared eQTL-migraine signals. They are separate from the primary
13-gene full-locus analysis.

## Selected pairs

| Gene | GTEx v10 tissue | Outcome | Frozen benchmark |
|---|---|---|---|
| PHACTR1 | Artery coronary | GCST90000016 migraine | Open Targets PP.H4 1.0 |
| LRP1 | Artery tibial | GCST90000016 migraine | Open Targets PP.H4 0.99994 |

## Matching and analysis

- GTEx v10 significant single-tissue eQTL variants were obtained from the GTEx
  portal API.
- QTL effect alleles were matched exactly to GCST90000016 migraine summary
  statistics, including allele flips.
- The eQTL standard error was derived from the normalized effect size and
  two-sided P value.
- LD was estimated in 503 1000 Genomes EUR samples.
- SuSiE used up to 10 signals, 500 iterations, fixed residual variance,
  `p1=1e-4`, `p2=1e-4`, and `p12=1e-5`.

## Results

PHACTR1 produced one credible set in each dataset from 52 matched variants.
PP.H4 was 0.999996 and PP.H3 was 4.27e-6. Both credible-set leads were
6:12903725:A:G, rs9349379.

LRP1 produced one credible set in each dataset from 115 matched variants.
PP.H4 was 0.999746 and PP.H3 was 2.54e-4. Both credible-set leads were
12:57133500:T:C, rs11172113.

## Boundary

GTEx v10 portal all-pairs files were not public for these analyses. The raw
controls therefore used all significant single-tissue QTL variants exposed by
the portal. They show that the implementation can recover known shared causal
signals when informative QTL variants are available. They are not described as
complete full-locus replications of GTEx v10.
