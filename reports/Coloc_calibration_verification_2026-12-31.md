# Colocalisation simulation verification

Date: 2026-12-31

The synthetic calibration was rerun with seed `20261205`, a 300-variant AR(0.7)
LD matrix, and ten simulations for each causal configuration.

## Results

- Shared causal: 6 of 10 runs produced credible-set pairs. All 6 had at least
  one credible-set pair with PP.H4 >= 0.80.
- In every estimable shared-causal run, PP.H3 at the maximum-PP.H4 pair was
  effectively zero (the maximum observed value was 4.14e-14). The cross-pair
  maximum PP.H3 was >= 0.80 in 6 runs, but always arose from a different
  credible-set pair.
- No shared-causal run had PP.H4 >= 0.80 and PP.H3 >= 0.80 in the same
  credible-set pair.
- Distinct causal: 7 of 10 runs were estimable. No run had any pair with
  PP.H4 >= 0.50, while 6 runs had at least one pair with PP.H3 >= 0.80.
  Again, no pair had both PP.H4 >= 0.80 and PP.H3 >= 0.80.

## Reporting correction

The original summary table placed the cross-pair maxima for PP.H3 and PP.H4
side by side without identifying that they could come from different
credible-set pairs. Table S10b now labels the maxima as "any pair" and adds a
separate same-pair double-high column, which is zero in both scenarios.
