# Comparator-correlation covariance verification

Date: 2026-12-31

Let `A` and `B` denote the primary migraine and comparator log-odds estimates.
The direction-aligned contrast is

`delta = abs(A) - sign(A) * B = sign(A) * (A - B)`.

Multiplying a random variable by -1 does not change its variance, and the
squared sign factor is 1. Therefore the covariance term uses the assumed raw
correlation directly for every lead:

`Var(delta) = SE(A)^2 + SE(B)^2 - 2 * rho_raw * SE(A) * SE(B)`.

An independent reconstruction verified the identity
`delta = sign(A) * (A - B)` across all available comparisons, with a maximum
absolute numerical error of `9.71e-17`.

The earlier implementation incorrectly multiplied `rho_raw` by
`sign(A * B)`. This affected 39 of 126 comparisons at each nonzero correlation
scenario and changed their standard errors, P values and FDR values. No
comparison classification changed, and the five-scenario summary was unchanged:

- rho 0.00: 110 predominant, 11 similar, 5 power-limited; 17 Tier 1/2
- rho 0.25/0.50: 112 predominant, 9 similar, 5 power-limited; 18 Tier 1/2
- rho 0.75/0.95: 115/117 predominant, 6/4 similar, 5 power-limited; 19 Tier 1/2
- no comparator-predominant contrast in any scenario

The implementation, per-comparison outputs, JSON method description and
supplementary note were corrected. Main conclusions and retained-region
membership are unchanged.
