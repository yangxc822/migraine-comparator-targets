# Repository update: reviewer-package reconciliation

Date: 2026-12-19

This update synchronizes the public analysis repository with the cleaned
reviewer-facing code and aggregate-data package. It does not include the
manuscript, supplementary Word/PDF files, cover letter, or editorial-response
documents.

## Updated areas

- Analysis code path portability and table-output naming
- Sanitized source-data manifests and checksums
- Current aggregate-result table naming
- Repository README and analysis documentation

## Supplementary-table naming

The submitted supplementary tables now use continuous numbering: Tables S1-S6
are in Additional file 1 and Tables S7-S12 are in Additional file 2, including
Tables S10b-S10d. Legacy intermediate outputs that are not submitted
supplementary tables use descriptive filenames without an `S` number.

The following legacy references were updated in scripts and reports:

- `tableS16` to `tableS7`
- `tableS17` to `tableS8`
- `tableS18` to `tableS9`
- `tableS19` to `tableS10`
- `tableS19c` to `tableS10c`
- `tableS19d` to `tableS10d`
- `tableS20` to `tableS11`
- `tableS21` to `tableS12`

## Tier-stability reporting

The comparator-correlation grid retains all 17 original Tier 1/2 members in
every scenario. The total Tier 1/2 set contains 17 regions at rho=0.00, 18 at
rho=0.25 and 0.50, and 19 at rho=0.75 and 0.95. At rho=0.95, six of 21 labels
change relative to rho=0.00, with no comparator-predominant contrast.
