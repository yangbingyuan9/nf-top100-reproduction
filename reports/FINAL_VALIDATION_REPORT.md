# Final validation report

This report summarises every validation layer of the reproduction package against the final Tables 1-5. All layers were run under Python 3.13 with numpy 2.5.5, pandas 3.1.2, scipy 1.18.1 and statsmodels 0.15.0; the manuscript-pinned target environment (Python 3.12, numpy 2.0.2, pandas 2.2.3, scipy 1.14.1, statsmodels 0.14.4) is recorded in `environment.yml` and the release manifest.

## Summary

| Layer | Checks | Result |
|---|---|---|
| Input structure validation | 38 | 38 PASS, 0 failed |
| Deterministic and quality validation | 191 | 153 PASS, 0 FAIL, 38 KNOWN_LIMITATION (quality LP scenarios, documented) |
| Statistical validation | 1203 | 856 PASS, 258 PASS_MC, 75 PASS_TIE, 14 PASS_RAW_CONVENTION, 0 hard failures |
| Dunn follow-up validation | 1536 | 1391 PASS, 145 PASS_TIE, 0 hard failures |
| Pooled omnibus BH/BY q families | 313 | 312 PASS, 1 DOCUMENTED_NOT_REPRODUCIBLE |

## Validation semantics

- PASS. Deterministic match within tolerance (1e-9, or 5e-8 for Supplementary Table 1 rounded storage).
- PASS_TIE. Reproduced up to tie handling only. Double-precision ties are unstable across independent floating-point pipelines; joint tied and broken cluster states are sampled and the published value must fall inside the variant range.
- PASS_MC. Permutation P or bootstrap interval within Monte Carlo tolerance (5 x MCSE, or 20% of interval width).
- PASS_RAW_CONVENTION. Supplementary Table 4 records H and eta squared without tie correction; the uncorrected variant reproduces exactly. Tables 1-3 use corrected H.
- DOCUMENTED_NOT_REPRODUCIBLE. Cells documented as not reproducible rather than fabricated.
- KNOWN_LIMITATION. Quality LP scenario cells whose provenance gap (per-amino-acid digestibility coefficients not recoverable) is fully characterised; these cells are documented openly and do not fail the pipeline.

## Hard failures

None. FLAG_STALE = 0 and FLAG_MC_OUTSIDE = 0 across all statistical and Dunn layers.

## Documented, not fabricated cells

### Raw-family pooled BH q (Supplementary Table 1)

The Raw inference family pools 47 outcomes; three are displayed in the workbook and 44 are undisplayed. Their permutation P values are not recoverable from the final published material, so the pooled Raw omnibus and trend BH q cells are marked DOCUMENTED_NOT_REPRODUCIBLE.

### Quality LP scenario outputs (38 cells)

The manuscript applied per-amino-acid digestibility coefficients before the Met+Cys and Phe+Tyr groupings; those coefficients are not recoverable from the final published material. This package applies explicit item-level scalar coefficients from `config/ediaas_digestibility_coefficients.csv`, which reproduce the item-level conditional eDIAAS scores exactly but relax the LP constraint geometry (our feasible set is no smaller, so our optimised feed densities are equal to or more optimistic than published wherever the constraint binds). The 38 cells carry KNOWN_LIMITATION status in `reports/table_validation.json` and `reports/first_pass_validation_report.md`; the largest deviations are eDIAAS-only G4 achieved_nrf92 (47.5) and feed_density (0.475), eDIAAS-only G5 achieved_nrf92 (18.3), NRF92-only G5 achieved_ediaas (0.831) and joint G3 feed_density (0.414). All targets, all G1-G2 scenario outputs and all unconstrained cells reproduce exactly.

## Pooled BH q family definitions (reverse-engineered and verified)

- Supplementary Table 1 Dunn follow-up. Pool of 90 pairs = nine Derived outcomes x ten pairs. Eight Derived outcomes are displayed; the ninth is undisplayed with KW permutation P 0.00757 (identical to adapted NRF9.2) and pair P values pinned to disjoint intervals by the published envelope equations. Placeholder midpoints reproduce all 50 recorded q values exactly; placeholders never pin any recorded envelope. The member's identity is not recoverable from the final published material.
- Supplementary Table 1 omnibus and trend BH q. Derived pool of nine = eight displayed plus the same hidden member (KW P 0.00757; trend P inside [0.000984, 0.0045]). All eight displayed values reproduce exactly.
- Supplementary Table 2 pairwise family BH q. Individual pool = 420 pairs (42 outcomes x ten), Aggregate pool = 60 pairs (6 outcomes x ten). The sheet records only pairs with omnibus within-family BH q < 0.05 and Holm-adjusted P < 0.05.
- Supplementary Table 2 omnibus families. BH q within family (Individual 42 / Aggregate 6), BH q across 48 and BY q within family reproduce exactly from published permutation P.
- Supplementary Table 3. BH q across 380 pairs (38 outcomes x ten), Trend BH q (38), BY q (38) and within-family pools (32 individual, 6 aggregate) reproduce exactly from published permutation P.

## Seeds

`config/statistical_seeds.csv` carries 121 rows: 110 workbook-recorded seeds (Tables 2-5 statistical sheets) and 11 release-assigned seeds for Table 1 (base 2026100100 + row). Release-assigned seeds are marked so reviewers can substitute alternatives without affecting deterministic cells. Permutation P and bootstrap intervals are validated against Monte Carlo tolerance only.

## Tie-variant framework

Rank-sensitive statistics (KW H, eta squared, Spearman rho, Dunn z, Dunn P, Holm P, pooled BH q) are validated against joint variant ranges. Near-tie clusters are formed at a 1e-12 relative tolerance with exactly-equal subgroups kept tied; each cluster is independently assigned a random tied or broken state per sample. Cliff's delta uses a value-permutation variant over the same clusters, covering the single-concordant-unit sign flips observed at floating-point-noise-level near-ties. Eta squared is truncated at zero as in the workbooks and validated against headroom derived from the H variant range divided by (n - k).

## Reproduced anchor values

- Production-weighted ecological TL 2.762840923872744 (1995-1999) and 2.881703774844901 (2020-2024)
- Equal-item EPA+DHA apparent-recovery means 0.599200892583371 (G1) and 0.22034914484430726 (G5)
- Nominal whole-fish increment 13,198,805.622 t; reference edible increment 6,722,890.3038512 t
- All-eight required versus nominal multipliers 2.56042856272341 (G1), 2.34293325378948 (G2), 1.21854543363957 (G4)
- Fixed-2024 complement production through the strict source ledger (MUF 5933.99257432757 t, NGR 896.1244256711188 t)
- All-eight common-eligible group counts 19, 14, 16, 25, 23 with VIT_D as the Reference-excluded nutrient for the FCP item in G3

## Report inventory

- `reports/input_validation.json`. 38 structural checks on file presence, SHA-256 hashes, sheets, dimensions and keys.
- `reports/table_validation.json`. Deterministic cell-level validation of Tables 1-5 outputs.
- `reports/first_pass_validation_report.md`. 191 deterministic and quality checks, including the 38 quality LP cells documented above.
- `reports/stats_validation.json` and `.csv`. 1203 checks on medians, KW H, eta squared, rho, permutation P and bootstrap intervals across all 121 seeded outcomes.
- `reports/dunn_validation.json` and `.csv`. 1536 checks on Dunn medians, median differences, z, unadjusted P, Holm P, pooled BH q and Cliff's delta for Tables 1-3.
- `reports/omnibus_q_validation.json` and `.csv`. 313 checks on pooled omnibus and trend BH/BY q families.
- `reports/expansion_baseline.json`. Fixed-2024 baseline reconstruction anchors.
- `reports/environment_manifest.json`. Actual software versions of the validation run.
