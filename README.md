# NF Top-100 reproduction package

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24734458.svg)](https://doi.org/10.5281/zenodo.24734458)

This package independently regenerates the deterministic accounts and the full statistical battery used in the manuscript from the final Supplementary Data 1-6. Tables 1-5 are used only as validation references and are never used to derive manuscript outputs.

## Scope

Deterministic pipeline

- Input file presence, SHA-256 hashes, required sheets, dimensions and keys
- Historical ecological trophic-level summaries
- Stage-specific harvest-mass weighting
- Formulated-feed reference inputs for 42 specification codes
- Eight core aggregate inputs
- Matched-basis apparent edible recovery
- Cohort-derived fixed targets
- Fixed-target required-input summaries
- Fixed-2024 nominal increments
- All-eight and secondary expansion accounts
- Quality-constrained linear-programming scenarios (see known limitations)

Statistical pipeline

- 121 seeded inferential outcomes: 11 Table-1 indicators, 48 Table-2 input outcomes, 38 Table-3 recovery outcomes, 8 Table-4 fixed targets and 16 Table-5 trend rows
- Vectorised Kruskal-Wallis and Spearman permutation tests (B = 99,999), Theil-Sen slopes with bootstrap intervals (B = 2,000)
- Dunn pairwise follow-up with pooled Benjamini-Hochberg and Holm adjustment
- Joint tie-variant framework for rank-sensitive statistics
- Independent validation against all five published workbooks

## Recommended environment

Python 3.12

```bash
python -m venv .venv
# Windows
.venv\Scripts\python -m pip install -r requirements.txt
# macOS and Linux
.venv/bin/python -m pip install -r requirements.txt
```

The pinned package versions match the manuscript methods.

- numpy 2.0.2
- pandas 2.2.3
- scipy 1.14.1
- statsmodels 0.14.4
- openpyxl 3.1.5

A local development environment may use newer compatible releases. The validation reports in this repository were produced under Python 3.13 with numpy 2.5.5, pandas 3.1.2, scipy 1.18.1 and statsmodels 0.15.0; the deterministic results are identical in both environments and all stochastic cells are validated against Monte Carlo tolerance rather than byte identity. The release manifest records the actual versions used for each run.

## Input layout

The six Supplementary Data workbooks are distributed with the manuscript as Supplementary Data 1-6. Place them in one directory, for example a local `data` folder. File names are locked and are validated before computation.

```text
Supplementary_Data_1_1995-2024_Five-year_Top100_item_FishBase_ecological_TL.xlsx
Supplementary_Data_2_2020-2024_Top100_item_Edible_Nutritional_Compositions.xlsx
Supplementary_Data_3_Harvest_Mass_of_Top100_Farmed_Items.xlsx
Supplementary_Data_4_Formulated_Feed_Scenario_FCR_Top100_Items.xlsx
Supplementary_Data_5_Estimated_Top100_Farmed_Items_Nutritional_Requirements_Various_Stages.xlsx
Supplementary_Data_6_Top100_Farmed_Items_Edible_Portions.xlsx
```

For independent validation, place the five final validation tables, distributed with the manuscript as Supplementary Tables 1-5, in the same directory. Validation tables are read only.

```text
Supplementary_Table_1_Nutritional_Indicators_TL_Groups.xlsx
Supplementary_Table_2_Top100_Nutrient_Inputs_and_TL_Statistics.xlsx
Supplementary_Table_3_Top100_Farmed_Items_Nutrient_Retention_Efficiency_and_Statistics.xlsx
Supplementary_Table_4_Eight_Core_Fixed_Targets_and_TL_Statistics.xlsx
Supplementary_Table_5_Required_Production_and_Reference_Input_Accounts_Under_Expansion_Scenarios.xlsx
```

## Run

Deterministic pipeline with structural table validation

```bash
python scripts/run_pipeline.py --data-dir data --output-dir outputs --report-dir reports
```

Statistical battery with all validation layers (about two minutes with the vectorised engine)

```bash
python scripts/run_statistics.py --data-dir data --output-dir outputs --report-dir reports --seeds config\statistical_seeds.csv
```

Both commands also run without table validation through `--skip-validation` for a fast smoke check.

## Seeds and random structure

`config/statistical_seeds.csv` assigns one seed row per inferential outcome (121 rows). 110 seeds are recorded verbatim in the statistical sheets of Tables 2-5 (`seed_provenance = workbook_recorded`). Table 1 records no seeds in the workbook, so eleven release-assigned seeds fill the gap (`seed_provenance = release_assigned`, base 2026100100 + row number); they are marked so reviewers can substitute any preferred seed without changing the deterministic cells. Permutation P and bootstrap intervals are validated against Monte Carlo tolerance, never exact equality.

## Validation semantics

Every validation cell carries one of the following statuses.

- PASS. Deterministic or deterministic-convention match within tolerance (1e-9, or 5e-8 for Supplementary Table 1 which stores rounded values).
- PASS_TIE. The statistic is reproduced up to tie handling only. Ties at double precision are unstable across independent floating-point pipelines, so joint tied and broken cluster states are sampled and the published value must fall inside the resulting variant range.
- PASS_MC. Permutation P or bootstrap interval within Monte Carlo tolerance (five MCSE, or 20% of the interval width).
- PASS_RAW_CONVENTION. Supplementary Table 4 records Kruskal-Wallis H and eta squared without tie correction; the uncorrected variant reproduces them exactly. Tables 1-3 use corrected H.
- FLAG_STALE / FLAG_MC_OUTSIDE. Hard failures. The current report contains none.
- DOCUMENTED_NOT_REPRODUCIBLE. Cells documented as not reproducible rather than fabricated, see pooled-family notes below.

## Pooled BH q family notes

These families pool permutation P values across outcomes. The pooling definitions below were reverse-engineered from the published workbooks and are verified exactly from the published P values alone.

- Supplementary Table 1 Dunn follow-up, 90-pair pool. The pool spans nine Derived outcomes times ten pairs. Eight Derived outcomes are displayed; the ninth is undisplayed. Its KW permutation P equals 0.00757 (identical to the adapted NRF9.2 value) and its ten pair P values are pinned to disjoint intervals by the published q envelope equations. Placeholder midpoints reproduce all 50 recorded q values exactly and the placeholders never pin any recorded envelope. Its identity is not recoverable from the final published material.
- Supplementary Table 1 omnibus and trend BH q, Derived pool of nine. The same hidden member (KW P 0.00757, trend P inside [0.000984, 0.0045]) reproduces all eight displayed q values exactly.
- Supplementary Table 1 Raw family (47 members, three displayed). The 44 undisplayed members' permutation P values are not recoverable, so the Raw BH q cells are DOCUMENTED_NOT_REPRODUCIBLE.
- Supplementary Table 2 pairwise family BH q. Individual pool = 42 outcomes times ten pairs (420), Aggregate pool = 6 outcomes times ten pairs (60). The sheet records only pairs with omnibus within-family BH q < 0.05 and Holm-adjusted P < 0.05 (64 Individual and 8 Aggregate rows).
- Supplementary Table 3 BH q across 380 pairs = 38 recovery outcomes times ten pairs, plus trend-38 and BY-38 omnibus families and within-family pools (32 individual, 6 aggregate).
- Supplementary Table 2 omnibus families. BH q within family (Individual 42 / Aggregate 6), BH q across 48 and BY q within family all reproduce exactly from published permutation P values.

## Known limitations (quality LP scenarios)

The quality-constrained linear-programming scenarios (eDIAAS-only, NRF92-only and joint, G1-G5) currently produce 153 PASS and 38 KNOWN_LIMITATION cells out of 191 checks. The provenance is fully characterised and is recorded as a known limitation rather than a fabrication of full reproduction; these cells do not fail the pipeline.

- The manuscript pipeline applied item-specific true ileal amino-acid digestibility coefficients per amino acid before the Met+Cys and Phe+Tyr groupings. Those per-amino-acid coefficients are not recoverable from the final published material. This package uses the explicit item-level scalar coefficients in `config/ediaas_digestibility_coefficients.csv`.
- The scalar coefficients reproduce the item-level conditional eDIAAS scores exactly, but applied after the min-ratio they relax the LP constraint geometry relative to per-amino-acid application. Our feasible set is no smaller than the published one, so our optimised feed densities are equal to or more optimistic than the published scenario outputs wherever the constraint binds.
- Largest recorded deviations. eDIAAS-only G4 achieved_nrf92 absolute difference 47.5 and feed_density absolute difference 0.475; eDIAAS-only G5 achieved_nrf92 18.3; NRF92-only G5 achieved_ediaas 0.831; joint G3 feed_density 0.414. All 38 cells with their fields and magnitudes are listed in `reports/first_pass_validation_report.md`.
- All targets, all G1-G2 scenario outputs and all unconstrained cells reproduce exactly. The limitation is confined to the scenario-layer LP outputs in the binding regimes G3-G5.

## Outputs

Deterministic pipeline

- `item_accounts.csv`
- `raw_reference_inputs.csv`
- `aggregate_reference_inputs.csv`
- `endpoint_group_summary.csv`
- `fixed_targets.csv`
- `fixed_target_group_summary.csv`
- `historical_summary.csv`
- `expansion_accounts.csv`
- `input_validation.json`
- `table_validation.json`
- `first_pass_validation_report.md`
- `expansion_baseline.json`
- `environment_manifest.json`

Statistical pipeline

- `outputs/statistical_results.csv` with all 121 outcome rows and tie-variant ranges
- `reports/stats_validation.json` and `.csv` (1203 checks: 856 PASS, 258 PASS_MC, 75 PASS_TIE, 14 PASS_RAW_CONVENTION)
- `reports/dunn_validation.json` and `.csv` (1536 checks: 1391 PASS, 145 PASS_TIE)
- `reports/omnibus_q_validation.json` and `.csv` (313 checks: 312 PASS, 1 DOCUMENTED_NOT_REPRODUCIBLE)
- `reports/input_validation.json` (38 structural checks, 0 failures)

## Reproducibility boundary

The workbook files are static-value files. This package therefore reconstructs values from Data 1-6 rather than copying formulas or result cells. Missing and unavailable records remain unavailable and are never recoded as zero. Aggregate recovery ratios sum outputs and inputs before division and never average component recovery percentages. Stage weights are gains relative to reference harvest mass and are not renormalized to hide evidence gaps. Recovery ratios convert edible outputs to input-consistent units before division by the edible-product fraction, with amino-acid and most mineral outputs in mg converted to g, vitamins A, B12, folate and selenium in ug converted to mg, and vitamin D kept in ug on both sides.

## Version anchors

The deterministic validation checks these manuscript anchors among others.

- Production-weighted ecological TL 2.7628409239 and 2.8817037748
- Equal-item EPA+DHA recovery means 0.5992008926 and 0.2203491448
- Nominal whole-fish increment 13,198,805.622 t
- Reference edible increment 6,722,890.3038512 t
- All-eight required versus nominal multipliers 2.5604285627, 2.3429332538 and 1.2185454336 for G1, G2 and G4

## Licence

MIT, see `LICENSE`. The release route is a GitHub repository linked to Zenodo for a citable DOI (10.5281/zenodo.24734458). The repository URL, the Zenodo DOI and the tagged release are recorded in `manifests/release_manifest_template.json`.
