# NHANES weighted-sensitivity v1

**Freeze base:** `NHANES_static_validation_v1.md` (2026-05-19).
**Run:** `scripts/nhanes_weighted_sensitivity_v1.R`.
**Endpoint:** point-estimate weighted ATE sensitivity. Weighted posterior CIs are NOT computed in this run (per-subject posterior CATE draws are not stored in v1 CSVs).

## Method

Primary analyses were unweighted because the validation objective was estimator benchmarking under fixed analytic cohorts rather than US population inference. As a sensitivity analysis, we reweighted posterior mean subject-level CATEs using NHANES MEC examination weights (`WTMEC2YR`, divided by the number of pooled cycles when applicable) and recomputed weighted ATE point estimates. Because posterior CATE draws were not stored in the v1 per-subject CSVs, weighted posterior intervals were not computed in this sensitivity.

Subjects with missing or zero `WTMEC2YR` (i.e. not MEC-examined) are dropped from the weighted ATE; the unweighted ATE is computed on all per-subject rows. `n_dropped_weight_missing` and `pct_dropped` are reported for every benchmark.

Conservative classification rule for `category_weighted` and the `destabilized` flag:

- **`expected = protective`** — `destabilized = TRUE` only if the sign of the weighted ATE flips to positive. For benchmarks where `cat_v1 = overshoot`, a weighted ATE that lands inside the literature range is labelled `attenuated_to_compatible` with `destabilized = FALSE`.
- **`expected = null`** — `destabilized = TRUE` only if `abs(ate_weighted) > 2 pp` (engine now fabricates a non-null signal).
- **`expected = failure_expected`** — `destabilized = TRUE` only if the weighted ATE crosses into the literature-compatible protective range.

## Results

| Benchmark | Endpoint | Cycles | n (orig / w / dropped) | ATE unw (pp) | ATE w (pp) | Δ (pp) | cat v1 | cat weighted | destabilized |
|---|---|---|---|---|---|---|---|---|---|
| smoking_cessation | cate_pp | EFGH | 7,532 / 7,282 / 250 (3.32%) | -3.20 | -3.93 | -0.73 | strong_pass | preserved | no |
| acei_htn | cate_pp | EFGH | 7,512 / 7,253 / 259 (3.45%) | -1.49 | -1.34 | +0.15 | strong_pass | preserved | no |
| aspirin_primary | cate_pp | EFGH | 6,679 / 6,492 / 187 (2.80%) | +0.36 | +0.36 | -0.00 | strong_pass_null | preserved_null | no |
| statin_v1_H | cate_pp | H | 1,381 / 1,339 / 42 (3.04%) | -3.51 | -4.61 | -1.10 | compatible | preserved | no |
| statin_v2_all_cause | cate_all_pp | EFGH | 5,220 / 5,044 / 176 (3.37%) | -1.32 | -1.58 | -0.26 | compatible | preserved | no |
| statin_v2_cv_specific | cate_cv_pp | EFGH | 5,220 / 5,044 / 176 (3.37%) | +0.46 | -0.08 | -0.53 | compatible | preserved | no |
| htn_antihypertensive | cate_pp | EFGH | 6,865 / 6,624 / 241 (3.51%) | -3.21 | -3.13 | +0.08 | compatible | preserved | no |
| acei_ckd | cate_pp | EFGH | 1,298 / 1,298 / 0 (0.00%) | -7.30 | -7.97 | -0.67 | overshoot | preserved | no |
| metformin_t2dm | cate_pp | EFGH | 2,734 / 2,650 / 84 (3.07%) | -8.77 | -8.75 | +0.03 | overshoot | preserved | no |
| statin_ckd | cate_pp | EFGH | 880 / 880 / 0 (0.00%) | -4.05 | -4.59 | -0.54 | underpowered | preserved | no |
| bb_post_mi | cate_pp | EFGH | 938 / 903 / 35 (3.73%) | +0.89 | +0.38 | -0.51 | structural_fail | preserved_failure | no |
| mra_hf | cate_pp | EFGH | 731 / 698 / 33 (4.51%) | +8.79 | +9.38 | +0.59 | structural_fail | preserved_failure | no |

## Notes

All benchmarks: weighted ATE preserves the v1 behavioral category; no benchmark is destabilized; no benchmark has `abs(delta) >= 2 pp`.

## Source artifacts

- Per-subject CSVs: see freeze `NHANES_static_validation_v1.md` §6.
- DEMO weights (`WTMEC2YR`): `bart_validation/data/nhanes/DEMO_{E,F,G,H}_raw.rds`.
- TSV with full numerics: `results/NHANES_weighted_sensitivity_v1.tsv`.

