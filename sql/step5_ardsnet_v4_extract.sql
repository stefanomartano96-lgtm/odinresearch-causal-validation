CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.ards_panel_v4`
CLUSTER BY stay_id AS

WITH

cohort AS (
  SELECT
    v3.stay_id,
    v3.subject_id,
    v3.hadm_id,
    v3.first_invasive_start AS t0,
    v3.x_male,
    v3.x_age,
    v3.x_race,
    v3.x_sofa_d1     AS baseline_sofa_d1,
    v3.x_charlson    AS baseline_charlson,
    v3.x_chf, v3.x_copd, v3.x_diabetes, v3.x_ckd, v3.x_cancer,
    v3.x_liver_severe,
    v3.x_sepsis3,
    v3.x_admit_year,
    v3.x_pbw_kg      AS pbw_kg,
    v3.y_dead_28d    AS v3_dead_28d
  FROM `mimic-research-494219.mimic_dsi_traj.ards_analysis_dataset_v3` v3
  WHERE v3.x_pbw_kg IS NOT NULL
    AND v3.x_severity_class IN ('moderate', 'severe')
),

death_resolved AS (
  SELECT
    c.stay_id,
    c.subject_id,
    c.t0,
    p.dod AS dod_hosp,
    a.deathtime AS deathtime_adm,
    icu.outtime AS icu_outtime,
    CASE
      WHEN UPPER(COALESCE(a.discharge_location, '')) = 'DIED' THEN 1
      WHEN a.hospital_expire_flag = 1 THEN 1
      ELSE 0
    END AS died_in_hosp_flag,
    a.dischtime AS hosp_dischtime,
    COALESCE(
      CAST(p.dod AS DATETIME),
      a.deathtime,
      CASE WHEN a.hospital_expire_flag = 1 THEN a.dischtime END
    ) AS death_time_best,
    CASE
      WHEN p.dod IS NOT NULL                       THEN 'dod_hosp'
      WHEN a.deathtime IS NOT NULL                 THEN 'deathtime_adm'
      WHEN a.hospital_expire_flag = 1              THEN 'icu_died_flag'
      ELSE 'unascertained'
    END AS ascertainment_source
  FROM cohort c
  JOIN `physionet-data.mimiciv_3_1_hosp.patients`   p   USING (subject_id)
  JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a   USING (hadm_id)
  JOIN `physionet-data.mimiciv_3_1_icu.icustays`    icu USING (stay_id)
),

death_for_panel AS (
  SELECT
    stay_id,
    subject_id,
    t0,
    death_time_best,
    ascertainment_source,
    hosp_dischtime,
    DATETIME_ADD(t0, INTERVAL 28 DAY) AS t_d28,
    CASE
      WHEN death_time_best IS NOT NULL
       AND death_time_best <  DATETIME_ADD(t0, INTERVAL 28 DAY)
       AND death_time_best >= t0
      THEN 1 ELSE 0
    END AS dies_within_28d,
    -- outcome_unascertained kept as INFORMATIONAL flag only.
    -- In MIMIC-IV with Massachusetts state registry linkage, DOD=NULL is
    -- the standard convention for "subject alive at the end of follow-up".
    -- We do NOT use this flag to truncate panels or mark dropout.
    CASE
      WHEN ascertainment_source = 'unascertained'
       AND hosp_dischtime IS NOT NULL
       AND hosp_dischtime <  DATETIME_ADD(t0, INTERVAL 28 DAY)
      THEN 1 ELSE 0
    END AS outcome_unascertained_flag
  FROM death_resolved
),

bin_frame AS (
  SELECT
    dp.stay_id,
    dp.subject_id,
    dp.t0,
    k,
    DATETIME_ADD(dp.t0, INTERVAL k * 12 HOUR)        AS bin_start,
    DATETIME_ADD(dp.t0, INTERVAL (k + 1) * 12 HOUR)  AS bin_end,
    dp.death_time_best, dp.dies_within_28d, dp.ascertainment_source,
    dp.hosp_dischtime, dp.outcome_unascertained_flag, dp.t_d28
  FROM death_for_panel dp,
       UNNEST(GENERATE_ARRAY(0, 55)) AS k
),

bin_frame_trimmed AS (
  SELECT *,
    CASE WHEN dies_within_28d = 1
      THEN CAST(FLOOR(DATETIME_DIFF(death_time_best, t0, HOUR) / 12) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel AS (
  SELECT * FROM bin_frame_trimmed
  WHERE
    -- Keep rows up to AND INCLUDING the death bin (event=1 lives there).
    -- For survivors at d28, keep all 56 bins (post-discharge bins will have
    -- NULL covariates, which is fine -- they don't contribute to weight
    -- denominator and outcome is already known to be 0).
    (death_bin_idx IS NULL OR k <= death_bin_idx)
),

vent_long AS (
  SELECT
    ce.stay_id,
    ce.charttime,
    CASE WHEN ce.itemid IN (224685) THEN ce.valuenum END AS tv_obs,
    CASE WHEN ce.itemid IN (224684) THEN ce.valuenum END AS tv_set,
    CASE WHEN ce.itemid = 220339 THEN ce.valuenum END AS peep,
    CASE WHEN ce.itemid = 223835 THEN ce.valuenum END AS fio2_pct
  FROM `physionet-data.mimiciv_3_1_icu.chartevents` ce
  JOIN cohort c USING (stay_id)
  WHERE ce.itemid IN (224685, 224684, 220339, 223835)
    AND ce.charttime >= c.t0
    AND ce.charttime <  DATETIME_ADD(c.t0, INTERVAL 28 DAY)
    AND ce.valuenum IS NOT NULL
    AND (
      (ce.itemid IN (224684, 224685) AND ce.valuenum BETWEEN 50 AND 2000)
   OR (ce.itemid = 220339           AND ce.valuenum BETWEEN 0  AND 30)
   OR (ce.itemid = 223835           AND ce.valuenum BETWEEN 21 AND 100)
    )
),

vent_per_bin AS (
  SELECT
    bp.stay_id,
    bp.k,
    APPROX_QUANTILES(COALESCE(vl.tv_obs, vl.tv_set), 100)[OFFSET(50)] AS tv_median_ml,
    APPROX_QUANTILES(vl.peep,     100)[OFFSET(50)] AS peep_median,
    APPROX_QUANTILES(vl.fio2_pct, 100)[OFFSET(50)] AS fio2_median_pct,
    COUNTIF(COALESCE(vl.tv_obs, vl.tv_set) IS NOT NULL) AS n_tv_readings
  FROM bin_panel bp
  LEFT JOIN vent_long vl
    ON vl.stay_id = bp.stay_id
   AND vl.charttime >= bp.bin_start
   AND vl.charttime <  bp.bin_end
  GROUP BY bp.stay_id, bp.k
),

-- bg_per_bin: from arterial blood gas we take po2 and the gas-side fio2 if
-- charted (sparse, only 12%) plus pH and PaCO2. The P/F ratio itself is NOT
-- computed here -- we compute it in panel_unlagged using the ventilator-side
-- fio2 (chartevents 223835), which is charted ~continuously and present in
-- the vast majority of bins. This fixes the previous pct_with_pf = 8% bug.
bg_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MIN(bg.po2)                                            AS po2_min,
    MIN(CASE WHEN bg.fio2 > 0 THEN bg.fio2 END)            AS fio2_gas_min_pct,
    AVG(bg.ph)                                             AS ph_mean,
    AVG(bg.pco2)                                           AS paco2_mean
  FROM bin_panel bp
  LEFT JOIN `physionet-data.mimiciv_3_1_derived.bg` bg
    ON bg.subject_id = bp.subject_id
   AND bg.charttime >= bp.bin_start
   AND bg.charttime <  bp.bin_end
   AND bg.specimen = 'ART.'
   AND bg.po2  IS NOT NULL AND bg.po2  >= 50
  GROUP BY bp.stay_id, bp.k
),

labs_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(CASE WHEN le.itemid = 50813 THEN le.valuenum END) AS lactate_max,
    MAX(CASE WHEN le.itemid = 50912 THEN le.valuenum END) AS creat_max,
    MIN(CASE WHEN le.itemid = 51265 THEN le.valuenum END) AS plt_min,
    MAX(CASE WHEN le.itemid = 50885 THEN le.valuenum END) AS bili_max
  FROM bin_panel bp
  LEFT JOIN `physionet-data.mimiciv_3_1_hosp.labevents` le
    ON le.subject_id = bp.subject_id
   AND le.charttime >= bp.bin_start
   AND le.charttime <  bp.bin_end
   AND le.itemid IN (50813, 50912, 51265, 50885)
   AND le.valuenum IS NOT NULL
  GROUP BY bp.stay_id, bp.k
),

vaso_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(CASE WHEN va.norepinephrine_equivalent_dose > 0 THEN 1 ELSE 0 END) AS vasopressor_active,
    MAX(va.norepinephrine_equivalent_dose) AS norepi_equiv_max
  FROM bin_panel bp
  LEFT JOIN `physionet-data.mimiciv_3_1_derived.norepinephrine_equivalent_dose` va
    ON va.stay_id = bp.stay_id
   AND va.starttime <  bp.bin_end
   AND va.endtime   >= bp.bin_start
  GROUP BY bp.stay_id, bp.k
),

aki_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(k_aki.aki_stage) AS aki_stage_max
  FROM bin_panel bp
  LEFT JOIN `physionet-data.mimiciv_3_1_derived.kdigo_stages` k_aki
    ON k_aki.stay_id = bp.stay_id
   AND k_aki.charttime >= bp.bin_start
   AND k_aki.charttime <  bp.bin_end
  GROUP BY bp.stay_id, bp.k
),

panel_unlagged AS (
  SELECT
    bp.stay_id, bp.subject_id, bp.t0,
    bp.k                                  AS bin_index,
    bp.bin_start, bp.bin_end,
    c.x_male, c.x_age, c.x_race,
    c.baseline_sofa_d1, c.baseline_charlson,
    c.x_chf, c.x_copd, c.x_diabetes, c.x_ckd, c.x_cancer, c.x_liver_severe,
    c.x_sepsis3, c.x_admit_year, c.pbw_kg,
    v.tv_median_ml,
    SAFE_DIVIDE(v.tv_median_ml, c.pbw_kg) AS median_tv_pbw,
    v.peep_median, v.fio2_median_pct,
    v.n_tv_readings,
    -- P/F: po2 from arterial gas / fio2 from ventilator settings (preferred);
    -- fall back to fio2 from gas record when ventilator fio2 is missing in bin.
    SAFE_DIVIDE(
      bg.po2_min,
      SAFE_DIVIDE(COALESCE(v.fio2_median_pct, bg.fio2_gas_min_pct), 100)
    ) AS pf_min,
    bg.po2_min, bg.ph_mean, bg.paco2_mean,
    l.lactate_max, l.creat_max, l.plt_min, l.bili_max,
    COALESCE(va.vasopressor_active, 0)  AS vasopressor_active,
    va.norepi_equiv_max,
    COALESCE(aki.aki_stage_max, 0)      AS aki_stage,
    CASE
      WHEN bp.dies_within_28d = 1
       AND bp.k = bp.death_bin_idx THEN 1
      ELSE 0
    END AS event,
    -- dropout = 0 always in primary (DOD-null = alive convention).
    -- The unascertained flag remains in the panel for sensitivity S5/S6
    -- (informational only, NOT used to truncate or trigger censoring weights
    -- in the primary analysis).
    0 AS dropout,
    bp.outcome_unascertained_flag,
    bp.ascertainment_source
  FROM bin_panel bp
  JOIN cohort c USING (stay_id)
  LEFT JOIN vent_per_bin  v   USING (stay_id, k)
  LEFT JOIN bg_per_bin    bg  USING (stay_id, k)
  LEFT JOIN labs_per_bin  l   USING (stay_id, k)
  LEFT JOIN vaso_per_bin  va  USING (stay_id, k)
  LEFT JOIN aki_per_bin   aki USING (stay_id, k)
),

panel_with_treatment AS (
  SELECT
    *,
    CASE
      WHEN median_tv_pbw IS NULL                THEN NULL
      WHEN median_tv_pbw <= 6.5                 THEN 1
      WHEN median_tv_pbw >= 8.0                 THEN 0
      ELSE NULL
    END AS A_primary,
    CASE WHEN median_tv_pbw > 6.5 AND median_tv_pbw < 8.0 THEN 1 ELSE 0 END
      AS in_grey_primary,
    CASE
      WHEN median_tv_pbw IS NULL THEN NULL
      WHEN median_tv_pbw <= 6.5  THEN 1
      ELSE 0
    END AS A_s2a_grey_as_control,
    CASE
      WHEN median_tv_pbw IS NULL                 THEN NULL
      WHEN median_tv_pbw <= 6.5                  THEN 1
      WHEN median_tv_pbw >= 10.0                 THEN 0
      ELSE NULL
    END AS A_s2b_extreme,
    CASE WHEN median_tv_pbw > 6.5 AND median_tv_pbw < 10.0 THEN 1 ELSE 0 END
      AS in_grey_s2b
  FROM panel_unlagged
),

panel_with_lags AS (
  SELECT
    p.*,
    LAG(A_primary)          OVER w AS A_lag1,
    LAG(median_tv_pbw)      OVER w AS median_tv_pbw_lag1,
    LAG(pf_min)             OVER w AS pf_min_lag1,
    LAG(peep_median)        OVER w AS peep_lag1,
    LAG(fio2_median_pct)    OVER w AS fio2_lag1,
    LAG(vasopressor_active) OVER w AS vasopressor_lag1,
    LAG(lactate_max)        OVER w AS lactate_lag1
  FROM panel_with_treatment p
  WINDOW w AS (PARTITION BY stay_id ORDER BY bin_index)
)

SELECT
  stay_id, subject_id, t0,
  bin_index, bin_start, bin_end,
  A_primary, in_grey_primary,
  A_s2a_grey_as_control,
  A_s2b_extreme, in_grey_s2b,
  median_tv_pbw, tv_median_ml, n_tv_readings,
  pf_min, po2_min, peep_median, fio2_median_pct,
  ph_mean, paco2_mean,
  lactate_max, creat_max, plt_min, bili_max,
  vasopressor_active, norepi_equiv_max,
  aki_stage,
  A_lag1, median_tv_pbw_lag1, pf_min_lag1, peep_lag1, fio2_lag1,
  vasopressor_lag1, lactate_lag1,
  x_male, x_age, x_race,
  baseline_sofa_d1, baseline_charlson,
  x_chf, x_copd, x_diabetes, x_ckd, x_cancer, x_liver_severe,
  x_sepsis3, x_admit_year, pbw_kg,
  event,
  dropout,
  outcome_unascertained_flag,
  ascertainment_source
FROM panel_with_lags
