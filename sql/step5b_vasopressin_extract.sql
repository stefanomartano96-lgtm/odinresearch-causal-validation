-- =============================================================================
-- Step 5b VASST -- Vasopressin add-on in septic shock, longitudinal panel
-- =============================================================================
-- Output: one row per (stay, 6h bin) from t0 = first norepi start to
-- min(death, t0+28d). Engine consumer:
-- odinresearch.estimators.cox_msm.fit_cox_msm(outcome_model="cox_survival").
--
-- Pre-registered spec: bart_validation/plans/step5b_vasopressin_target_trial.md
--
-- Cohort: adult ICU with sepsis-3 + persistent norepi (>=4h in first 24h).
-- Treatment per bin: vasopressin active (rate > 0) = A=1; norepi-only = A=0.
-- Time grain: 6 hours primary (sensitivity S1 uses 12h, change BIN_HOURS).
-- =============================================================================

CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.vasopressin_panel_v1`
CLUSTER BY stay_id AS

WITH

-- ---------------------------------------------------------------------------
-- 1. Norepinephrine infusion intervals (item 221906 = Norepi / Levophed)
-- ---------------------------------------------------------------------------
norepi_intervals AS (
  SELECT
    stay_id,
    subject_id,
    starttime,
    endtime,
    rate,           -- mcg/kg/min typical
    rateuom
  FROM `physionet-data.mimiciv_3_1_icu.inputevents`
  WHERE itemid = 221906
    AND rate IS NOT NULL AND rate > 0
    AND endtime > starttime
),

-- t0 per stay = first norepi start
norepi_t0 AS (
  SELECT stay_id, subject_id, MIN(starttime) AS t0
  FROM norepi_intervals
  GROUP BY stay_id, subject_id
),

-- Persistent shock filter: total norepi duration in first 24h of t0 >= 4h
norepi_first_24h AS (
  SELECT
    ni.stay_id,
    SUM(
      DATETIME_DIFF(
        LEAST(ni.endtime, DATETIME_ADD(t0.t0, INTERVAL 24 HOUR)),
        GREATEST(ni.starttime, t0.t0),
        MINUTE
      ) / 60.0
    ) AS norepi_hours_in_first_24h
  FROM norepi_intervals ni
  JOIN norepi_t0 t0 USING (stay_id)
  WHERE ni.endtime   > t0.t0
    AND ni.starttime < DATETIME_ADD(t0.t0, INTERVAL 24 HOUR)
  GROUP BY ni.stay_id
),

-- ---------------------------------------------------------------------------
-- 2. Cohort assembly with baseline covariates
-- ---------------------------------------------------------------------------
cohort_raw AS (
  SELECT
    t0.stay_id,
    t0.subject_id,
    icu.hadm_id,
    t0.t0,
    icu.intime AS icu_intime,
    icu.outtime AS icu_outtime,
    n24.norepi_hours_in_first_24h,
    p.gender,
    p.anchor_age,
    p.anchor_year,
    a.deathtime AS deathtime_adm,
    a.hospital_expire_flag,
    a.dischtime AS hosp_dischtime,
    a.race,
    a.admittime AS hosp_admittime,
    CAST(p.dod AS DATETIME) AS dod_hosp,
    -- Filters that depend on icu_intime: norepi start within 48h of ICU admit
    DATETIME_DIFF(t0.t0, icu.intime, HOUR) AS hours_from_icu_admit_to_t0
  FROM norepi_t0 t0
  JOIN `physionet-data.mimiciv_3_1_icu.icustays`    icu ON icu.stay_id = t0.stay_id
  JOIN `physionet-data.mimiciv_3_1_hosp.patients`   p   ON p.subject_id = t0.subject_id
  JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a   ON a.hadm_id = icu.hadm_id
  LEFT JOIN norepi_first_24h n24 ON n24.stay_id = t0.stay_id
),

-- Sepsis-3 derived flag per (subject, stay)
sepsis_flag AS (
  SELECT
    stay_id,
    1 AS x_sepsis3
  FROM `physionet-data.mimiciv_3_1_derived.sepsis3`
  WHERE sepsis3 IS TRUE
),

-- Charlson comorbidity per hadm
charlson_idx AS (
  SELECT
    hadm_id,
    charlson_comorbidity_index AS x_charlson,
    congestive_heart_failure   AS x_chf,
    chronic_pulmonary_disease  AS x_copd,
    diabetes_without_cc + diabetes_with_cc AS x_diabetes_any,
    renal_disease              AS x_ckd,
    malignant_cancer + metastatic_solid_tumor AS x_cancer_any,
    severe_liver_disease       AS x_liver_severe
  FROM `physionet-data.mimiciv_3_1_derived.charlson`
),

-- SOFA day-1 (first 24h)
sofa_d1 AS (
  SELECT
    stay_id,
    MIN(sofa_24hours) AS sofa_min_d1,
    MAX(sofa_24hours) AS sofa_max_d1
  FROM `physionet-data.mimiciv_3_1_derived.sofa`
  WHERE hr <= 24
  GROUP BY stay_id
),

cohort AS (
  SELECT
    c.stay_id,
    c.subject_id,
    c.hadm_id,
    c.t0,
    c.deathtime_adm,
    c.hospital_expire_flag,
    c.hosp_dischtime,
    c.dod_hosp,
    CASE WHEN c.gender = 'M' THEN 1 ELSE 0 END AS x_male,
    DATE_DIFF(DATE(c.hosp_admittime), DATE(DATETIME(c.anchor_year, 1, 1, 0, 0, 0)), DAY) / 365.25 + c.anchor_age
      AS x_age,
    c.race AS x_race,
    EXTRACT(YEAR FROM c.hosp_admittime) AS x_admit_year,
    COALESCE(s.x_sepsis3, 0)         AS x_sepsis3,
    COALESCE(ch.x_charlson, 0)       AS x_charlson,
    COALESCE(ch.x_chf, 0)            AS x_chf,
    COALESCE(ch.x_copd, 0)           AS x_copd,
    LEAST(COALESCE(ch.x_diabetes_any, 0), 1) AS x_diabetes,
    COALESCE(ch.x_ckd, 0)            AS x_ckd,
    LEAST(COALESCE(ch.x_cancer_any, 0), 1)   AS x_cancer,
    COALESCE(ch.x_liver_severe, 0)   AS x_liver_severe,
    COALESCE(sd.sofa_max_d1, 0)      AS baseline_sofa_d1
  FROM cohort_raw c
  LEFT JOIN sepsis_flag s   USING (stay_id)
  LEFT JOIN charlson_idx ch ON ch.hadm_id = c.hadm_id
  LEFT JOIN sofa_d1     sd  USING (stay_id)
  WHERE c.norepi_hours_in_first_24h >= 4.0     -- persistent shock
    AND c.hours_from_icu_admit_to_t0 BETWEEN -1 AND 48  -- norepi within 48h of ICU admit
    AND COALESCE(s.x_sepsis3, 0) = 1            -- sepsis-3 filter (strict)
),

-- ---------------------------------------------------------------------------
-- 3. Death ascertainment (same hierarchy as v4)
-- ---------------------------------------------------------------------------
death_for_panel AS (
  SELECT
    stay_id,
    subject_id,
    t0,
    COALESCE(
      dod_hosp,
      deathtime_adm,
      CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
    ) AS death_time_best,
    CASE
      WHEN COALESCE(
             dod_hosp, deathtime_adm,
             CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
           ) IS NOT NULL
       AND COALESCE(
             dod_hosp, deathtime_adm,
             CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
           ) >= t0
       AND COALESCE(
             dod_hosp, deathtime_adm,
             CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
           ) < DATETIME_ADD(t0, INTERVAL 28 DAY)
      THEN 1 ELSE 0
    END AS dies_within_28d,
    -- Drop early deaths (< 6h after t0) -- uninformative for time-varying
    CASE
      WHEN COALESCE(
             dod_hosp, deathtime_adm,
             CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
           ) IS NOT NULL
       AND DATETIME_DIFF(
             COALESCE(
               dod_hosp, deathtime_adm,
               CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
             ), t0, HOUR) < 6
      THEN 1 ELSE 0
    END AS too_early
  FROM cohort
),

cohort_filtered AS (
  SELECT *
  FROM cohort
  WHERE stay_id IN (SELECT stay_id FROM death_for_panel WHERE too_early = 0)
),

-- ---------------------------------------------------------------------------
-- 4. Bin frame -- 6h bins, max 112 bins (28 days)
-- ---------------------------------------------------------------------------
bin_frame AS (
  SELECT
    dp.stay_id,
    dp.subject_id,
    dp.t0,
    k,
    DATETIME_ADD(dp.t0, INTERVAL k * 6 HOUR)       AS bin_start,
    DATETIME_ADD(dp.t0, INTERVAL (k + 1) * 6 HOUR) AS bin_end,
    dp.death_time_best, dp.dies_within_28d
  FROM death_for_panel dp
  JOIN cohort_filtered cf USING (stay_id)
  CROSS JOIN UNNEST(GENERATE_ARRAY(0, 111)) AS k
),

bin_panel AS (
  SELECT *,
    CASE WHEN dies_within_28d = 1
      THEN CAST(FLOOR(DATETIME_DIFF(death_time_best, t0, HOUR) / 6) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel_trimmed AS (
  SELECT * FROM bin_panel
  WHERE (death_bin_idx IS NULL OR k <= death_bin_idx)
),

-- ---------------------------------------------------------------------------
-- 5. Vasopressin active per bin (treatment)
-- ---------------------------------------------------------------------------
-- itemid 222315 = Vasopressin in inputevents
vaso_intervals AS (
  SELECT stay_id, starttime, endtime, rate
  FROM `physionet-data.mimiciv_3_1_icu.inputevents`
  WHERE itemid = 222315
    AND rate IS NOT NULL AND rate > 0
    AND endtime > starttime
),

vaso_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(CASE WHEN vi.starttime < bp.bin_end AND vi.endtime > bp.bin_start
             THEN 1 ELSE 0 END) AS vasopressin_active
  FROM bin_panel_trimmed bp
  LEFT JOIN vaso_intervals vi ON vi.stay_id = bp.stay_id
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 6. Norepi dose per bin (max rate during bin overlap)
-- ---------------------------------------------------------------------------
norepi_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(CASE WHEN ni.starttime < bp.bin_end AND ni.endtime > bp.bin_start
             THEN ni.rate ELSE NULL END) AS norepi_dose_max,
    MAX(CASE WHEN ni.starttime < bp.bin_end AND ni.endtime > bp.bin_start
             THEN 1 ELSE 0 END) AS norepi_active
  FROM bin_panel_trimmed bp
  LEFT JOIN norepi_intervals ni ON ni.stay_id = bp.stay_id
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 7. Lactate per bin (labevents 50813)
-- ---------------------------------------------------------------------------
lactate_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MAX(le.valuenum) AS lactate_max
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_hosp.labevents` le
    ON le.subject_id = bp.subject_id
   AND le.charttime >= bp.bin_start
   AND le.charttime <  bp.bin_end
   AND le.itemid = 50813
   AND le.valuenum IS NOT NULL
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 8. MAP per bin from chartevents
--    itemid 220052 = Arterial BP mean (preferred)
--    itemid 220181 = NBP mean (fallback)
--    itemid 225312 = ART BP mean (alternative)
-- ---------------------------------------------------------------------------
map_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MIN(CASE WHEN ce.itemid IN (220052, 225312) AND ce.valuenum BETWEEN 20 AND 200
             THEN ce.valuenum END) AS map_art_min,
    MIN(CASE WHEN ce.itemid = 220181 AND ce.valuenum BETWEEN 20 AND 200
             THEN ce.valuenum END) AS map_nbp_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_icu.chartevents` ce
    ON ce.stay_id = bp.stay_id
   AND ce.charttime >= bp.bin_start
   AND ce.charttime <  bp.bin_end
   AND ce.itemid IN (220052, 220181, 225312)
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 9. pH per bin from arterial blood gas
-- ---------------------------------------------------------------------------
ph_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MIN(bg.ph) AS ph_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_derived.bg` bg
    ON bg.subject_id = bp.subject_id
   AND bg.charttime >= bp.bin_start
   AND bg.charttime <  bp.bin_end
   AND bg.specimen = 'ART.'
   AND bg.ph IS NOT NULL AND bg.ph BETWEEN 6.5 AND 8.0
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 10. Panel assembly + lag features
-- ---------------------------------------------------------------------------
panel_unlagged AS (
  SELECT
    bp.stay_id, bp.subject_id, bp.t0,
    bp.k AS bin_index,
    bp.bin_start, bp.bin_end,
    -- baseline
    c.x_male, c.x_age, c.x_race,
    c.baseline_sofa_d1, c.x_charlson,
    c.x_chf, c.x_copd, c.x_diabetes, c.x_ckd, c.x_cancer, c.x_liver_severe,
    c.x_sepsis3, c.x_admit_year,
    -- treatment + current confounders
    COALESCE(vp.vasopressin_active, 0) AS A_primary,
    np.norepi_dose_max,
    COALESCE(np.norepi_active, 0)      AS norepi_active,
    l.lactate_max,
    COALESCE(m.map_art_min, m.map_nbp_min) AS map_min,
    ph.ph_min,
    -- outcome
    CASE WHEN bp.dies_within_28d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort_filtered c USING (stay_id)
  LEFT JOIN vaso_per_bin    vp USING (stay_id, k)
  LEFT JOIN norepi_per_bin  np USING (stay_id, k)
  LEFT JOIN lactate_per_bin l  USING (stay_id, k)
  LEFT JOIN map_per_bin     m  USING (stay_id, k)
  LEFT JOIN ph_per_bin      ph USING (stay_id, k)
),

panel_with_lags AS (
  SELECT p.*,
    LAG(A_primary)        OVER w AS A_lag1,
    LAG(norepi_dose_max)  OVER w AS norepi_dose_lag1,
    LAG(lactate_max)      OVER w AS lactate_lag1,
    LAG(map_min)          OVER w AS map_lag1
  FROM panel_unlagged p
  WINDOW w AS (PARTITION BY stay_id ORDER BY bin_index)
)

SELECT
  stay_id, subject_id, t0,
  bin_index, bin_start, bin_end,
  A_primary,
  norepi_dose_max, norepi_active,
  lactate_max, map_min, ph_min,
  A_lag1, norepi_dose_lag1, lactate_lag1, map_lag1,
  x_male, x_age, x_race,
  baseline_sofa_d1, x_charlson,
  x_chf, x_copd, x_diabetes, x_ckd, x_cancer, x_liver_severe,
  x_sepsis3, x_admit_year,
  event, dropout
FROM panel_with_lags
