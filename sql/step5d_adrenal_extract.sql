-- =============================================================================
-- Step 5d ADRENAL -- Hydrocortisone in refractory septic shock
-- =============================================================================
-- Cohort: same septic shock + persistent norepi as VASST.
-- Treatment time-varying: hydrocortisone IV (itemid 221347) active per bin.
-- Time grain: 12h bins.
-- Follow-up: 90 days (180 bins of 12h, matches ADRENAL primary endpoint).
-- Outcome: 90d all-cause mortality, DOD-first hierarchy.
-- =============================================================================

CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.adrenal_panel_v1`
CLUSTER BY stay_id AS

WITH

-- ---------------------------------------------------------------------------
-- 1. Norepinephrine intervals (cohort anchor)
-- ---------------------------------------------------------------------------
norepi_intervals AS (
  SELECT stay_id, subject_id, starttime, endtime, rate
  FROM `physionet-data.mimiciv_3_1_icu.inputevents`
  WHERE itemid = 221906
    AND rate IS NOT NULL AND rate > 0
    AND endtime > starttime
),

norepi_t0 AS (
  SELECT stay_id, subject_id, MIN(starttime) AS t0
  FROM norepi_intervals
  GROUP BY stay_id, subject_id
),

norepi_first_24h AS (
  SELECT
    ni.stay_id,
    SUM(DATETIME_DIFF(
        LEAST(ni.endtime, DATETIME_ADD(t.t0, INTERVAL 24 HOUR)),
        GREATEST(ni.starttime, t.t0), MINUTE) / 60.0) AS norepi_hours_in_first_24h
  FROM norepi_intervals ni
  JOIN norepi_t0 t USING (stay_id)
  WHERE ni.endtime > t.t0 AND ni.starttime < DATETIME_ADD(t.t0, INTERVAL 24 HOUR)
  GROUP BY ni.stay_id
),

-- ---------------------------------------------------------------------------
-- 2. Cohort + baseline (same as VASST)
-- ---------------------------------------------------------------------------
cohort_raw AS (
  SELECT
    t0.stay_id, t0.subject_id, icu.hadm_id, t0.t0,
    icu.intime AS icu_intime,
    n24.norepi_hours_in_first_24h,
    p.gender, p.anchor_age, p.anchor_year,
    a.deathtime AS deathtime_adm,
    a.hospital_expire_flag, a.dischtime AS hosp_dischtime,
    a.race, a.admittime AS hosp_admittime,
    CAST(p.dod AS DATETIME) AS dod_hosp,
    DATETIME_DIFF(t0.t0, icu.intime, HOUR) AS hours_from_icu_admit_to_t0
  FROM norepi_t0 t0
  JOIN `physionet-data.mimiciv_3_1_icu.icustays`    icu ON icu.stay_id = t0.stay_id
  JOIN `physionet-data.mimiciv_3_1_hosp.patients`   p   ON p.subject_id = t0.subject_id
  JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a   ON a.hadm_id = icu.hadm_id
  LEFT JOIN norepi_first_24h n24 ON n24.stay_id = t0.stay_id
),

sepsis_flag AS (
  SELECT stay_id, 1 AS x_sepsis3
  FROM `physionet-data.mimiciv_3_1_derived.sepsis3`
  WHERE sepsis3 IS TRUE
),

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

sofa_d1 AS (
  SELECT stay_id, MAX(sofa_24hours) AS sofa_max_d1
  FROM `physionet-data.mimiciv_3_1_derived.sofa`
  WHERE hr <= 24
  GROUP BY stay_id
),

cohort AS (
  SELECT
    c.stay_id, c.subject_id, c.hadm_id, c.t0,
    c.deathtime_adm, c.hospital_expire_flag, c.hosp_dischtime, c.dod_hosp,
    CASE WHEN c.gender = 'M' THEN 1 ELSE 0 END AS x_male,
    DATE_DIFF(DATE(c.hosp_admittime), DATE(DATETIME(c.anchor_year, 1, 1, 0, 0, 0)), DAY) / 365.25 + c.anchor_age AS x_age,
    c.race AS x_race,
    EXTRACT(YEAR FROM c.hosp_admittime) AS x_admit_year,
    COALESCE(s.x_sepsis3, 0) AS x_sepsis3,
    COALESCE(ch.x_charlson, 0) AS x_charlson,
    COALESCE(ch.x_chf, 0) AS x_chf,
    COALESCE(ch.x_copd, 0) AS x_copd,
    LEAST(COALESCE(ch.x_diabetes_any, 0), 1) AS x_diabetes,
    COALESCE(ch.x_ckd, 0) AS x_ckd,
    LEAST(COALESCE(ch.x_cancer_any, 0), 1) AS x_cancer,
    COALESCE(ch.x_liver_severe, 0) AS x_liver_severe,
    COALESCE(sd.sofa_max_d1, 0) AS baseline_sofa_d1
  FROM cohort_raw c
  LEFT JOIN sepsis_flag s USING (stay_id)
  LEFT JOIN charlson_idx ch ON ch.hadm_id = c.hadm_id
  LEFT JOIN sofa_d1 sd USING (stay_id)
  WHERE c.norepi_hours_in_first_24h >= 4.0
    AND c.hours_from_icu_admit_to_t0 BETWEEN -1 AND 48
    AND COALESCE(s.x_sepsis3, 0) = 1
),

-- ---------------------------------------------------------------------------
-- 3. Death ascertainment (90d window)
-- ---------------------------------------------------------------------------
death_for_panel AS (
  SELECT
    stay_id, subject_id, t0,
    COALESCE(dod_hosp, deathtime_adm,
             CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) AS death_time_best,
    CASE
      WHEN COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) IS NOT NULL
       AND COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) >= t0
       AND COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) <
             DATETIME_ADD(t0, INTERVAL 90 DAY)
      THEN 1 ELSE 0
    END AS dies_within_90d,
    CASE
      WHEN COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) IS NOT NULL
       AND DATETIME_DIFF(
             COALESCE(dod_hosp, deathtime_adm,
                      CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END), t0, HOUR) < 6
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
-- 4. Bin frame -- 12h bins, max 180 bins (90 days)
-- ---------------------------------------------------------------------------
bin_frame AS (
  SELECT
    dp.stay_id, dp.subject_id, dp.t0, k,
    DATETIME_ADD(dp.t0, INTERVAL k * 12 HOUR)       AS bin_start,
    DATETIME_ADD(dp.t0, INTERVAL (k + 1) * 12 HOUR) AS bin_end,
    dp.death_time_best, dp.dies_within_90d
  FROM death_for_panel dp
  JOIN cohort_filtered cf USING (stay_id)
  CROSS JOIN UNNEST(GENERATE_ARRAY(0, 179)) AS k
),

bin_panel AS (
  SELECT *,
    CASE WHEN dies_within_90d = 1
      THEN CAST(FLOOR(DATETIME_DIFF(death_time_best, t0, HOUR) / 12) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel_trimmed AS (
  SELECT * FROM bin_panel
  WHERE (death_bin_idx IS NULL OR k <= death_bin_idx)
),

-- ---------------------------------------------------------------------------
-- 5. Hydrocortisone active per bin (treatment)
-- itemid 221347 = Hydrocortisone Na Succ (IV)
-- ---------------------------------------------------------------------------
hydro_intervals AS (
  SELECT stay_id, starttime, endtime, rate, amount
  FROM `physionet-data.mimiciv_3_1_icu.inputevents`
  WHERE itemid = 221347
    AND endtime > starttime
    AND (rate IS NOT NULL OR amount IS NOT NULL)
),

hydro_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MAX(CASE WHEN hi.starttime < bp.bin_end AND hi.endtime > bp.bin_start
             THEN 1 ELSE 0 END) AS hydrocortisone_active
  FROM bin_panel_trimmed bp
  LEFT JOIN hydro_intervals hi ON hi.stay_id = bp.stay_id
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 6. Confounders per bin
-- ---------------------------------------------------------------------------
norepi_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MAX(CASE WHEN ni.starttime < bp.bin_end AND ni.endtime > bp.bin_start
             THEN ni.rate END) AS norepi_dose_max,
    MAX(CASE WHEN ni.starttime < bp.bin_end AND ni.endtime > bp.bin_start
             THEN 1 ELSE 0 END) AS norepi_active
  FROM bin_panel_trimmed bp
  LEFT JOIN norepi_intervals ni ON ni.stay_id = bp.stay_id
  GROUP BY bp.stay_id, bp.k
),

lactate_per_bin AS (
  SELECT bp.stay_id, bp.k, MAX(le.valuenum) AS lactate_max
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_hosp.labevents` le
    ON le.subject_id = bp.subject_id
   AND le.charttime >= bp.bin_start AND le.charttime < bp.bin_end
   AND le.itemid = 50813 AND le.valuenum IS NOT NULL
  GROUP BY bp.stay_id, bp.k
),

map_per_bin AS (
  SELECT bp.stay_id, bp.k,
    MIN(CASE WHEN ce.itemid IN (220052, 225312) AND ce.valuenum BETWEEN 20 AND 200
             THEN ce.valuenum END) AS map_art_min,
    MIN(CASE WHEN ce.itemid = 220181 AND ce.valuenum BETWEEN 20 AND 200
             THEN ce.valuenum END) AS map_nbp_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_icu.chartevents` ce
    ON ce.stay_id = bp.stay_id
   AND ce.charttime >= bp.bin_start AND ce.charttime < bp.bin_end
   AND ce.itemid IN (220052, 220181, 225312)
  GROUP BY bp.stay_id, bp.k
),

ph_per_bin AS (
  SELECT bp.stay_id, bp.k, MIN(bg.ph) AS ph_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.mimiciv_3_1_derived.bg` bg
    ON bg.subject_id = bp.subject_id
   AND bg.charttime >= bp.bin_start AND bg.charttime < bp.bin_end
   AND bg.specimen = 'ART.' AND bg.ph IS NOT NULL AND bg.ph BETWEEN 6.5 AND 8.0
  GROUP BY bp.stay_id, bp.k
),

panel_unlagged AS (
  SELECT
    bp.stay_id, bp.subject_id, bp.t0,
    bp.k AS bin_index, bp.bin_start, bp.bin_end,
    c.x_male, c.x_age, c.x_race,
    c.baseline_sofa_d1, c.x_charlson,
    c.x_chf, c.x_copd, c.x_diabetes, c.x_ckd, c.x_cancer, c.x_liver_severe,
    c.x_sepsis3, c.x_admit_year,
    COALESCE(hp.hydrocortisone_active, 0) AS A_primary,
    np.norepi_dose_max,
    COALESCE(np.norepi_active, 0) AS norepi_active,
    l.lactate_max,
    COALESCE(m.map_art_min, m.map_nbp_min) AS map_min,
    ph.ph_min,
    CASE WHEN bp.dies_within_90d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort_filtered c USING (stay_id)
  LEFT JOIN hydro_per_bin   hp USING (stay_id, k)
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
