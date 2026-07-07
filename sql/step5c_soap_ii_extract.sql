-- =============================================================================
-- Step 5c SOAP II -- Dopamine vs Norepi first-line, longitudinal panel
-- =============================================================================
-- Cohort: adult ICU stays with first vasopressor start (norepi 221906 OR
-- dopamine 221662) within 12h of ICU admission, persistent shock >=4h.
-- Treatment STATIC (assigned in [t0, t0+12h]):
--   A=1 if dopamine is the primary first-line pressor (more hours than norepi)
--   A=0 if norepi is primary
--   Mixed (both >=4h in window) -> excluded
-- Outcome: 28d mortality, DOD-first hierarchy.
-- =============================================================================

CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.soap_ii_panel_v1`
CLUSTER BY stay_id AS

WITH

-- ---------------------------------------------------------------------------
-- 1. First-line pressor intervals (norepi 221906 + dopamine 221662)
-- ---------------------------------------------------------------------------
pressor_intervals AS (
  SELECT
    stay_id,
    subject_id,
    starttime,
    endtime,
    rate,
    CASE itemid
      WHEN 221906 THEN 'norepi'
      WHEN 221662 THEN 'dopamine'
    END AS pressor_type
  FROM `physionet-data.mimiciv_3_1_icu.inputevents`
  WHERE itemid IN (221906, 221662)
    AND rate IS NOT NULL AND rate > 0
    AND endtime > starttime
),

-- t0 per stay = first pressor start (any of the two)
t0_per_stay AS (
  SELECT stay_id, subject_id, MIN(starttime) AS t0
  FROM pressor_intervals
  GROUP BY stay_id, subject_id
),

-- First start time per pressor type per stay (intent-to-treat assignment)
first_pressor_start AS (
  SELECT
    stay_id,
    MIN(CASE WHEN pressor_type = 'norepi'   THEN starttime END) AS first_norepi,
    MIN(CASE WHEN pressor_type = 'dopamine' THEN starttime END) AS first_dopa
  FROM pressor_intervals
  GROUP BY stay_id
),

-- Hours each pressor exposed in [t0, t0 + 24h] (used for persistence filter)
pressor_persistence AS (
  SELECT
    pi.stay_id,
    SUM(CASE WHEN pi.pressor_type = 'norepi' THEN
      DATETIME_DIFF(
        LEAST(pi.endtime, DATETIME_ADD(t.t0, INTERVAL 24 HOUR)),
        GREATEST(pi.starttime, t.t0), MINUTE) / 60.0
      ELSE 0 END) AS norepi_hours_24h,
    SUM(CASE WHEN pi.pressor_type = 'dopamine' THEN
      DATETIME_DIFF(
        LEAST(pi.endtime, DATETIME_ADD(t.t0, INTERVAL 24 HOUR)),
        GREATEST(pi.starttime, t.t0), MINUTE) / 60.0
      ELSE 0 END) AS dopa_hours_24h
  FROM pressor_intervals pi
  JOIN t0_per_stay t USING (stay_id)
  WHERE pi.endtime > t.t0
    AND pi.starttime < DATETIME_ADD(t.t0, INTERVAL 24 HOUR)
  GROUP BY pi.stay_id
),

-- Treatment assignment + cohort filter
-- INTENT-TO-TREAT (option A): A=1 if dopamine STARTED before norepi by >=60 min
--                                A=0 if norepi STARTED before dopamine by >=60 min
--                                NULL if simultaneous (within 60 min) -> excluded
cohort_assign AS (
  SELECT
    t.stay_id,
    t.subject_id,
    t.t0,
    COALESCE(p.norepi_hours_24h, 0) AS norepi_hours,
    COALESCE(p.dopa_hours_24h, 0)   AS dopa_hours,
    fps.first_norepi,
    fps.first_dopa,
    CASE
      WHEN fps.first_norepi IS NULL AND fps.first_dopa    IS NOT NULL THEN 1   -- dopa only
      WHEN fps.first_dopa    IS NULL AND fps.first_norepi IS NOT NULL THEN 0   -- norepi only
      WHEN DATETIME_DIFF(fps.first_dopa,    fps.first_norepi, MINUTE) <= -60 THEN 1  -- dopa first
      WHEN DATETIME_DIFF(fps.first_norepi, fps.first_dopa,    MINUTE) <= -60 THEN 0  -- norepi first
      ELSE NULL  -- simultaneous (within 60 min) -> exclude
    END AS A_primary
  FROM t0_per_stay t
  LEFT JOIN first_pressor_start fps USING (stay_id)
  LEFT JOIN pressor_persistence p   USING (stay_id)
),

-- ---------------------------------------------------------------------------
-- 2. Cohort baseline (icustays + patients + admissions + sepsis-3 + charlson + sofa_d1)
-- ---------------------------------------------------------------------------
cohort_raw AS (
  SELECT
    ca.stay_id, ca.subject_id, ca.t0, ca.A_primary,
    ca.norepi_hours, ca.dopa_hours,
    icu.hadm_id, icu.intime AS icu_intime,
    DATETIME_DIFF(ca.t0, icu.intime, HOUR) AS hours_from_icu_to_t0,
    a.deathtime AS deathtime_adm,
    a.hospital_expire_flag,
    a.dischtime AS hosp_dischtime,
    a.race,
    a.admittime AS hosp_admittime,
    CAST(p.dod AS DATETIME) AS dod_hosp,
    p.gender,
    p.anchor_age,
    p.anchor_year
  FROM cohort_assign ca
  JOIN `physionet-data.mimiciv_3_1_icu.icustays`    icu ON icu.stay_id = ca.stay_id
  JOIN `physionet-data.mimiciv_3_1_hosp.patients`   p   ON p.subject_id = ca.subject_id
  JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a   ON a.hadm_id = icu.hadm_id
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
    c.stay_id, c.subject_id, c.hadm_id, c.t0, c.A_primary,
    c.norepi_hours, c.dopa_hours,
    c.deathtime_adm, c.hospital_expire_flag, c.hosp_dischtime, c.dod_hosp,
    CASE WHEN c.gender = 'M' THEN 1 ELSE 0 END AS x_male,
    DATE_DIFF(DATE(c.hosp_admittime), DATE(DATETIME(c.anchor_year, 1, 1, 0, 0, 0)), DAY) / 365.25 + c.anchor_age AS x_age,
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
  WHERE c.A_primary IS NOT NULL                                       -- not mixed
    AND (c.norepi_hours >= 4 OR c.dopa_hours >= 4)                    -- persistent
    AND c.hours_from_icu_to_t0 BETWEEN -1 AND 12                      -- first pressor within 12h
),

-- ---------------------------------------------------------------------------
-- 3. Death + bin frame (same pattern as VASST)
-- ---------------------------------------------------------------------------
death_for_panel AS (
  SELECT
    stay_id, subject_id, t0,
    COALESCE(
      dod_hosp, deathtime_adm,
      CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END
    ) AS death_time_best,
    CASE
      WHEN COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) IS NOT NULL
       AND COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) >= t0
       AND COALESCE(dod_hosp, deathtime_adm,
                    CASE WHEN hospital_expire_flag = 1 THEN hosp_dischtime END) <
             DATETIME_ADD(t0, INTERVAL 28 DAY)
      THEN 1 ELSE 0
    END AS dies_within_28d
  FROM cohort
),

bin_frame AS (
  SELECT
    dp.stay_id, dp.subject_id, dp.t0, k,
    DATETIME_ADD(dp.t0, INTERVAL k * 6 HOUR)       AS bin_start,
    DATETIME_ADD(dp.t0, INTERVAL (k + 1) * 6 HOUR) AS bin_end,
    dp.death_time_best, dp.dies_within_28d
  FROM death_for_panel dp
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
-- 4. Pressor activity per bin (norepi + dopa dose summary)
-- ---------------------------------------------------------------------------
pressor_per_bin AS (
  SELECT
    bp.stay_id, bp.k,
    MAX(CASE WHEN pi.pressor_type = 'norepi'
             AND pi.starttime < bp.bin_end AND pi.endtime > bp.bin_start
             THEN pi.rate ELSE NULL END) AS norepi_dose_max,
    MAX(CASE WHEN pi.pressor_type = 'dopamine'
             AND pi.starttime < bp.bin_end AND pi.endtime > bp.bin_start
             THEN pi.rate ELSE NULL END) AS dopa_dose_max,
    MAX(CASE WHEN pi.starttime < bp.bin_end AND pi.endtime > bp.bin_start
             THEN 1 ELSE 0 END) AS any_pressor_active
  FROM bin_panel_trimmed bp
  LEFT JOIN pressor_intervals pi ON pi.stay_id = bp.stay_id
  GROUP BY bp.stay_id, bp.k
),

-- ---------------------------------------------------------------------------
-- 5. Confounders per bin: lactate, MAP, pH (same as VASST)
-- ---------------------------------------------------------------------------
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
    c.A_primary,                                                -- STATIC (constant per stay)
    pp.norepi_dose_max, pp.dopa_dose_max,
    COALESCE(pp.any_pressor_active, 0) AS any_pressor_active,
    l.lactate_max,
    COALESCE(m.map_art_min, m.map_nbp_min) AS map_min,
    ph.ph_min,
    CASE WHEN bp.dies_within_28d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort c USING (stay_id)
  LEFT JOIN pressor_per_bin pp USING (stay_id, k)
  LEFT JOIN lactate_per_bin l  USING (stay_id, k)
  LEFT JOIN map_per_bin     m  USING (stay_id, k)
  LEFT JOIN ph_per_bin      ph USING (stay_id, k)
),

panel_with_lags AS (
  SELECT p.*,
    LAG(norepi_dose_max)  OVER w AS norepi_dose_lag1,
    LAG(dopa_dose_max)    OVER w AS dopa_dose_lag1,
    LAG(lactate_max)      OVER w AS lactate_lag1,
    LAG(map_min)          OVER w AS map_lag1
  FROM panel_unlagged p
  WINDOW w AS (PARTITION BY stay_id ORDER BY bin_index)
)

SELECT
  stay_id, subject_id, t0,
  bin_index, bin_start, bin_end,
  A_primary,
  norepi_dose_max, dopa_dose_max, any_pressor_active,
  lactate_max, map_min, ph_min,
  norepi_dose_lag1, dopa_dose_lag1, lactate_lag1, map_lag1,
  x_male, x_age, x_race,
  baseline_sofa_d1, x_charlson,
  x_chf, x_copd, x_diabetes, x_ckd, x_cancer, x_liver_severe,
  x_sepsis3, x_admit_year,
  event, dropout
FROM panel_with_lags
