CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.soap_ii_panel_eicu_v1`
CLUSTER BY patientunitstayid AS

WITH

pressor_intervals AS (
  SELECT
    patientunitstayid,
    infusionoffset,
    CASE
      WHEN LOWER(drugname) LIKE '%norepi%' OR LOWER(drugname) LIKE '%levophed%' THEN 'norepi'
      WHEN LOWER(drugname) LIKE '%dopamine%' THEN 'dopamine'
    END AS pressor_type,
    drugrate
  FROM `physionet-data.eicu_crd.infusiondrug`
  WHERE (LOWER(drugname) LIKE '%norepi%'
      OR LOWER(drugname) LIKE '%levophed%'
      OR LOWER(drugname) LIKE '%dopamine%')
    AND infusionoffset IS NOT NULL
),

t0_per_stay AS (
  SELECT patientunitstayid, MIN(infusionoffset) AS t0_offset
  FROM pressor_intervals
  GROUP BY patientunitstayid
),

-- ITT: first start time per pressor type
first_pressor AS (
  SELECT
    patientunitstayid,
    MIN(CASE WHEN pressor_type = 'norepi'   THEN infusionoffset END) AS first_norepi,
    MIN(CASE WHEN pressor_type = 'dopamine' THEN infusionoffset END) AS first_dopa
  FROM pressor_intervals
  GROUP BY patientunitstayid
),

-- Persistence: records of either pressor in first 24h
records_24h AS (
  SELECT
    pi.patientunitstayid,
    COUNT(*) AS n_records_first_24h
  FROM pressor_intervals pi
  JOIN t0_per_stay t USING (patientunitstayid)
  WHERE pi.infusionoffset >= t.t0_offset
    AND pi.infusionoffset <  t.t0_offset + 1440
  GROUP BY pi.patientunitstayid
),

cohort_assign AS (
  SELECT
    t.patientunitstayid,
    t.t0_offset,
    fp.first_norepi,
    fp.first_dopa,
    r.n_records_first_24h,
    -- ITT treatment: A=1 if dopa started >=60 min before norepi (or only dopa);
    --                A=0 if norepi started >=60 min before dopa (or only norepi);
    --                NULL if simultaneous (excluded)
    CASE
      WHEN fp.first_norepi IS NULL AND fp.first_dopa    IS NOT NULL THEN 1
      WHEN fp.first_dopa    IS NULL AND fp.first_norepi IS NOT NULL THEN 0
      WHEN fp.first_dopa - fp.first_norepi <= -60 THEN 1   -- dopa first by >=60 min
      WHEN fp.first_norepi - fp.first_dopa  <= -60 THEN 0  -- norepi first by >=60 min
      ELSE NULL                                             -- simultaneous
    END AS A_primary
  FROM t0_per_stay t
  LEFT JOIN first_pressor fp USING (patientunitstayid)
  LEFT JOIN records_24h   r  USING (patientunitstayid)
),

-- Sepsis filter via diagnosis
sepsis_flag AS (
  SELECT DISTINCT patientunitstayid, 1 AS x_sepsis
  FROM `physionet-data.eicu_crd.diagnosis`
  WHERE LOWER(diagnosisstring) LIKE '%sepsis%'
     OR LOWER(diagnosisstring) LIKE '%septic shock%'
     OR icd9code LIKE '995.9%'
     OR icd9code LIKE '785.52%'
     OR icd9code LIKE 'A41%'
     OR icd9code LIKE 'R65.21%'
),

cohort_raw AS (
  SELECT
    ca.patientunitstayid, ca.t0_offset, ca.A_primary, ca.n_records_first_24h,
    p.uniquepid,
    CASE WHEN p.gender = 'Male' THEN 1 ELSE 0 END AS x_male,
    CASE
      WHEN p.age = '> 89' THEN 90
      WHEN SAFE_CAST(p.age AS INT64) IS NOT NULL THEN SAFE_CAST(p.age AS INT64)
      ELSE NULL
    END AS x_age,
    p.ethnicity AS x_race,
    p.hospitalid,
    p.hospitaldischargestatus, p.hospitaldischargeoffset,
    p.unitdischargeoffset,
    COALESCE(s.x_sepsis, 0) AS x_sepsis
  FROM cohort_assign ca
  JOIN `physionet-data.eicu_crd.patient` p USING (patientunitstayid)
  LEFT JOIN sepsis_flag s USING (patientunitstayid)
  WHERE ca.A_primary IS NOT NULL                  -- not simultaneous
    AND ca.n_records_first_24h >= 24              -- persistent (heuristic >=4h)
    AND p.gender IS NOT NULL
),

cohort AS (
  SELECT * FROM cohort_raw
  -- Note: SOAP II included ALL shock (septic + cardiogenic + hypovolemic);
  -- we do NOT restrict to sepsis-only here (different from VASST).
),

death_for_panel AS (
  SELECT
    patientunitstayid, t0_offset, A_primary,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
       AND hospitaldischargeoffset IS NOT NULL
       AND hospitaldischargeoffset - t0_offset < 40320  -- 28d in min
       AND hospitaldischargeoffset >= t0_offset
      THEN 1 ELSE 0
    END AS dies_within_28d,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
      THEN hospitaldischargeoffset
      ELSE NULL
    END AS death_offset
  FROM cohort
),

bin_frame AS (
  SELECT
    dp.patientunitstayid, dp.t0_offset, k,
    dp.t0_offset + k * 360       AS bin_start_offset,
    dp.t0_offset + (k + 1) * 360 AS bin_end_offset,
    dp.death_offset, dp.dies_within_28d
  FROM death_for_panel dp
  CROSS JOIN UNNEST(GENERATE_ARRAY(0, 111)) AS k
),

bin_panel AS (
  SELECT *,
    CASE WHEN dies_within_28d = 1
      THEN CAST(FLOOR((death_offset - t0_offset) / 360) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel_trimmed AS (
  SELECT * FROM bin_panel
  WHERE (death_bin_idx IS NULL OR k <= death_bin_idx)
),

-- Pressor activity per bin (norepi and dopa separately, for confounders)
pressor_per_bin AS (
  SELECT
    bp.patientunitstayid, bp.k,
    MAX(CASE WHEN pi.pressor_type = 'norepi'
              AND pi.infusionoffset >= bp.bin_start_offset
              AND pi.infusionoffset <  bp.bin_end_offset
             THEN 1 ELSE 0 END) AS norepi_active,
    MAX(CASE WHEN pi.pressor_type = 'dopamine'
              AND pi.infusionoffset >= bp.bin_start_offset
              AND pi.infusionoffset <  bp.bin_end_offset
             THEN 1 ELSE 0 END) AS dopa_active,
    MAX(CASE WHEN pi.infusionoffset >= bp.bin_start_offset
              AND pi.infusionoffset <  bp.bin_end_offset
             THEN 1 ELSE 0 END) AS any_pressor_active
  FROM bin_panel_trimmed bp
  LEFT JOIN pressor_intervals pi ON pi.patientunitstayid = bp.patientunitstayid
  GROUP BY bp.patientunitstayid, bp.k
),

lactate_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    MAX(SAFE_CAST(lab.labresult AS FLOAT64)) AS lactate_max
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.eicu_crd.lab` lab
    ON lab.patientunitstayid = bp.patientunitstayid
   AND lab.labresultoffset >= bp.bin_start_offset
   AND lab.labresultoffset <  bp.bin_end_offset
   AND LOWER(lab.labname) LIKE '%lactate%'
  GROUP BY bp.patientunitstayid, bp.k
),

map_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    MIN(CASE WHEN vp.systemicmean BETWEEN 20 AND 200 THEN vp.systemicmean END) AS map_art_min,
    MIN(CASE WHEN va.noninvasivemean BETWEEN 20 AND 200 THEN va.noninvasivemean END) AS map_nbp_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.eicu_crd.vitalperiodic` vp
    ON vp.patientunitstayid = bp.patientunitstayid
   AND vp.observationoffset >= bp.bin_start_offset
   AND vp.observationoffset <  bp.bin_end_offset
  LEFT JOIN `physionet-data.eicu_crd.vitalaperiodic` va
    ON va.patientunitstayid = bp.patientunitstayid
   AND va.observationoffset >= bp.bin_start_offset
   AND va.observationoffset <  bp.bin_end_offset
  GROUP BY bp.patientunitstayid, bp.k
),

ph_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    MIN(SAFE_CAST(lab.labresult AS FLOAT64)) AS ph_min
  FROM bin_panel_trimmed bp
  LEFT JOIN `physionet-data.eicu_crd.lab` lab
    ON lab.patientunitstayid = bp.patientunitstayid
   AND lab.labresultoffset >= bp.bin_start_offset
   AND lab.labresultoffset <  bp.bin_end_offset
   AND LOWER(lab.labname) = 'ph'
  GROUP BY bp.patientunitstayid, bp.k
),

panel_unlagged AS (
  SELECT
    bp.patientunitstayid, bp.t0_offset,
    bp.k AS bin_index, bp.bin_start_offset, bp.bin_end_offset,
    c.x_male, c.x_age, c.x_race,
    c.hospitalid, c.x_sepsis,
    c.A_primary,
    COALESCE(pp.norepi_active, 0) AS norepi_active,
    COALESCE(pp.dopa_active, 0)   AS dopa_active,
    COALESCE(pp.any_pressor_active, 0) AS any_pressor_active,
    l.lactate_max,
    COALESCE(m.map_art_min, m.map_nbp_min) AS map_min,
    ph.ph_min,
    CASE WHEN bp.dies_within_28d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort c USING (patientunitstayid)
  LEFT JOIN pressor_per_bin pp USING (patientunitstayid, k)
  LEFT JOIN lactate_per_bin l  USING (patientunitstayid, k)
  LEFT JOIN map_per_bin     m  USING (patientunitstayid, k)
  LEFT JOIN ph_per_bin      ph USING (patientunitstayid, k)
),

panel_with_lags AS (
  SELECT p.*,
    LAG(lactate_max) OVER w AS lactate_lag1,
    LAG(map_min)     OVER w AS map_lag1
  FROM panel_unlagged p
  WINDOW w AS (PARTITION BY patientunitstayid ORDER BY bin_index)
)

SELECT
  patientunitstayid, t0_offset,
  bin_index, bin_start_offset, bin_end_offset,
  A_primary, norepi_active, dopa_active, any_pressor_active,
  lactate_max, map_min, ph_min,
  lactate_lag1, map_lag1,
  x_male, x_age, x_race, x_sepsis,
  hospitalid,
  event, dropout
FROM panel_with_lags
