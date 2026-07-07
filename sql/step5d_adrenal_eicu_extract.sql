CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.adrenal_panel_eicu_v1`
CLUSTER BY patientunitstayid AS

WITH

norepi_intervals AS (
  SELECT
    patientunitstayid,
    infusionoffset,
    drugrate
  FROM `physionet-data.eicu_crd.infusiondrug`
  WHERE (LOWER(drugname) LIKE '%norepi%' OR LOWER(drugname) LIKE '%levophed%')
    AND infusionoffset IS NOT NULL
),

t0_per_stay AS (
  SELECT patientunitstayid, MIN(infusionoffset) AS t0_offset
  FROM norepi_intervals
  GROUP BY patientunitstayid
),

norepi_records_24h AS (
  SELECT
    ni.patientunitstayid,
    COUNT(*) AS n_records_first_24h
  FROM norepi_intervals ni
  JOIN t0_per_stay t USING (patientunitstayid)
  WHERE ni.infusionoffset >= t.t0_offset
    AND ni.infusionoffset <  t.t0_offset + 1440
  GROUP BY ni.patientunitstayid
),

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

cohort AS (
  SELECT
    t.patientunitstayid,
    t.t0_offset,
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
    n.n_records_first_24h,
    1 AS x_sepsis
  FROM t0_per_stay t
  JOIN `physionet-data.eicu_crd.patient` p USING (patientunitstayid)
  LEFT JOIN norepi_records_24h n USING (patientunitstayid)
  INNER JOIN sepsis_flag s USING (patientunitstayid)
  WHERE n.n_records_first_24h >= 24
    AND p.gender IS NOT NULL
),

-- Outcome 90d (ADRENAL primary endpoint)
death_for_panel AS (
  SELECT
    patientunitstayid, t0_offset,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
       AND hospitaldischargeoffset IS NOT NULL
       AND hospitaldischargeoffset - t0_offset < 129600  -- 90 days in minutes
       AND hospitaldischargeoffset >= t0_offset
      THEN 1 ELSE 0
    END AS dies_within_90d,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
      THEN hospitaldischargeoffset
      ELSE NULL
    END AS death_offset
  FROM cohort
),

-- Bin frame: 12h bins, 180 bins for 90d
bin_frame AS (
  SELECT
    dp.patientunitstayid, dp.t0_offset, k,
    dp.t0_offset + k * 720       AS bin_start_offset,
    dp.t0_offset + (k + 1) * 720 AS bin_end_offset,
    dp.death_offset, dp.dies_within_90d
  FROM death_for_panel dp
  CROSS JOIN UNNEST(GENERATE_ARRAY(0, 179)) AS k
),

bin_panel AS (
  SELECT *,
    CASE WHEN dies_within_90d = 1
      THEN CAST(FLOOR((death_offset - t0_offset) / 720) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel_trimmed AS (
  SELECT * FROM bin_panel
  WHERE (death_bin_idx IS NULL OR k <= death_bin_idx)
),

-- Hydrocortisone from medication table (bolo IV)
hydro_intervals AS (
  SELECT
    patientunitstayid,
    drugstartoffset,
    drugstopoffset
  FROM `physionet-data.eicu_crd.medication`
  WHERE LOWER(drugname) LIKE '%hydrocort%'
    AND drugstartoffset IS NOT NULL
    AND drugordercancelled IN ('No', 'no', NULL)
    -- treat single bolus as 6h window (typical ADRENAL q6h frequency)
),

hydro_per_bin AS (
  SELECT
    bp.patientunitstayid, bp.k,
    MAX(CASE
      WHEN hi.drugstartoffset < bp.bin_end_offset
       AND COALESCE(hi.drugstopoffset, hi.drugstartoffset + 360) > bp.bin_start_offset
      THEN 1 ELSE 0
    END) AS hydrocortisone_active
  FROM bin_panel_trimmed bp
  LEFT JOIN hydro_intervals hi ON hi.patientunitstayid = bp.patientunitstayid
  GROUP BY bp.patientunitstayid, bp.k
),

-- Norepi active per bin
norepi_per_bin AS (
  SELECT
    bp.patientunitstayid, bp.k,
    MAX(CASE WHEN ni.infusionoffset >= bp.bin_start_offset
              AND ni.infusionoffset <  bp.bin_end_offset
             THEN 1 ELSE 0 END) AS norepi_active
  FROM bin_panel_trimmed bp
  LEFT JOIN norepi_intervals ni ON ni.patientunitstayid = bp.patientunitstayid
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
    c.x_male, c.x_age, c.x_race, c.x_sepsis, c.hospitalid,
    COALESCE(hp.hydrocortisone_active, 0) AS A_primary,
    COALESCE(np.norepi_active, 0) AS norepi_active,
    l.lactate_max,
    COALESCE(m.map_art_min, m.map_nbp_min) AS map_min,
    ph.ph_min,
    CASE WHEN bp.dies_within_90d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort c USING (patientunitstayid)
  LEFT JOIN hydro_per_bin   hp USING (patientunitstayid, k)
  LEFT JOIN norepi_per_bin  np USING (patientunitstayid, k)
  LEFT JOIN lactate_per_bin l  USING (patientunitstayid, k)
  LEFT JOIN map_per_bin     m  USING (patientunitstayid, k)
  LEFT JOIN ph_per_bin      ph USING (patientunitstayid, k)
),

panel_with_lags AS (
  SELECT p.*,
    LAG(A_primary)   OVER w AS A_lag1,
    LAG(lactate_max) OVER w AS lactate_lag1,
    LAG(map_min)     OVER w AS map_lag1
  FROM panel_unlagged p
  WINDOW w AS (PARTITION BY patientunitstayid ORDER BY bin_index)
)

SELECT
  patientunitstayid, t0_offset,
  bin_index, bin_start_offset, bin_end_offset,
  A_primary, norepi_active,
  lactate_max, map_min, ph_min,
  A_lag1, lactate_lag1, map_lag1,
  x_male, x_age, x_race, x_sepsis,
  hospitalid,
  event, dropout
FROM panel_with_lags
