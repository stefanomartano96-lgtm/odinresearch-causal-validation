CREATE OR REPLACE TABLE `mimic-research-494219.mimic_dsi_traj.ards_panel_eicu_v1`
CLUSTER BY patientunitstayid AS

WITH

-- 1. ARDS identification: ICD-9 518.81 (ARDS), J80 (ICD-10), or diagnosis string
ards_dx AS (
  SELECT DISTINCT patientunitstayid
  FROM `physionet-data.eicu_crd.diagnosis`
  WHERE icd9code LIKE '518.81%'
     OR icd9code LIKE '518.82%'
     OR icd9code LIKE 'J80%'
     OR LOWER(diagnosisstring) LIKE '%ards%'
     OR LOWER(diagnosisstring) LIKE '%acute respiratory distress%'
),

-- 2. TV readings per stay (extract numeric Tidal Volume observed/set)
tv_readings AS (
  SELECT
    rc.patientunitstayid,
    rc.respchartoffset,
    SAFE_CAST(rc.respchartvalue AS FLOAT64) AS tv_ml
  FROM `physionet-data.eicu_crd.respiratorycharting` rc
  WHERE LOWER(rc.respchartvaluelabel) IN (
          'tidal volume observed', 'tidal volume (observed)',
          'tidal volume (set)', 'tidal volume set',
          'exhaled tv (patient)', 'exhaled tv (machine)',
          'tidal volume', 'vt set', 'vt obs',
          'mean airway pressure'  -- decoy, will filter by NULL
        )
    AND SAFE_CAST(rc.respchartvalue AS FLOAT64) BETWEEN 50 AND 2000
),

-- t0 = first TV reading
t0_tv AS (
  SELECT patientunitstayid, MIN(respchartoffset) AS t0_offset
  FROM tv_readings
  GROUP BY patientunitstayid
),

-- 3. PEEP and FiO2 per stay
peep_readings AS (
  SELECT
    rc.patientunitstayid,
    rc.respchartoffset,
    SAFE_CAST(rc.respchartvalue AS FLOAT64) AS peep
  FROM `physionet-data.eicu_crd.respiratorycharting` rc
  WHERE LOWER(rc.respchartvaluelabel) LIKE '%peep%'
    AND SAFE_CAST(rc.respchartvalue AS FLOAT64) BETWEEN 0 AND 30
),

fio2_readings AS (
  SELECT
    rc.patientunitstayid,
    rc.respchartoffset,
    SAFE_CAST(rc.respchartvalue AS FLOAT64) AS fio2_pct
  FROM `physionet-data.eicu_crd.respiratorycharting` rc
  WHERE LOWER(rc.respchartvaluelabel) IN ('fio2', 'fio2 (%)', 'inspired o2 fraction')
    AND SAFE_CAST(rc.respchartvalue AS FLOAT64) BETWEEN 21 AND 100
),

-- 4. Sustained P/F <= 200: at least one P/F measurement < 200 in first 72h
pf_severity AS (
  SELECT
    t.patientunitstayid,
    MIN(SAFE_DIVIDE(
      SAFE_CAST(lab.labresult AS FLOAT64),
      SAFE_DIVIDE(fr.fio2_pct, 100)
    )) AS pf_min
  FROM t0_tv t
  JOIN `physionet-data.eicu_crd.lab` lab
    ON lab.patientunitstayid = t.patientunitstayid
   AND lab.labresultoffset >= t.t0_offset
   AND lab.labresultoffset <  t.t0_offset + 4320  -- 72h
   AND LOWER(lab.labname) IN ('pao2', 'po2', 'oxygen partial pressure', 'pao2 (arterial)')
   AND SAFE_CAST(lab.labresult AS FLOAT64) BETWEEN 30 AND 600
  JOIN fio2_readings fr
    ON fr.patientunitstayid = t.patientunitstayid
   AND ABS(fr.respchartoffset - lab.labresultoffset) <= 60  -- within 1h
  GROUP BY t.patientunitstayid
),

-- 5. Cohort: ARDS dx + TV readings + sustained severe P/F + PBW available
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
    p.admissionheight AS height_cm,
    -- ARDSnet PBW formula (Brower 2000)
    CASE
      WHEN p.gender = 'Male'   AND p.admissionheight IS NOT NULL
        THEN 50.0  + 0.91 * (p.admissionheight - 152.4)
      WHEN p.gender = 'Female' AND p.admissionheight IS NOT NULL
        THEN 45.5  + 0.91 * (p.admissionheight - 152.4)
      ELSE NULL
    END AS pbw_kg,
    pf.pf_min
  FROM t0_tv t
  JOIN `physionet-data.eicu_crd.patient` p USING (patientunitstayid)
  INNER JOIN ards_dx USING (patientunitstayid)
  LEFT JOIN pf_severity pf USING (patientunitstayid)
  WHERE p.gender IS NOT NULL
    AND p.admissionheight IS NOT NULL
    AND p.admissionheight BETWEEN 100 AND 220
),

cohort_filtered AS (
  SELECT *
  FROM cohort
  WHERE pbw_kg IS NOT NULL AND pbw_kg > 30
    AND pf_min IS NOT NULL AND pf_min <= 200  -- severe Berlin physiology
),

-- 6. Outcome 28d
death_for_panel AS (
  SELECT
    patientunitstayid, t0_offset, hospitalid,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
       AND hospitaldischargeoffset IS NOT NULL
       AND hospitaldischargeoffset - t0_offset < 40320
       AND hospitaldischargeoffset >= t0_offset
      THEN 1 ELSE 0
    END AS dies_within_28d,
    CASE
      WHEN hospitaldischargestatus = 'Expired'
      THEN hospitaldischargeoffset
      ELSE NULL
    END AS death_offset
  FROM cohort_filtered
),

-- 7. Bin frame: 12h bins, 56 bins for 28d
bin_frame AS (
  SELECT
    dp.patientunitstayid, dp.t0_offset, k,
    dp.t0_offset + k * 720       AS bin_start_offset,
    dp.t0_offset + (k + 1) * 720 AS bin_end_offset,
    dp.death_offset, dp.dies_within_28d, dp.hospitalid
  FROM death_for_panel dp
  CROSS JOIN UNNEST(GENERATE_ARRAY(0, 55)) AS k
),

bin_panel AS (
  SELECT *,
    CASE WHEN dies_within_28d = 1
      THEN CAST(FLOOR((death_offset - t0_offset) / 720) AS INT64)
      ELSE NULL
    END AS death_bin_idx
  FROM bin_frame
),

bin_panel_trimmed AS (
  SELECT * FROM bin_panel
  WHERE (death_bin_idx IS NULL OR k <= death_bin_idx)
),

-- 8. TV / PEEP / FiO2 per bin (median)
tv_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    APPROX_QUANTILES(tr.tv_ml, 100)[OFFSET(50)] AS tv_median_ml,
    COUNTIF(tr.tv_ml IS NOT NULL) AS n_tv_readings
  FROM bin_panel_trimmed bp
  LEFT JOIN tv_readings tr
    ON tr.patientunitstayid = bp.patientunitstayid
   AND tr.respchartoffset >= bp.bin_start_offset
   AND tr.respchartoffset <  bp.bin_end_offset
  GROUP BY bp.patientunitstayid, bp.k
),

peep_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    APPROX_QUANTILES(pr.peep, 100)[OFFSET(50)] AS peep_median
  FROM bin_panel_trimmed bp
  LEFT JOIN peep_readings pr
    ON pr.patientunitstayid = bp.patientunitstayid
   AND pr.respchartoffset >= bp.bin_start_offset
   AND pr.respchartoffset <  bp.bin_end_offset
  GROUP BY bp.patientunitstayid, bp.k
),

fio2_per_bin AS (
  SELECT bp.patientunitstayid, bp.k,
    APPROX_QUANTILES(fr.fio2_pct, 100)[OFFSET(50)] AS fio2_median_pct
  FROM bin_panel_trimmed bp
  LEFT JOIN fio2_readings fr
    ON fr.patientunitstayid = bp.patientunitstayid
   AND fr.respchartoffset >= bp.bin_start_offset
   AND fr.respchartoffset <  bp.bin_end_offset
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

panel_unlagged AS (
  SELECT
    bp.patientunitstayid, bp.t0_offset, bp.hospitalid,
    bp.k AS bin_index, bp.bin_start_offset, bp.bin_end_offset,
    c.x_male, c.x_age, c.x_race, c.pbw_kg,
    tv.tv_median_ml,
    SAFE_DIVIDE(tv.tv_median_ml, c.pbw_kg) AS median_tv_pbw,
    tv.n_tv_readings,
    pp.peep_median, fp.fio2_median_pct,
    l.lactate_max,
    -- Treatment assignment (primary ARDSnet contrast)
    CASE
      WHEN SAFE_DIVIDE(tv.tv_median_ml, c.pbw_kg) IS NULL THEN NULL
      WHEN SAFE_DIVIDE(tv.tv_median_ml, c.pbw_kg) <= 6.5 THEN 1
      WHEN SAFE_DIVIDE(tv.tv_median_ml, c.pbw_kg) >= 8.0 THEN 0
      ELSE NULL  -- grey 6.5-8.0 censored
    END AS A_primary,
    CASE WHEN bp.dies_within_28d = 1 AND bp.k = bp.death_bin_idx THEN 1 ELSE 0 END AS event,
    0 AS dropout
  FROM bin_panel_trimmed bp
  JOIN cohort_filtered c USING (patientunitstayid)
  LEFT JOIN tv_per_bin      tv USING (patientunitstayid, k)
  LEFT JOIN peep_per_bin    pp USING (patientunitstayid, k)
  LEFT JOIN fio2_per_bin    fp USING (patientunitstayid, k)
  LEFT JOIN lactate_per_bin l  USING (patientunitstayid, k)
),

panel_with_lags AS (
  SELECT p.*,
    LAG(A_primary)         OVER w AS A_lag1,
    LAG(median_tv_pbw)     OVER w AS median_tv_pbw_lag1,
    LAG(peep_median)       OVER w AS peep_lag1,
    LAG(fio2_median_pct)   OVER w AS fio2_lag1,
    LAG(lactate_max)       OVER w AS lactate_lag1
  FROM panel_unlagged p
  WINDOW w AS (PARTITION BY patientunitstayid ORDER BY bin_index)
)

SELECT
  patientunitstayid, t0_offset, hospitalid,
  bin_index, bin_start_offset, bin_end_offset,
  A_primary,
  tv_median_ml, median_tv_pbw, n_tv_readings,
  peep_median, fio2_median_pct, lactate_max,
  A_lag1, median_tv_pbw_lag1, peep_lag1, fio2_lag1, lactate_lag1,
  x_male, x_age, x_race, pbw_kg,
  event, dropout
FROM panel_with_lags
