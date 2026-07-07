# OdinResearch causal-engine validation — reproducibility package

Companion artifacts for the two-paper validation series of the OdinResearch causal
inference engine:

1. **Paper 1** — *A Reproducibility Framework for Cox-MSM Time-Varying Causal Inference
   on ICU Observational Data: Cross-Dataset Validation Across MIMIC-IV and eICU-CRD.*
2. **Paper 2** — *Behavioral Validation of a BART T-Learner Causal Inference Engine
   Across Static Treatment Benchmarks in NHANES.*

This package lets any reader **reproduce every cohort and verify every reported estimate
directly from the public datasets**, independently of access to the engine source.

## What is here

| Folder | Contents |
|---|---|
| `sql/` | SQL extraction queries for the ICU benchmarks on MIMIC-IV and eICU-CRD (VASST, SOAP II, ADRENAL, ARDSnet; primary + eICU variants). |
| `target_trial_specs/` | Pre-registered target-trial specification documents, committed before data extraction. |
| `results_aggregate/` | Per-run **aggregate** outputs: cohort sizes, hazard ratios and 95% CIs, event counts, stabilized-weight diagnostics (ICU); and the NHANES static-validation and survey-weighted-sensitivity result tables. |

All result files are **aggregate summary statistics only** (no patient-level records).

## What is deliberately NOT here

- **Patient-level data.** MIMIC-IV, eICU-CRD and the NHANES/NDI microdata are governed by
  their respective data-use agreements and are **not** redistributed here. Obtain them from
  the sources below and re-run the queries.
- **Engine source code.** The OdinResearch causal engine (estimators and the four
  pre-estimation diagnostic gate layers, including the emulation gate) is proprietary and
  available as an academic-evaluation Docker image under license from the corresponding
  author. This follows the open-described / commercially-licensed model of established
  statistical software: the **method** is published (equations, design choices, thresholds,
  in the manuscripts), the **implementation** is licensed.

## How to reproduce

1. Obtain the public datasets:
   - MIMIC-IV v3.1 and eICU-CRD v2.0 — PhysioNet (https://physionet.org), credentialed access under DUA.
   - NHANES microdata + public-use NDI mortality linkage — CDC/NCHS (https://www.cdc.gov/nchs/nhanes/).
   - IHDP (via the `dbarts` R package / Hill 2011) and LaLonde NSW (Dehejia & Wahba 1999) for calibration.
2. Run the queries in `sql/` against your MIMIC-IV / eICU-CRD instance to rebuild each cohort.
   NHANES cohort definitions (variable codes) are given in §3.3 of Paper 2 and in the
   target-trial documents.
3. Compare cohort sizes, hazard ratios / ATEs, 95% CIs and weight diagnostics against the
   files in `results_aggregate/`.
4. To re-run the full pipeline (weighting + outcome model + diagnostic gates), request the
   academic-evaluation engine image from the corresponding author.

## Ethics

Secondary analysis of de-identified public data. MIMIC-IV / eICU-CRD collection was approved
by the BIDMC and MIT IRBs; NHANES by the NCHS Research Ethics Review Board. Secondary analysis
of these public-use data was exempt from further IRB review.

## License

The artifacts in this repository (SQL queries, target-trial documents, aggregate result files)
are released for reproducibility under **CC-BY-4.0**. This license covers ONLY these artifacts;
it does **not** extend to the OdinResearch engine, which is separately licensed.

## Citation

Please cite the corresponding manuscript(s). A versioned archive of this package is deposited
at Zenodo with a citable DOI (assigned on acceptance).
