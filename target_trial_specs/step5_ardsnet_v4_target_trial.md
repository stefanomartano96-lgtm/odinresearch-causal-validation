# Step 5 ARDSnet v4 — Target trial specification (pre-registered)

**Data:** 2026-05-19
**Versione engine:** OdinResearch v0.10.0-mvp (Cox-MSM time-varying, paper-grade on haartdat).
**Status:** Pre-registered, awaiting confirmation. **No data extracted yet.**
**Supera:** [step5_ardsnet_failure_report.md](../results/step5_ardsnet_failure_report.md) — piano A (BART static, 4 iterazioni v1-v4) fallito per treatment-confounder feedback strutturale, identificato come root cause. Cox-MSM time-varying è la risposta metodologica esatta.

---

## 1. Causal question

> In adult patients with sustained physiological Berlin moderate-severe ARDS during invasive mechanical ventilation, does sustained low tidal-volume ventilation (median TV per predicted body weight ≤ 6.5 mL/kg, applied as a time-varying exposure across the ICU stay) cause lower 28-day all-cause mortality compared to non-low ventilation, after accounting for time-varying severity (P/F ratio, PEEP, FiO2, lactate, vasopressor support, SOFA components, blood-gas derangement, organ failures) and informative censoring by ICU discharge?

Benchmark RCT (ARDSnet, Brower et al. NEJM 2000): ATE = **−8.8 pp absolute 28-day mortality** (31.0% vs 39.8%, p=0.007, n=861).
HR-scale conversion (approximate, exponentiating −0.118 cumulative hazard at 28d on baseline ~0.40 risk): **HR ≈ 0.75 [0.62, 0.92]** as a rough target band. Cox-MSM is the right estimator for HR scale.

---

## 2. Cohort definition (Berlin moderate-severe ARDS, sustained)

Re-use the cohort filter validated in v3 (`mimic-research-494219.mimic_dsi_traj.ards_analysis_dataset_v3`) but **extended to longitudinal time grain**:

- Adult ICU stays (age ≥ 18) on invasive mechanical ventilation > 24h total.
- ≥ 2 arterial blood gases with P/F ≤ 300 AND PEEP ≥ 5, separated by ≥ 1h and ≤ 24h, within the first 72h of invasive ventilation. **t0** = time of the second qualifying ABG.
- Primary cohort: P/F ≤ 200 at t0 (moderate-severe Berlin).
- Exclude prior cardiac arrest as cause of ARDS where flagged.

**Expected n primary cohort:** ~9.900 stay (per v3 figure 9.928 minus the few that don't survive ≥ 1 12h bin).

---

## 3. Time grain and follow-up

- **Primary analysis:** 12-hour bins. Bin index k = 0, 1, 2, … starting at t0.
- **Sensitivity:** 24-hour bins (daily). Same cohort, same exposure definition, same outcome.
- **Max follow-up horizon:** 28 days from t0 = **56 12h-bins** (or 28 1-day-bins for sensitivity).

Each subject contributes one row per (subject_id, bin_index) for k = 0 … min(death, discharge, day28) − 1. The row for the bin in which death occurs carries `event = 1`; all other rows `event = 0`. The row of the discharge bin (if discharge < d28) carries `dropout = 1` and the subject contributes no further rows.

---

## 4. Treatment definition (time-varying exposure)

For each 12h bin k of subject i, compute the median TV per predicted body weight observed inside that bin:

```
median_tv_pbw_ik = median(  TV(mL) / PBW(kg)  )   over all charted ventilator readings in [t0 + 12*k, t0 + 12*(k+1))
```

**Primary contrast — ARDSnet-like (clean, grey-censored):**
- `A_ik = 1` if `median_tv_pbw_ik ≤ 6.5`  (protective / low TV)
- `A_ik = 0` if `median_tv_pbw_ik ≥ 8.0`  (non-protective TV, ARDSnet-like high arm)
- bins with `6.5 < median_tv_pbw_ik < 8.0` are **person-bin censored** from the contrast (their weight drops from the outcome model; the subject is not removed from the cohort).
- bins with no ventilator readings carry-forward A_{i,k-1} (LOCF on treatment), recorded as a panel-quality metric.

Rationale: a clean ≤6.5 vs ≥8.0 contrast preserves the magnitude of the ARDSnet exposure separation (6 vs 12 mL/kg PBW in the trial). Diluting the comparator with grey 6.5–8.0 values would flatten the protective signal — exactly what Cox-MSM is supposed to be tested for recovering. Grey-as-control was rejected as primary because it conflates "non-low" with "high" and biases the contrast toward null.

**Sensitivity contrasts:**
- **S2a — pragmatic grey-as-control:** A=1 if ≤ 6.5; A=0 if > 6.5 (everything above is control). Tests how much of the primary effect survives when grey gets absorbed into the comparator.
- **S2b — extreme:** A=1 if ≤ 6.5; A=0 if ≥ 10.0. Person-bin censoring on 6.5 < x < 10.0. Tests the protective signal under a more aggressive separation (less ARDSnet-like, more "lowest tertile vs highest").

All three contrasts target the time-varying exposure: subjects can cross from A=1 to A=0 across bins (rescue / loosening) and vice versa, exactly the feedback pattern that broke BART v3.

---

## 5. Time-varying confounders (denominator of the stabilized weight)

For each bin k, both **current-bin** values and **previous-bin** (lag t−1) values enter the denominator of the IPTW. The numerator carries baseline only (sex, age, SOFA day-1, Charlson, chronic comorbidities).

### 5.1 Current bin (bin k)

Mandatory (extracted for every bin, no skipping):
- P/F ratio (lowest in bin)
- PEEP (median in bin)
- FiO2 (median in bin)
- Lactate (max in bin)
- Vasopressor active in bin (0/1; norepinephrine equivalent dose if available as numeric continuous covariate)
- SOFA components present in bin: resp, cardio, renal, hepatic, coag, CNS (sum or individual based on completeness)

Conditional (extracted if available; otherwise marker for missingness + median imputation, flagged in panel quality):
- pH / PaCO2 from ABG
- Creatinine OR AKI stage in bin
- Platelets / bilirubin

### 5.2 Lag (bin k−1) — explicit treatment-confounder feedback adjustment

These are the variables that, conditional on baseline only, would create the feedback loop that BART couldn't solve:

- `A_{t-1}`: previous bin's treatment indicator
- `P/F_{t-1}`: previous bin's P/F ratio
- `PEEP_{t-1}`, `FiO2_{t-1}`: previous-bin ventilator settings
- `vasopressor_{t-1}`
- `lactate_{t-1}`

For bin k=0 (first bin), lag values are set to baseline values from `cohort_df` (no lag yet).

### 5.3 Baseline (numerator + always-on adjustment)

From v3 cohort table:
- Age, sex, race
- SOFA day-1
- Charlson comorbidity index
- CHF, COPD, diabetes, CKD, cancer, severe liver
- Sepsis-3 flag
- Admit year (drift control)

---

## 6. Outcome and censoring

### 6.1 Death ascertainment hierarchy

For each subject we determine `dies_within_28d (0/1)` and, if 1, the time of death, using the following fallback chain — the **strongest available** source wins, and we record which one was used:

1. `mimiciv_hosp.patients.dod` (hospital-wide date of death, captures in-hospital AND post-discharge mortality via Massachusetts death registry linkage). This is the canonical source for 28-day mortality and is available for most subjects.
2. `deathtime` field on the admission record (in-hospital death timestamp; redundant with `dod` when both present).
3. ICU `outtime` + discharge disposition = "DIED" (ICU-only).
4. If none of the above are available before d28 AND the subject is discharged alive before d28 → **outcome unascertained**; subject is administratively censored at discharge bin and flagged `outcome_unascertained = 1`.

### 6.2 Per-row event and dropout fields

- `event_ik = 1` on the bin row that contains the death time (from the highest-strength source) if death occurs in [t0, t0 + 28d); `event_ik = 0` on every other row.
- `dropout_ik = 0` for all rows by default.
- `dropout_ik = 1` ONLY when the subject is administratively lost before d28 with no ascertainable outcome (chain step 4 above): unknown vital status, transfer to external facility without DOD link, etc. **Discharge alive with DOD-confirmed survival to d28 is NOT dropout** — it is complete follow-up.

### 6.3 Censoring window

- Fixed 28 days from t0 (matches ARDSnet primary endpoint).
- If still in ICU at d28: administrative censoring at d28 (no dropout, outcome known up to that point).
- If discharged alive before d28 AND DOD-confirmed survival to d28: rows truncated at the discharge bin BUT outcome ascertained (`event = 0`, `dropout = 0`).
- If discharged alive before d28 AND DOD shows death within 28d: rows truncated at the discharge bin, event=1 placed on the row where the death time falls within the bin window if still inside the panel; otherwise outcome ascertained at the end of the truncated panel.
- If discharged alive before d28 AND DOD missing: `dropout = 1` (informative censoring sensitivity, §7).

**Why fixed 28d, not discharge:** matches the trial endpoint exactly and uses MIMIC's `patients.dod` linkage, which captures most post-discharge mortality. Treating every discharge as a censoring event would be wrong here — `dod` makes most "discharge alive" rows fully ascertained.

---

## 7. Informative censoring weights (SENSITIVITY only, not primary)

A second `ipw::ipwtm(family="survival", type="cens")` fits censoring weights for the `dropout` event:

```
P(no informative loss by bin k | history) modeled as Cox PH with the same
numerator and denominator covariates as the treatment weight model.
```

**Primary analysis: censoring weights are NOT applied**, because most discharges have DOD-ascertained outcome (§6) — they are not informative censoring events. Activating censoring weights on a `dropout` indicator that is mostly zero would only inflate variance without correcting any real bias.

**Sensitivity S5 (re-purposed):** activate censoring weights `cox_msm.dropout_col = "dropout"`. Tests whether the residual cases of unascertained outcome (DOD-missing, transfers, etc.) introduce material informative selection. If S5 HR moves substantially vs primary, the DOD ascertainment chain is suspect and we re-extract.

Rationale for moving this OUT of primary: in haartdat the dropout WAS the informative censoring source (loss of CD4 measurement → loss of ascertainment); in MIMIC the equivalent is "DOD missing after discharge", a much rarer event. Wrong to copy-paste the haartdat setup verbatim.

Final weight per (subject, bin):
- Primary: `sw_treatment` only. Truncated at P99 (v0.10.0 default).
- Sensitivity S5: `sw_treatment * sw_censoring`. Truncated at P99.

---

## 8. Estimator and engine setup

- Library call: `odinresearch.estimate_longitudinal_msm_tv(...)`
- `outcome_model = "cox_survival"`
- `dropout_col = None` (primary; activated only in sensitivity S5)
- `truncate_weights_at_quantile = 0.99`
- `weight_family = "survival"` (the Cox PH exposure model — canonical for time-to-event treatment data)
- `panel_spec.bin_size_hours = 12` (primary) or `24` (sensitivity S1)
- `seed = 42`

Pre-flight gates required (both must pass before the estimator runs):
1. `POST /feasibility` — must NOT return `not_estimable`
2. `POST /panel/quality` — must NOT return RED

If either gate refuses, the result is "engine self-protected", documented as `step5_ardsnet_v4_gate_rejection.md`, and we re-extract or re-define before running Cox-MSM.

---

## 9. Pre-registered analyses

### 9.1 Primary (locked before extraction)

- Treatment: A=1 if median TV/PBW ≤ 6.5 in bin, A=0 if ≥ 8.0; grey 6.5–8.0 person-bin censored.
- Time grain: 12h bins.
- Outcome model: Cox-MSM with **treatment weights only** (no censoring weights — DOD-based ascertainment makes most discharges non-informative; see §7).
- Outcome ascertainment: `dod` hierarchy per §6.1.
- **Primary endpoint:** HR for 28-day all-cause mortality, cluster-robust IC95 on log(HR), reported on HR scale as `HR x.xx [yy, zz]`.

### 9.2 Sensitivity (locked, all pre-registered)

- **S1 — daily bins:** 24h bins, same primary contrast and weights.
- **S2a — pragmatic grey-as-control:** A=1 if ≤ 6.5; A=0 if > 6.5 (grey absorbed into control).
- **S2b — extreme contrast:** A=1 if ≤ 6.5; A=0 if ≥ 10.0; grey 6.5–10.0 person-bin censored.
- **S3 — weight truncation:** P95 vs P99 (P99 is primary). Robustness to extreme weights.
- **S4 — e-value on HR scale:** minimum unmeasured-confounder strength that would shift the IC95 to cross 1.
- **S5 — censoring weights ON:** activate `dropout_col = "dropout"` (informative censoring for DOD-missing/transfer cases per §7). Tests whether residual ascertainment loss matters.
- **S6 — DOD-only ascertainment:** restrict cohort to subjects with non-null `patients.dod` OR confirmed alive at d28 from a strong source. Drops subjects with weak ascertainment entirely; tests S5 from the opposite direction (cohort restriction vs weighting).

### 9.3 Stopping rules and falsification

This is a **falsification test of the engine on a known RCT effect**, not a search for a positive finding:

- **Pass** = primary HR IC95 contains the ARDSnet HR band ~0.75 [0.62, 0.92]; direction protective; both gates GREEN/YELLOW.
- **Conditional pass** = primary HR < 1.0, IC95 upper < 1.0, but point estimate outside [0.62, 0.92]. Report as "direction recovered, magnitude differs — discuss why MIMIC ≠ trial setting".
- **Fail** = primary HR ≥ 1.0 OR IC95 upper ≥ 1.0 OR positivity violations in diagnostics. Engine recovers ARDSnet only via methodological extension beyond v0.10.0 — document and stop.
- **Refusal** = panel/quality or feasibility gate returns RED. Treat as "engine self-protected on this cohort definition", document, and consider cohort widening (longer follow-up, looser inclusion) **only if pre-registered before re-run**.

No analytical decision (covariate set, truncation level, time grain) gets changed after seeing the primary number. Any post-hoc change is reported as exploratory in the results doc.

---

## 10. Deliverables

1. SQL query → `bart_validation/sql/step5_ardsnet_v4_extract.sql`
2. Long-panel CSV → `bart_validation/data/mimic_ards_panel_v4.csv`
3. Python run script → `bart_validation/scripts/run_step5_ardsnet_v4.py`
4. Panel quality + feasibility gate reports (JSON) → `bart_validation/results/step5_ardsnet_v4_gates.json`
5. Final results report → `bart_validation/results/step5_ardsnet_v4_results.md`
6. Pre-registered signature: this file, frozen at `git rev-parse HEAD` after commit.

---

## 11. Sign-off

- [ ] Cohort definition (§2) confirmed
- [ ] Treatment contrast (§4, primary + sensitivity) confirmed
- [ ] Time-varying confounder set (§5) confirmed
- [ ] Censoring rules (§6) confirmed
- [ ] Censoring weights (§7) confirmed
- [ ] Engine setup (§8) confirmed
- [ ] Stopping rules (§9.3) confirmed

Once signed, this file is committed and frozen. The SQL extraction proceeds against the locked spec.
