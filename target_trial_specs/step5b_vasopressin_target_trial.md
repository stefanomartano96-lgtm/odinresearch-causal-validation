# Step 5b VASST -- Target trial specification (pre-registered, lightweight)

**Data:** 2026-05-19
**Engine:** OdinResearch v0.10.0-mvp (Cox-MSM time-varying paper-grade su haartdat).
**Status:** Pre-registered, awaiting sign-off. **No data extracted yet.**
**Supera:** [step5_ardsnet_v4_documented_fail.md](../../.claude/projects/...) — ARDSnet su MIMIC confirmed non-recoverable via observational (confounding by indication). VASST è scelto come benchmark cleaner.

---

## 1. Causal question

> In adult ICU patients with sustained septic shock requiring norepinephrine, does adding vasopressin (as a time-varying add-on exposure) cause different 28-day all-cause mortality compared to norepinephrine alone, after accounting for severity of shock (norepi dose, lactate, MAP, SOFA-CV), baseline organ failure, and time-varying physiological state?

Benchmark RCT (VASST, Russell et al. NEJM 2008, n=778; VANISH, Gordon et al. JAMA 2016, n=409):

- VASST: 28d mortality 35.4% vs 39.3% (vaso vs norepi-only). HR ~0.92 [0.78, 1.09]. **Not statistically significant.**
- VANISH: HR 1.04 [0.83, 1.30]. **Not statistically significant.**

This is intentionally a **null/small-effect benchmark**. The pre-registered question is whether Cox-MSM on MIMIC recovers an HR that is **statistically consistent with the trial estimates** (IC95 overlaps with [0.78, 1.30]), NOT whether it finds a significant effect. Recovering "no effect" correctly is a stronger validation than recovering a known effect — it's harder to do by accident.

---

## 2. Cohort

- Adult ICU stays (age >= 18) with sepsis-3 flag (mimic-derived).
- Norepinephrine started during the ICU stay (any infusion start in `mimiciv_3_1_derived.norepinephrine_equivalent_dose`).
- **t0** = time of first norepinephrine infusion start in the ICU stay.
- Persistent shock filter: norepi infusion >= 4h within first 24h of t0 (eliminates transient pressor use).
- Cohort source: build fresh, NOT from any existing v3/v4 ARDS table (different population). Target n: 8k–15k stays.

Exclusions:
- Norepi started > 48h after ICU admission (excludes "weaning down" or transient use).
- Death within first 6h of t0 (uninformative for time-varying analysis — no observation window).

---

## 3. Time grain and follow-up

- **Primary:** 6-hour bins (vasopressin add-on decision is faster than TV titration in ARDS).
- **Sensitivity S1:** 12-hour bins.
- **Max follow-up:** 28 days from t0 = 112 6h-bins (or 56 12h-bins for S1).

Trim: subject contributes one row per (subject, bin_index) for k = 0 ... min(death_bin, MAX_BIN-1).
Survivors at 28d keep all bins (post-discharge bins have NULL covariates, fine).

---

## 4. Treatment definition (time-varying)

For each 6h bin k:
- `A_ik = 1` if vasopressin infusion is active (rate > 0) at any point during the bin
- `A_ik = 0` otherwise (norepi-only)

Active vasopressin = `inputevents.itemid` in (222315 = Vasopressin) OR `vasoactive_agent.vasopressin > 0` (if derived table available). Verify which one is canonical for the cohort during the SQL exploration step.

This is a one-shot **initiation** trial in the time-varying sense: subjects almost always go from A=0 to A=1 once and stay there. Withdrawals are rare. We use `type="first"` in ipwtm (matches haartdat setup).

---

## 5. Time-varying confounders (denominator)

### Current bin
- Norepi dose (mcg/kg/min, max in bin) — primary driver of add-on decision
- Lactate (max in bin)
- MAP (mean arterial pressure, lowest in bin)
- SOFA cardiovascular score per bin (if derivable from inputs+MAP)
- pH (lowest in bin, from arterial gas)

### Lag (k-1)
- A_{t-1}, norepi_dose_{t-1}, lactate_{t-1}, MAP_{t-1}

### Baseline (numerator + always-on adjust)
- Age, sex, race
- SOFA day-1 (total)
- Charlson comorbidity
- Sepsis source (pulmonary/abdominal/urinary/other if available)
- CHF, CKD, diabetes, cancer, severe liver
- Admit year

---

## 6. Outcome and censoring

Identical to v4 (§6 in step5_ardsnet_v4_target_trial.md):
- Death ascertainment hierarchy: `patients.dod` > `admissions.deathtime` > `hospital_expire_flag` > unascertained.
- `event = 1` on bin containing death within [t0, t0+28d).
- `dropout = 0` always in primary (DOD-null = alive convention).
- Fixed 28d window.

---

## 7. Engine setup

- `outcome_model = "cox_survival"`
- `dropout_col = None` (no censoring weights in primary)
- `truncate_weights_at_quantile = 0.99`
- `weight_family = "survival"`
- bin_size_hours = 6
- seed = 42

Pre-flight: panel quality gate on the new panel BEFORE Cox-MSM. RED → re-extract, GREEN/YELLOW → proceed.

---

## 8. Pre-registered analyses

### Primary

Cox-MSM with treatment weights only on the 6h panel. Endpoint HR with cluster-robust IC95.

### Sensitivity (locked)

- **S1 — 12h bins**: same contrast, looser time grain. Test grain sensitivity.
- **S2 — early-only**: restrict to vasopressin added within first 24h of t0 (classic "early add-on" decision). Cleaner subset.
- **S3 — weight truncation P95 vs P99**: robustness.
- **S4 — e-value**: minimum unmeasured-confounder strength to shift IC95 across 1.0.

---

## 9. Stopping rules (falsifiable, locked before extraction)

- **Pass** = Cox-MSM HR IC95 **overlaps with** the trial IC95 [0.78, 1.30]. Recovers "no effect" correctly.
- **Conditional pass** = HR point estimate in [0.85, 1.15] but our IC95 narrower than trial range. Acceptable.
- **Fail-protective** = HR IC95 entirely < 0.80 (claims a protective effect not in the trial).
- **Fail-harmful** = HR IC95 entirely > 1.20 (claims harm not in the trial).
- **Refusal** = panel quality RED.

No analytical decision changes after seeing primary number.

---

## 10. Deliverables

1. SQL: `bart_validation/sql/step5b_vasopressin_extract.sql`
2. CSV: `bart_validation/data/mimic_vasopressin_panel_v1.csv`
3. Scripts: `bart_validation/scripts/run_step5b_vasopressin_gate.py`, `_cox.py`, `_cox_s2.py`
4. Results: `bart_validation/results/step5b_vasopressin_*.json` + `step5b_vasopressin_results.md`

---

## 11. Sign-off

- [ ] §1–§9 confirmed

Once signed, frozen.
