# NHANES static-treatment validation — v1 (frozen)

**Engine:** OdinResearch Orchestrator v0.10.0 (BART T-learner via R `dbarts`)
**Freeze date:** 2026-05-19
**Scope:** Static-treatment causal-inference benchmarks on NHANES cycles E–H
(2007–2014) with NDI mortality follow-up through 31 December 2019, plus
two canonical calibration sets (IHDP semi-synthetic, LaLonde NSW RCT) and
one parallel IPW + bootstrap triangulation run.

**Status:** Frozen as the validation reference for the engine's static
estimator. New benchmarks added after this freeze constitute v2.

---

## 0. Behavioral framing (4-quadrant, plus pre-estimation refusal and triangulation)

This validation series documents engine behavior across four observational
patterns rather than a binary pass/fail tally:

1. **Confounding-by-indication debias when the target trial is emulable** —
   the BART T-learner inverts the naive apparent-harm signal toward the
   trial-consistent protective direction (lipid-lowering, antihypertensive,
   smoking cessation, ACE-inhibitor, metformin).
2. **Null-effect recovery when the target trial is null** — for primary-
   prevention aspirin, where the contemporary trials ASPREE and ARRIVE
   report an effective null effect, the engine recovers a CI that contains
   zero rather than fabricating a protective signal (this is the second
   behavior pattern, conceptually distinct from `(1)`).
3. **Interpretable structural failure when key confounders are absent** —
   for post-MI beta-blockade and HF MRA, NHANES survey questionnaires do
   not capture the prescribing-decision covariates (ejection fraction, MI
   subtype, revascularization, NYHA class, serum potassium), and the
   engine reports the observed estimate honestly rather than the
   trial-consistent estimate.
4. **Pre-estimation refusal when positivity / sample-size is violated** —
   for SGLT2-inhibitors, the FDA approval dates 2013–2014 leave only
   cycle-H partial coverage; the engine's pre-registered cohort-minimum
   gate triggers and refuses to estimate rather than fitting a BART model
   on n_treated = 4.

**Wording.** The engine is validated for observational research
benchmarking. It is not validated for clinical use.

---

## 1. Unified taxonomy table

Rows are ordered by behavioral category (calibration → strong pass →
compatible/borderline → overshoot → underpowered → structural fail →
refusal → triangulation), not by intervention.

| # | Benchmark | n | Treated arm | BART ATE [95% CI] | Naive ATE | Literature reference | Category |
|---|-----------|---|-------------|-------------------|-----------|---------------------|----------|
| 1 | **IHDP** (Hill 2011, 100 reps) | n=747 per rep | — | Std. PEHE 0.22 [0.12, 0.36] | — | Paper-grade band [0.20, 0.25] (Hill 2011; Shalit et al. 2017; Künzel et al. 2019) | **Calibration / reference-match** |
| 2 | **LaLonde NSW RCT** | 445 | 185 | ATE \$1,637 [\$452, \$2,963] | — | Trial benchmark \$1,794 (Dehejia & Wahba 1999) | **Calibration / reference-match** |
| 3 | **Smoking cessation** | 7,532 | — | −3.20 pp [−5.13, −1.34] | +4.35 pp | Doll & Peto 2004; US Surgeon General 2014 | **Strong pass** |
| 4 | **ACE-i in HTN** | 7,512 | 2,675 | −1.49 pp [−2.96, −0.03] | −0.64 pp | HOPE 2000; ALLHAT 2002 | **Strong pass** |
| 5 | **Aspirin in primary prevention** (age 50–69, no prior CVD) | 6,679 | 109 | +0.36 pp [−2.75, +5.73] | +1.06 pp | ASPREE 2018; ARRIVE 2018 (null effect expected) | **Strong pass (null recovery)** |
| 6 | **Statin v1** (cycle H) | 1,381 | 1,101 | −3.51 pp [−9.63, +1.80] | +2.99 pp | HOPE-3 2016; JUPITER 2008; CTT meta 2010 | **Compatible / borderline** |
| 7 | **Statin pooled all-cause** (cycles E–H) | 5,220 | — | −1.32 pp [−4.69, +1.70] | — | CTT meta 2010 | **Compatible / borderline** |
| 8 | **HTN antihypertensive** (general) | 6,865 | — | −3.21 pp [−6.99, +0.36] | +2.44 pp | SPRINT 2015; ALLHAT 2002 | **Compatible / borderline** |
| 9 | **Statin pooled CV-specific** (cycles E–H) | 5,220 | — | +0.46 pp [−1.30, +1.89] | — | CTT meta 2010 (CV-death subset) | **Compatible / borderline** |
| 10 | **ACE-i in CKD** (eGFR < 60) | 1,298 | 498 | −7.30 pp [−11.71, −2.84] | −7.67 pp | RENAAL 2001; IDNT 2001; AASK 2002 (literature ATE [−2, −5]) | **Overshoot / high baseline-risk subgroup** |
| 11 | **Metformin in T2DM** | 2,734 | 1,477 | −8.77 pp [−11.42, −6.18] | −12.31 pp | UKPDS-34 1998 (literature ATE [−3, −8]) | **Overshoot / high baseline-risk subgroup** |
| 12 | **Statin in CKD** (eGFR < 60) | 880 | 786 (no-statin: 94) | −4.05 pp [−16.08, +6.62] | +0.90 pp | SHARP 2011 (literature ATE [−1, −3]) | **Direction-compatible / underpowered** |
| 13 | **BB post-MI** | 938 | — | +0.89 pp [−4.59, +6.37] | +4.53 pp | BHAT 1982; Freemantle meta 1999 (literature ATE [−2, −5]) | **Structural fail (key confounders absent)** |
| 14 | **MRA in HF** | 731 | 66 | +8.79 pp [−3.26, +20.64] | +11.77 pp | RALES 1999; EPHESUS 2003; EMPHASIS-HF 2011 (literature ATE [−2, −6]) | **Structural fail (key confounders absent)** |
| 15 | **SGLT2-i in T2DM** | 2,734 / treated = 4 | 4 | _engine refuses pre-estimation_ | −15.09 pp (naive, not interpretable) | EMPA-REG 2015; CANVAS 2017; DECLARE 2019; DAPA-CKD 2020 | **Pre-estimation refusal** |
| 16 | **Statin v1 IPW + bootstrap** (triangulation) | 1,381 | 1,101 | IPW ATE −5.16 pp [−12.55, +1.14] (bootstrap, 1,000 resamples) | — | BART comparator: −3.51 pp [−9.63, +1.80] | **Triangulation** — direction-match + CI overlap |

---

## 2. Per-benchmark detail

### 2.1 IHDP (Hill 2011)

- **Treatment definition.** Binary, fixed at baseline (Hill 2011 specification).
- **Outcome.** Continuous (simulated cognitive score response surface; non-linear ground truth).
- **Covariates.** 25 confounders per the Hill 2011 specification.
- **Source replicas.** 100 realizations of the semi-synthetic dataset.
- **Engine output.** Standardized PEHE median 0.22, 95% bootstrap CI [0.12, 0.36], underlying PEHE_raw median 0.72 with CI [0.33, 8.3].
- **Reference.** Hill (2011) J Comput Graph Stat 20(1): 217–240; Shalit et al. (2017) ICML; Künzel et al. (2019) PNAS 116(10): 4156–4165.
- **Category.** Calibration / reference-match — within published paper-grade band.

### 2.2 LaLonde NSW RCT

- **Treatment definition.** Binary, NSW job-training program assignment (randomized).
- **Outcome.** Earnings in US$ in 1978.
- **Covariates.** Age, education, race/ethnicity, marital status, no-degree indicator, 1974 and 1975 earnings.
- **Cohort.** N=445 (treated 185 / control 260), Dehejia-Wahba (1999) construction.
- **Engine output.** Posterior median ATE = \$1,637, 95% CI [\$452, \$2,963].
- **Reference.** LaLonde (1986) Am Econ Rev 76(4): 604–620; Dehejia & Wahba (1999) JASA 94(448): 1053–1062 (trial benchmark \$1,794).
- **Category.** Calibration / reference-match — within CI, direction-match, rel. error −8.2%.

### 2.3 Smoking cessation (NHANES E–H pooled)

- **Treatment definition.** Ever-smoker who quit before NHANES interview (SMQ020 = 1 ∧ SMQ040 ≠ 1) vs current smoker (SMQ020 = 1 ∧ SMQ040 = 1).
- **Outcome window.** 5-year all-cause mortality from NDI follow-up (PERMTH_INT ≤ 60).
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, diabetes, hypertension.
- **Cycles.** E (2007–08), F (2009–10), G (2011–12), H (2013–14).
- **Engine output.** BART ATE = −3.20 pp, 95% CI [−5.13, −1.34], naive +4.35 pp.
- **Reference.** Doll & Peto (2004) BMJ 328: 1519; US Surgeon General 2014 Health Consequences of Smoking — 50 Years of Progress.
- **Category.** Strong pass — CI excludes null, magnitude within plausible literature range, naive sign reversal.

### 2.4 ACE-inhibitor in hypertension (NHANES E–H pooled)

- **Treatment definition.** Any ACE-i in NHANES RXQ_RX prescription file (LISINOPRIL | ENALAPRIL | RAMIPRIL | CAPTOPRIL | BENAZEPRIL | FOSINOPRIL | QUINAPRIL | PERINDOPRIL | MOEXIPRIL | TRANDOLAPRIL).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes.
- **Cycles.** E–H.
- **Cohort.** Age ≥ 40 with self-reported hypertension diagnosis (BPQ020 = 1).
- **Engine output.** BART ATE = −1.49 pp, 95% CI [−2.96, −0.03], naive −0.64 pp.
- **Reference.** HOPE (Lancet 2000); ALLHAT (JAMA 2002 lisinopril arm).
- **Category.** Strong pass — CI excludes null, magnitude within literature range [−1, −3].

### 2.5 Aspirin in primary cardiovascular prevention (NHANES E–H pooled)

- **Treatment definition.** Aspirin in NHANES RXQ_RX (`grepl("ASPIRIN", RXDDRUG)`).
- **Outcome window.** 5-year all-cause and CV-specific mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes, hypertension.
- **Cycles.** E–H.
- **Cohort.** Age 50–69 with NO prior MI (MCQ160E ≠ 1), no prior stroke (MCQ160F ≠ 1), no prior CHD (MCQ160C ≠ 1).
- **Engine output.** All-cause BART ATE = +0.36 pp, 95% CI [−2.75, +5.73], naive +1.06 pp.
- **Reference.** ASPREE (NEJM 2018, McNeil et al.) HR 1.01; ARRIVE (Lancet 2018, Gaziano et al.) HR 0.96 — effectively null in low-risk primary prevention.
- **Category.** Strong pass (null recovery) — CI contains zero, consistent with the contemporary trial null expectation; the engine is not fabricating a protective signal.

### 2.6 Statin v1 (cycle H 2013–14)

- **Treatment definition.** Currently taking cholesterol-lowering medication (BPQ100D = 1).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes.
- **Cycle.** H only.
- **Cohort.** Age ≥ 40 with BPQ100D non-missing (n = 1,381; statin = 1,101 / no-statin = 280; deaths = 171).
- **Engine output.** BART ATE = −3.51 pp, 95% CI [−9.63, +1.80], naive +2.99 pp.
- **Reference.** HOPE-3 (NEJM 2016, Yusuf et al.); JUPITER (NEJM 2008, Ridker et al.); CTT meta (Lancet 2010, Cholesterol Treatment Trialists').
- **Category.** Compatible / borderline — direction recovered (naive +2.99 → adjusted −3.51), CI brushes null on protective side, magnitude consistent with literature [−1.5, −3] but imprecise.

### 2.7 Statin v2 pooled all-cause (cycles E–H)

- **Treatment definition.** As 2.6.
- **Outcome window.** 5-year all-cause mortality.
- **Cycles.** E–H pooled to increase power (n = 5,220).
- **Engine output.** BART ATE = −1.32 pp, 95% CI [−4.69, +1.70].
- **Category.** Compatible / borderline — same direction as v1, narrower CI, magnitude pulled toward null on pooling (cycle-heterogeneity attenuation).

### 2.8 HTN antihypertensive (NHANES E–H pooled)

- **Treatment definition.** Currently taking medication for high blood pressure (BPQ050A = 1).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes.
- **Cycles.** E–H.
- **Engine output.** BART ATE = −3.21 pp, 95% CI [−6.99, +0.36], naive +2.44 pp.
- **Reference.** SPRINT (NEJM 2015) intensive vs standard SBP target HR 0.73 for primary composite; ALLHAT (JAMA 2002) all-cause mortality null among first-line antihypertensives.
- **Category.** Compatible / borderline — direction recovered, CI brushes null on protective side; the SPRINT comparator is an intensive-vs-standard contrast and not directly comparable to the binary on-treatment vs off-treatment NHANES emulation.

### 2.9 Statin v2 pooled CV-specific (cycles E–H)

- **Treatment definition.** As 2.6.
- **Outcome window.** 5-year cardiovascular mortality (UCOD_LEADING in NCHS codes 1 = heart and 5 = cerebrovascular).
- **Cycles.** E–H pooled.
- **Engine output.** BART ATE = +0.46 pp, 95% CI [−1.30, +1.89].
- **Reference.** CTT meta 2010 CV-mortality subset (expected literature ATE [−0.5, −1.5] at 5 years).
- **Category.** Compatible / borderline — CI contains zero, point estimate trivially positive but well within the null band; consistent with a small-effect CV-specific endpoint over 5 years on a survey-mixed population.

### 2.10 ACE-inhibitor in CKD (eGFR < 60, NHANES E–H pooled)

- **Treatment definition.** Any ACE-i in NHANES RXQ_RX (as 2.4).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes, eGFR (CKD-EPI 2021 race-free from LBXSCR).
- **Cycles.** E–H.
- **Cohort.** Age ≥ 40 with HTN diagnosis (BPQ020 = 1) AND eGFR < 60 mL/min/1.73 m².
- **Engine output.** BART ATE = −7.30 pp, 95% CI [−11.71, −2.84], naive −7.67 pp; deaths_ac = 335; deaths_cv = 139.
- **Reference.** RENAAL (NEJM 2001, Brenner et al.); IDNT (NEJM 2001, Lewis et al.); AASK (NEJM 2002, Wright et al.) — pooled literature ATE [−2, −5] pp on 5-year mortality in CKD.
- **Interpretation.** Direction recovered; magnitude stronger than literature, plausibly because the CKD subgroup has higher baseline mortality risk, increasing absolute risk differences for a relatively constant relative effect. Residual selection via specialist-access channels (CKD patients see nephrology and receive ACE-i preferentially) cannot be excluded.
- **Category.** Overshoot / high baseline-risk subgroup.

### 2.11 Metformin in T2DM (NHANES E–H pooled)

- **Treatment definition.** Metformin in NHANES RXQ_RX (`grepl("METFORMIN", RXDDRUG)`).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, hypertension.
- **Cycles.** E–H.
- **Cohort.** Age ≥ 40 with diabetes diagnosis (DIQ010 = 1).
- **Engine output.** BART ATE = −8.77 pp, 95% CI [−11.42, −6.18], naive −12.31 pp.
- **Reference.** UKPDS-34 (Lancet 1998) metformin vs conventional in obese T2DM HR 0.64 all-cause mortality; subsequent observational meta-analyses HR 0.6–0.8.
- **Interpretation.** Direction recovered; magnitude stronger than the literature range [−3, −8] pp expected at 5 years, plausibly because (i) T2DM cohort baseline mortality is high, amplifying absolute risk differences; (ii) NHANES non-metformin diabetics include both newly diagnosed (mild) and treatment-intolerant (sicker) patients, generating residual confounding by indication that does not fully cancel.
- **Category.** Overshoot / high baseline-risk subgroup.

### 2.12 Statin in CKD (eGFR < 60, NHANES E–H pooled)

- **Treatment definition.** Currently taking cholesterol-lowering medication (BPQ100D = 1).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes, hypertension, eGFR.
- **Cycles.** E–H.
- **Cohort.** Age ≥ 40 with eGFR < 60 mL/min/1.73 m².
- **Cohort details.** n = 880 (statin = 786, no-statin = 94, deaths = 213).
- **Engine output.** BART ATE = −4.05 pp, 95% CI [−16.08, +6.62], naive +0.90 pp.
- **Reference.** SHARP (Lancet 2011, Baigent et al.) simvastatin + ezetimibe in CKD; expected literature ATE [−1, −3] pp at 5 years.
- **Interpretation.** Direction recovered (naive null → adjusted protective), CI overlaps the literature range, but the no-statin control arm is small (n = 94 of 880), driving the wide 95% CI [−16, +7]. This is an information-poor cell of the joint distribution rather than a substantive disagreement with the literature.
- **Category.** Direction-compatible / underpowered.

### 2.13 BB post-MI (NHANES E–H pooled)

- **Treatment definition.** Currently taking beta-blocker (BPQ050A = 1 with subsequent prescription evidence) intersected with prior MI (MCQ160E = 1).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes.
- **Cycles.** E–H.
- **Cohort.** n = 938.
- **Engine output.** BART ATE = +0.89 pp, 95% CI [−4.59, +6.37], naive +4.53 pp.
- **Reference.** BHAT (JAMA 1982); Freemantle meta (BMJ 1999); literature ATE [−2, −5] pp at 5 years post-MI.
- **Interpretation.** Structural failure to recover the trial-consistent protective direction. NHANES survey covariates do not capture ejection fraction, MI subtype (STEMI/NSTEMI), revascularization status (PCI vs CABG vs medical), or contraindications (asthma, severe bradycardia) — the exact covariates that drive the real-world beta-blocker prescribing decision in post-MI clinic. The CI [−4.59, +6.37] includes the literature range only at its extreme protective tail. The engine is reporting honestly that the data cannot identify the effect, not that the effect does not exist.
- **Category.** Structural fail (key confounders absent).

### 2.14 MRA in HF (NHANES E–H pooled)

- **Treatment definition.** Spironolactone or eplerenone in NHANES RXQ_RX (`grepl("SPIRONOLACTONE|EPLERENONE", RXDDRUG)`).
- **Outcome window.** 5-year all-cause and CV-specific mortality.
- **Covariates.** Age, sex, race/ethnicity, BMI, SBP, total cholesterol, HDL, smoking, diabetes, hypertension, prior MI.
- **Cycles.** E–H.
- **Cohort.** Age ≥ 40 with self-reported congestive HF (MCQ160B = 1); n = 731 (MRA = 66 / no-MRA = 665; deaths_ac = 254 / deaths_cv = 115).
- **Engine output.** BART ATE = +8.79 pp, 95% CI [−3.26, +20.64], naive +11.77 pp.
- **Reference.** RALES (NEJM 1999, Pitt et al.) spironolactone in NYHA III–IV HFrEF HR 0.70; EPHESUS (NEJM 2003, Pitt et al.) eplerenone post-MI HF HR 0.85; EMPHASIS-HF (NEJM 2011, Zannad et al.) eplerenone NYHA II HFrEF HR 0.76; literature ATE [−2, −6] pp at 5 years.
- **Interpretation.** Structural failure with the SAME mechanism as 2.13. MRA prescribing in real-world HF clinic is driven by NYHA functional class, ejection-fraction-reduced subtype (HFrEF vs HFpEF), serum potassium and creatinine, and ACC/AHA stage — none of which is captured by NHANES MCQ160B (a binary "ever told had CHF" item). MRA-treated patients in NHANES are systematically NYHA III–IV HFrEF — the sickest HF subgroup, with the highest 5-year mortality. The engine reports the observed pattern (treated arm has higher absolute mortality) honestly. This is the second instance of the same structural failure pattern, supporting the claim that the failure mode is identifiable as "missing prescribing-decision confounders" rather than as random noise.
- **Category.** Structural fail (key confounders absent).

### 2.15 SGLT2-inhibitor in T2DM (NHANES E–H pooled)

- **Treatment definition.** SGLT2-i in NHANES RXQ_RX (`grepl("CANAGLIFLOZIN|DAPAGLIFLOZIN|EMPAGLIFLOZIN|ERTUGLIFLOZIN", RXDDRUG)`).
- **Outcome window.** 5-year all-cause mortality.
- **Covariates.** As 2.11.
- **Cycles.** E–H. SGLT2-i counts per cycle: E = 0; F = 0; G = 0; H = 5 (canagliflozin FDA Mar 2013; dapagliflozin FDA Jan 2014; empagliflozin FDA Aug 2014).
- **Cohort.** Diabetes (DIQ010 = 1), age ≥ 40. After filter: n_treated = 4, n_control = 2,730.
- **Engine output.** **Pre-estimation refusal.** The engine's pre-registered cohort-minimum gate triggers (n_treated < 20 minimum threshold for a stable BART T-learner CATE distribution). No BART model is fit; no ATE is reported. The naive risk difference of −15.09 pp on n_treated = 4 is reported in the log purely as a diagnostic and is not interpretable.
- **Reference.** EMPA-REG OUTCOME (NEJM 2015, Zinman et al.); CANVAS (NEJM 2017, Neal et al.); DECLARE-TIMI 58 (NEJM 2019, Wiviott et al.); DAPA-CKD (NEJM 2020, Heerspink et al.).
- **Category.** Pre-estimation refusal. This is the first demonstration in the present validation set that the engine's static-cohort positivity / sample-size gate triggers on real data; the companion ICU paper documents two analogous time-varying refusals (SOAP II eICU dopamine and ARDSnet cross-dataset).

### 2.16 Statin v1 IPW + bootstrap triangulation

- **Treatment definition + cohort + covariates.** As 2.6.
- **Comparator.** IPW with logistic propensity score on the same covariate set; stabilized weights with 1%/99% quantile trim; marginal outcome contrast E[Y|T=1] − E[Y|T=0] under the IPW weights; bootstrap 95% CI (percentile method) over 1,000 resamples.
- **IPW output.** ATE = −5.16 pp, 95% bootstrap CI [−12.55, +1.14].
- **BART primary output (2.6 reproduced).** ATE = −3.51 pp, 95% posterior CI [−9.63, +1.80].
- **Triangulation criterion.** Direction-match (both protective) AND CI overlap of the BART posterior with the IPW bootstrap CI — both satisfied.
- **Diagnostics.** Propensity-score overlap is asymmetric (treated 5th percentile PS = 0.524, control 5th percentile PS = 0.204) but the 99th-percentile stabilized weight is 3.4 (well within stability range; outliers trimmed). The IPW point estimate is more extreme on the protective side than the BART point estimate; this 1.6-pp difference is within the half-width of either CI and is consistent with the asymmetric PS distribution.
- **Category.** Triangulation — supports the BART primary inference.

---

## 3. Behavioral summary

| Behavioral category | Count | Interventions involved |
|---------------------|-------|------------------------|
| Calibration / reference-match | 2 | IHDP, LaLonde NSW |
| Strong pass | 3 | Smoking cessation, ACE-i HTN, Aspirin (null recovery) |
| Compatible / borderline | 4 | Statin v1, Statin v2 all-cause, HTN, Statin v2 CV-specific |
| Overshoot / high baseline-risk subgroup | 2 | ACE-i in CKD, Metformin in T2DM |
| Direction-compatible / underpowered | 1 | Statin in CKD |
| Structural fail (key confounders absent) | 2 | BB post-MI, MRA in HF (same mechanism, replicated) |
| Pre-estimation refusal | 1 | SGLT2-i in T2DM (n_treated = 4) |
| Triangulation | 1 | Statin v1 BART vs IPW |
| **Total** | **16** | — |

The two structural failures share the same mechanism: NHANES survey covariates do not capture the prescribing-decision covariates (EF, MI subtype, revascularization status in 2.13; NYHA class, EF subtype, serum K⁺ and creatinine in 2.14). The engine reports the observed pattern honestly rather than fabricating a protective signal. The replication of the failure pattern across two distinct cardiology interventions on independent NHANES cohort subsets strengthens the claim that this is an identifiable failure mode rather than an artifact of one specific dataset.

---

## 4. Engine specification at freeze

- **Orchestrator:** OdinResearch v0.10.0 (commit 61d30c8, tag v0.10.0-mvp).
- **Primary estimator:** BART T-learner via R `dbarts` 0.9-x (subprocess-isolated through `_entry.py`; rpy2 < 3.6 in the executors module only).
- **IPW comparator:** logistic propensity score with stabilized weights, percentile bootstrap CI (1,000 resamples), implemented as `nhanes_statin_ipw_v1.R`.
- **Calibration suite:** `step1_ihdp_sanity_report.md` plus `lalonde_dbarts.csv` (per-subject) and per-benchmark `nhanes_*_v1_log.txt`.
- **Pre-registered target-trial documents:** committed under `bart_validation/target_trials/` (frozen before each cohort extraction).
- **Pre-estimation gates active in this validation series:** cohort-minimum (n_treated ≥ 20 for static BART), panel-quality (single-row-per-subject static), positivity diagnostic (propensity-score overlap visual + 99th-percentile weight inspection).

---

## 5. Wording disclaimer

The OdinResearch v0.10.0 engine is **validated for observational research benchmarking only**. It is **not validated for clinical use** and is **not a regulated medical device**. The benchmark results documented in this freeze refer to engine behavior on a contemporary US household-survey cohort (NHANES) plus two canonical methods-validation sets (IHDP, LaLonde NSW). Effect estimates herein should not be used to inform individual-level clinical decisions; they are illustrative of engine behavior across well-anchored target-trial-emulation tasks.

---

## 6. Underlying artifacts

All numbers in this document are reproducible from the following files in `bart_validation/results/`:

- IHDP: `step1_ihdp_sanity_report.md`, `dbarts_full_n100.csv`, `dbarts_tlearner_full_n100.csv`
- LaLonde: `lalonde_dbarts.csv`
- Smoking cessation: `nhanes_smoking_v1.csv`, `nhanes_smoking_v1_log.txt`
- ACE-i HTN: `nhanes_acei_v1.csv`, `nhanes_acei_v1_log.txt`
- Aspirin primary prev.: `nhanes_aspirin_primary_v1.csv`, `nhanes_aspirin_primary_v1_log.txt`
- Statin v1: `nhanes_statin_v1.csv`, `nhanes_statin_v1_log.txt`
- Statin v2 pooled: `nhanes_statin_v2_pooled.csv`, `nhanes_statin_v2_pooled_log.txt`
- HTN antihypertensive: `nhanes_htn_v1.csv`, `nhanes_htn_v1_log.txt`
- ACE-i in CKD: `nhanes_acei_ckd_v1.csv`, `nhanes_acei_ckd_v1_log.txt`
- Metformin: `nhanes_metformin_v1.csv`, `nhanes_metformin_v1_log.txt`
- Statin in CKD: `nhanes_statin_ckd_v1.csv`, `nhanes_statin_ckd_v1_log.txt`
- BB post-MI: `nhanes_bb_postmi_v1.csv`, `nhanes_bb_postmi_v1_log.txt`
- MRA in HF: `nhanes_mra_hf_v1.csv`, `nhanes_mra_hf_v1_log.txt`
- SGLT2-i: `nhanes_sglt2_v1_log.txt` (refusal — no per-subject CSV)
- Statin v1 IPW: `nhanes_statin_v1_ipw_log.txt`

---

## 7. Survey-weighted sensitivity (addendum 2026-05-20)

Reviewer-anticipated critique: are the v1 behavioral categories an artifact of the unweighted composition of the NHANES analytic cohorts? To address this, a point-estimate survey-weighted sensitivity was run over the 12 non-refusal BART NHANES benchmarks (IHDP, LaLonde, SGLT2 refusal, and the IPW triangulation are out of scope).

**Method.** Primary analyses were unweighted because the validation objective was estimator benchmarking under fixed analytic cohorts rather than US population inference. As a sensitivity analysis, we reweighted posterior mean subject-level CATEs using NHANES MEC examination weights (`WTMEC2YR`, divided by the number of pooled cycles when applicable) and recomputed weighted ATE point estimates. Because posterior CATE draws were not stored in the v1 per-subject CSVs, weighted posterior intervals were not computed.

**Result.** Across all 12 non-refusal NHANES BART benchmarks, MEC reweighting preserved the v1 behavioral category. Maximum absolute shift was 1.10 pp (Statin v1 H), mean absolute shift 0.50 pp, maximum `WTMEC2YR` missing/drop rate 4.51 % (MRA-HF). No benchmark was destabilized; no overshoot or structural-failure category changed.

**Implication.** Behavioral category stability is confirmed under NHANES MEC survey reweighting; the v1 taxonomy is not an artifact of unweighted cohort composition. No refit of BART with stored posterior draws is required.

**Artifacts.**
- `bart_validation/results/NHANES_weighted_sensitivity_v1.md`
- `bart_validation/results/NHANES_weighted_sensitivity_v1.tsv`
- `bart_validation/scripts/nhanes_weighted_sensitivity_v1.R`

End of freeze v1.
