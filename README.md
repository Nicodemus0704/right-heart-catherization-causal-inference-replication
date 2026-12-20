Causal Inference in Critical Care: Replicating & Extending Connors et al. (1996) on Right Heart Catheterization


Overview

This project replicates and extends the landmark observational study by Connors et al. (1996) (JAMA, 276(11), 889–897), which evaluated whether Right Heart Catheterization (RHC / Swan-Ganz catheter) during the first 24 hours of ICU admission reduces or increases 30-day mortality in critically ill patients (N = 5,735, SUPPORT cohort).
Because clinicians preferentially placed RHC in sicker, hemodynamically unstable patients, naive comparisons suffer from severe confounding by indication. This repository compares two modern causal inference frameworks targeting the Average Treatment Effect on the Treated (ATT), pairing both with covariate-adjusted outcome regressions (doubly robust estimation):
1. Doubly Robust Propensity Score Matching (PSM): 1:1 nearest-neighbor matching within a 0.03 caliper (MatchIt) followed by covariate-adjusted logistic regression with pair-clustered standard errors (vcov = ~subclass).
2. Doubly Robust Inverse Probability of Treatment Weighting (IPTW-ATT): ATT propensity weighting (WeightIt) followed by covariate-adjusted weighted logistic regression with HC3 robust standard errors.
Additionally, because 30-day mortality in this ICU cohort is high (~31%–38%), Odds Ratios overstate relative risk. Using marginaleffects, this analysis extends Connors' original Odds Ratio framework to estimate marginal Risk Ratios (RR) directly.

### Key Results Summary

| Estimator / Study | Target Estimand | Sample / ESS | Max \|SMD\| | Odds Ratio (95% CI) | Marginal Risk Ratio (95% CI) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Connors et al. (1996)** *(Original 1:1 Caliper PSM)* | ATT | 1,008 matched pairs (2,016 pts) | < 0.10 | 1.24 (1.03 – 1.49) | Not reported |
| **Doubly Robust PSM** *(1:1 Nearest, caliper 0.03)* | ATT | 1,549 matched pairs (3,098 pts) | < 0.10 | 1.31 (1.15 – 1.49) | 1.19 (1.09 – 1.30) |
| **Doubly Robust IPTW-ATT** *(`WeightIt` + `marginaleffects`, HC3 SE)* | ATT | Treated: 2,184<br>Control ESS: 820.49 *(from 3,551)* | < 0.10 | 1.34 (1.17 – 1.54) | 1.21 (1.10 – 1.33) |




Clinical & Methodological Takeaways

1. Consistent Harm Signal Across Doubly Robust Estimators:
Both Doubly Robust PSM (OR = 1.31, 95% CI: 1.15–1.49) and Doubly Robust IPTW-ATT (OR = 1.34, 95% CI: 1.17–1.54) closely replicate Connors' original finding (OR = 1.24, 95% CI: 1.03–1.49), confirming that RHC placement in the first 24 hours of ICU care was associated with higher 30-day mortality after balancing 50 baseline physiological, laboratory, diagnostic, and comorbidity covariates.
2. Why Marginal Risk Ratios Matter Clinically:
With baseline 30-day mortality exceeding 30% in critically ill ICU patients, the non-collapsibility of the Odds Ratio exaggerates apparent effect magnitude. Estimating marginal Risk Ratios via G-computation (marginaleffects) yields a clearer clinical interpretation: RHC placement was associated with a 19% to 21% relative increase in 30-day mortality risk (PSM RR = 1.19 [1.09–1.30]; IPTW RR = 1.21 [1.10–1.33]).
3. Greater Precision Over Original Replication:
Retaining 1,549 matched pairs (vs. 1,008 pairs in Connors et al.) produced a noticeably narrower confidence interval around the ATT estimate while maintaining strict covariate balance (|SMD| < 0.10 across all covariates).
4. PSM vs. IPTW Trade-Offs (The "Sample Retention" Nuance):
	• PSM (1:1 Caliper 0.03): Discards unmatched controls to enforce strict common support (positivity), yielding higher precision (95% CI width: 0.34 for OR; 0.21 for RR) and straightforward pair-level interpretability.
	• IPTW (ATT): Retains all 5,735 observations in the dataset, but high-propensity control patients (predicted probability near 1.0) received large weights (up to 24.49, Control CoV = 1.825). This reduced the Control Effective Sample Size by 77% (from 3,551 to 820.49), explaining the slightly wider confidence intervals compared to caliper PSM (95% CI width: 0.37 for OR; 0.23 for RR).

Visual Diagnostics


1. Propensity Score Matching (1:1 Nearest Neighbor, Caliper = 0.03)


2. Inverse Probability of Treatment Weighting (IPTW - ATT)

(All 50 baseline physiological, laboratory, diagnostic, and demographic covariates achieved |SMD| < 0.10 post-adjustment across both methods.)

Tech Stack & Repository Structure

• Language: R
• Core Packages: MatchIt, WeightIt, cobalt, marginaleffects, tidyverse, gtsummary
• Data Source: De-identified SUPPORT Right Heart Catheterization dataset (rhc), hosted by Vanderbilt University Department of Biostatistics (https://hbiostat.org/data/repo/rhc.csv)

Download diagram SVG

References

1. Connors AF Jr, Speroff T, Dawson NV, et al. The effectiveness of right heart catheterization in the initial care of critically ill patients. SUPPORT Investigators. JAMA. 1996;276(11):889–897. doi:10.1001/jama.1996.03540110043030
2. Harrell FE Jr. Vanderbilt University Department of Biostatistics Dataset Repository: Right Heart Catheterization Dataset (rhc). Available at: https://hbiostat.org
