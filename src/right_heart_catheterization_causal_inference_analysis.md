Causal Inference in Critical Care: Replicating & Extending Connors et
al. (1996)
================

- [Overview & Data Provenance](#overview--data-provenance)
- [load the right heart catheterization
  dataset](#load-the-right-heart-catheterization-dataset)
- [Prepare Dataset](#prepare-dataset)
- [Baseline Characteristics (Table 1) & Unadjusted
  Survival](#baseline-characteristics-table-1--unadjusted-survival)
- [Propensity Score Matching (1:1 Nearest Neighbor, Caliper =
  0.03)](#propensity-score-matching-11-nearest-neighbor-caliper--003)
- [estimate marginal odds ratio and risk ratio for the treated
  cohorts](#estimate-marginal-odds-ratio-and-risk-ratio-for-the-treated-cohorts)
  - [Inverse Probability of Treatment Weighting (IPTW -
    ATT)](#inverse-probability-of-treatment-weighting-iptw---att)
  - [References](#references)

## Overview & Data Provenance

This analysis replicates and extends **Connors et al. (1996)** (*JAMA*,
276(11):889–897), evaluating the effect of Right Heart Catheterization
(RHC) within the first 24 hours of ICU admission on 30-day mortality
(`N = 5,735`, SUPPORT cohort).

- **Data Source:** Publicly available, de-identified `rhc` dataset
  hosted by the Vanderbilt University Department of Biostatistics
  (`https://hbiostat.org`).
- **Methodology:** To address severe confounding by indication across 50
  baseline physiological, laboratory, diagnostic, and comorbidity
  covariates, we compare 1:1 nearest-neighbor Propensity Score Matching
  (`caliper = 0.03`) against Inverse Probability of Treatment Weighting
  (`IPTW-ATT`), pairing both with covariate-adjusted outcome models
  (**doubly robust estimation**) and `marginaleffects` to report both
  **Odds Ratios (OR)** and **marginal Risk Ratios (RR)**.

``` r
library(tidyverse)
library(MatchIt)
library(cobalt)
library(marginaleffects)
library(gtsummary)
library(WeightIt)
```

## load the right heart catheterization dataset

``` r
rm(list=ls())
rhc <- read_csv("https://hbiostat.org/data/repo/rhc.csv")
```

## Prepare Dataset

``` r
comorbid_vars <- c(
  "cardiohx", "chfhx", "dementhx", "psychhx", "chrpulhx", "renalhx",
  "liverhx", "gibledhx", "malighx", "immunhx", "transhx", "amihx"
)


right_heart_cat <- rhc %>% 
  mutate(age_cat = cut(age, breaks = c(0, 50, 60, 70, 80, Inf), right = FALSE,
                  labels = c("<50", "50 to <60", "60 to <70", "70 to <80", ">=80")),
   disease_cat = factor(case_when(
      cat1 == "ARF" ~ "ARF",
      cat1 %in% c("MOSF w/Malignancy", "MOSF w/Sepsis") ~ "MOSF",
      cat1 == "CHF" ~ "CHF",
      TRUE ~ "Other"),
   levels = c("ARF", "MOSF", "CHF", "Other")),

    cancer = factor(ca, levels = c("No", "Yes", "Metastatic"),
                labels = c("None", "Localized", "Metastatic")),
   num_comorbid = rowSums(select(., all_of(comorbid_vars))),
   alb_gL = alb1 * 10) # convert albumin from g/dl to g/L

# Define shared 50-covariates formulas for consistent modelling across estimators
psm_formula <- treat ~ age + sex + race + edu + income + ninsclas +
  cat1 + cancer + dnr1 + wtkilo1 +
  resp + card + neuro + gastr + renal + meta + hema + seps + trauma + ortho +
  cardiohx + chfhx + dementhx + psychhx + chrpulhx + renalhx + liverhx +
  gibledhx + malighx + immunhx + transhx + amihx +
  das2d3pc + aps1 + scoma1 + meanbp1 + wblc1 + hrt1 + resp1 + temp1 +
  pafi1 + alb1 + hema1 + bili1 + crea1 + sod1 + pot1 + paco21 + ph1 + surv2md1

outcome_formula <- (died_30d ~ treat + age + sex + race + edu + income + ninsclas +
  cat1 + cancer + dnr1 + wtkilo1 +
  resp + card + neuro + gastr + renal + meta + hema + seps + trauma + ortho +
  cardiohx + chfhx + dementhx + psychhx + chrpulhx + renalhx + liverhx +
  gibledhx + malighx + immunhx + transhx + amihx +
  das2d3pc + aps1 + scoma1 + meanbp1 + wblc1 + hrt1 + resp1 + temp1 +
  pafi1 + alb1 + hema1 + bili1 + crea1 + sod1 + pot1 + paco21 + ph1 + surv2md1)
```

## Baseline Characteristics (Table 1) & Unadjusted Survival

``` r
right_heart_cat %>% 
  select(
    swang1, age_cat, sex, race, disease_cat, cancer, dnr1,
    aps1, surv2md1, num_comorbid, adld3p, das2d3pc,
    temp1, hrt1, meanbp1, resp1, wblc1,
    pafi1, paco21, ph1, crea1, alb_gL, scoma1
  ) %>%
  tbl_summary(
    by = swang1,
    missing = "no",
    statistic = list(
      all_continuous() ~ "{mean} [{p25}, {median}, {p75}]",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      c(aps1, das2d3pc, hrt1, meanbp1, resp1, pafi1, paco21, alb_gL, scoma1) ~ 0,
      c(num_comorbid, temp1, wblc1, crea1) ~ 1,
      c(surv2md1, ph1) ~ 2
    ),
    label = list(
      age_cat      ~ "Age range, y",
      sex          ~ "Sex",
      race         ~ "Race",
      disease_cat  ~ "Primary disease category",
      cancer           ~ "Cancer",
      dnr1         ~ "DNR status on day 1",
      aps1         ~ "APACHE score",
      surv2md1     ~ "SUPPORT model estimate of 2-mo survival",
      num_comorbid ~ "No. of comorbid illnesses",
      adld3p       ~ "ADL (Activities of Daily Living)",
      das2d3pc     ~ "DASI (Duke Activity Status Index)",
      temp1        ~ "Temperature, °C",
      hrt1         ~ "Heart rate, beats/min",
      meanbp1      ~ "Mean blood pressure, mm Hg",
      resp1        ~ "Respiratory rate, breaths/min",
      wblc1        ~ "WBC count",
      pafi1        ~ "PaO2/FIO2 ratio, mm Hg",
      paco21       ~ "PaCO2, mm Hg",
      ph1          ~ "pH",
      crea1        ~ "Creatinine, mg/dL",
      alb_gL       ~ "Albumin, g/L",
      scoma1       ~ "Glasgow Coma Score"
    )
  ) %>%
  add_p() %>%
  bold_labels() %>% 
as_kable()
```

| **Characteristic** | **No RHC** N = 3,551 | **RHC** N = 2,184 | **p-value** |
|:---|:--:|:--:|:--:|
| **Age range, y** |  |  | \<0.001 |
| \<50 | 884 (25%) | 540 (25%) |  |
| 50 to \<60 | 546 (15%) | 371 (17%) |  |
| 60 to \<70 | 812 (23%) | 577 (26%) |  |
| 70 to \<80 | 809 (23%) | 529 (24%) |  |
| \>=80 | 500 (14%) | 167 (7.6%) |  |
| **Sex** |  |  | \<0.001 |
| Female | 1,637 (46%) | 906 (41%) |  |
| Male | 1,914 (54%) | 1,278 (59%) |  |
| **Race** |  |  | 0.4 |
| black | 585 (16%) | 335 (15%) |  |
| other | 213 (6.0%) | 142 (6.5%) |  |
| white | 2,753 (78%) | 1,707 (78%) |  |
| **Primary disease category** |  |  | \<0.001 |
| ARF | 1,581 (45%) | 909 (42%) |  |
| MOSF | 768 (22%) | 858 (39%) |  |
| CHF | 247 (7.0%) | 209 (9.6%) |  |
| Other | 955 (27%) | 208 (9.5%) |  |
| **Cancer** |  |  | \<0.001 |
| None | 2,652 (75%) | 1,727 (79%) |  |
| Localized | 638 (18%) | 334 (15%) |  |
| Metastatic | 261 (7.4%) | 123 (5.6%) |  |
| **DNR status on day 1** | 499 (14%) | 155 (7.1%) | \<0.001 |
| **APACHE score** | 51 \[38, 50, 62\] | 61 \[47, 60, 74\] | \<0.001 |
| **SUPPORT model estimate of 2-mo survival** | 0.61 \[0.49, 0.64, 0.76\] | 0.57 \[0.45, 0.60, 0.72\] | \<0.001 |
| **No. of comorbid illnesses** |  |  |  |
| 0 | 685.0 (19.3%) | 441.0 (20.2%) |  |
| 1 | 1,268.0 (35.7%) | 761.0 (34.8%) |  |
| 2 | 938.0 (26.4%) | 605.0 (27.7%) |  |
| 3 | 445.0 (12.5%) | 272.0 (12.5%) |  |
| 4 | 163.0 (4.6%) | 81.0 (3.7%) |  |
| 5 | 43.0 (1.2%) | 20.0 (0.9%) |  |
| 6 | 9.0 (0.3%) | 4.0 (0.2%) |  |
| **ADL (Activities of Daily Living)** |  |  | 0.4 |
| 0 | 548 (52%) | 230 (59%) |  |
| 1 | 223 (21%) | 73 (19%) |  |
| 2 | 96 (9.2%) | 34 (8.7%) |  |
| 3 | 32 (3.1%) | 11 (2.8%) |  |
| 4 | 40 (3.8%) | 9 (2.3%) |  |
| 5 | 47 (4.5%) | 17 (4.4%) |  |
| 6 | 42 (4.0%) | 11 (2.8%) |  |
| 7 | 21 (2.0%) | 5 (1.3%) |  |
| **DASI (Duke Activity Status Index)** | 20 \[16, 20, 23\] | 21 \[17, 20, 23\] | 0.001 |
| **Temperature, °C** | 37.6 \[36.2, 38.1, 39.0\] | 37.6 \[36.1, 38.1, 39.0\] | 0.8 |
| **Heart rate, beats/min** | 113 \[76, 120, 140\] | 119 \[105, 125, 145\] | \<0.001 |
| **Mean blood pressure, mm Hg** | 85 \[53, 68, 119\] | 68 \[47, 57, 73\] | \<0.001 |
| **Respiratory rate, breaths/min** | 29 \[20, 30, 39\] | 27 \[12, 28, 37\] | \<0.001 |
| **WBC count** | 15.3 \[8.2, 13.6, 19.4\] | 16.3 \[8.6, 14.7, 21.2\] | \<0.001 |
| **PaO2/FIO2 ratio, mm Hg** | 241 \[149, 224, 333\] | 192 \[110, 168, 267\] | \<0.001 |
| **PaCO2, mm Hg** | 40 \[32, 38, 44\] | 37 \[30, 36, 40\] | \<0.001 |
| **pH** | 7.39 \[7.35, 7.40, 7.46\] | 7.38 \[7.32, 7.40, 7.46\] | \<0.001 |
| **Creatinine, mg/dL** | 1.9 \[0.9, 1.3, 2.0\] | 2.5 \[1.2, 1.8, 3.0\] | \<0.001 |
| **Albumin, g/L** | 32 \[27, 35, 35\] | 30 \[24, 35, 35\] | \<0.001 |
| **Glasgow Coma Score** | 22 \[0, 0, 41\] | 19 \[0, 0, 37\] | \<0.001 |

``` r
# Unadjusted 30-day survival summary
right_heart_cat %>% 
  group_by(swang1) %>%
  summarise(
    n = n(),
    survived_30d = sum(dth30 == "No"),
    pct_survived = round(mean(dth30 == "No") * 100, 1))
```

    ## # A tibble: 2 × 4
    ##   swang1     n survived_30d pct_survived
    ##   <chr>  <int>        <int>        <dbl>
    ## 1 No RHC  3551         2463         69.4
    ## 2 RHC     2184         1354         62

## Propensity Score Matching (1:1 Nearest Neighbor, Caliper = 0.03)

``` r
# prepare outcome and exposure variable
rhc_heart_cat <- right_heart_cat %>%
  mutate(
    treat = ifelse(swang1 == "RHC", 1, 0),
    died_30d = ifelse(dth30 == "Yes", 1, 0))

psm_rhc <- matchit(
   psm_formula,
  data = rhc_heart_cat,
  method = "nearest",
  distance = "glm",
  caliper = 0.03)

summary(psm_rhc)
```

    ## 
    ## Call:
    ## matchit(formula = psm_formula, data = rhc_heart_cat, method = "nearest", 
    ##     distance = "glm", caliper = 0.03)
    ## 
    ## Summary of Balance for All Data:
    ##                             Means Treated Means Control Std. Mean Diff.
    ## distance                           0.5395        0.2833          1.1577
    ## age                               60.7498       61.7609         -0.0647
    ## sexFemale                          0.4148        0.4610         -0.0937
    ## sexMale                            0.5852        0.5390          0.0937
    ## raceblack                          0.1534        0.1647         -0.0315
    ## raceother                          0.0650        0.0600          0.0204
    ## racewhite                          0.7816        0.7753          0.0153
    ## edu                               11.8564       11.5690          0.0910
    ## income$11-$25k                     0.2070        0.2008          0.0152
    ## income$25-$50k                     0.1799        0.1408          0.1019
    ## income> $50k                       0.0888        0.0724          0.0578
    ## incomeUnder $11k                   0.5243        0.5860         -0.1237
    ## ninsclasMedicaid                   0.0884        0.1279         -0.1391
    ## ninsclasMedicare                   0.2340        0.2667         -0.0773
    ## ninsclasMedicare & Medicaid        0.0563        0.0707         -0.0623
    ## ninsclasNo insurance               0.0623        0.0524          0.0409
    ## ninsclasPrivate                    0.3347        0.2723          0.1322
    ## ninsclasPrivate & Medicare         0.2244        0.2101          0.0342
    ## cat1ARF                            0.4162        0.4452         -0.0589
    ## cat1CHF                            0.0957        0.0696          0.0889
    ## cat1Cirrhosis                      0.0224        0.0493         -0.1813
    ## cat1Colon Cancer                   0.0005        0.0017         -0.0576
    ## cat1Coma                           0.0435        0.0960         -0.2575
    ## cat1COPD                           0.0266        0.1124         -0.5337
    ## cat1Lung Cancer                    0.0023        0.0096         -0.1524
    ## cat1MOSF w/Malignancy              0.0723        0.0679          0.0173
    ## cat1MOSF w/Sepsis                  0.3205        0.1484          0.3688
    ## cancerNone                         0.7908        0.7468          0.1080
    ## cancerLocalized                    0.1529        0.1797         -0.0743
    ## cancerMetastatic                   0.0563        0.0735         -0.0745
    ## dnr1No                             0.9290        0.8595          0.2709
    ## dnr1Yes                            0.0710        0.1405         -0.2709
    ## wtkilo1                           72.3602       65.0402          0.2640
    ## respNo                             0.7106        0.5829          0.2816
    ## respYes                            0.2894        0.4171         -0.2816
    ## cardNo                             0.5769        0.7164         -0.2824
    ## cardYes                            0.4231        0.2836          0.2824
    ## neuroNo                            0.9460        0.8381          0.4773
    ## neuroYes                           0.0540        0.1619         -0.4773
    ## gastrNo                            0.8077        0.8530         -0.1150
    ## gastrYes                           0.1923        0.1470          0.1150
    ## renalNo                            0.9322        0.9586         -0.1049
    ## renalYes                           0.0678        0.0414          0.1049
    ## metaNo                             0.9574        0.9516          0.0290
    ## metaYes                            0.0426        0.0484         -0.0290
    ## hemaNo                             0.9473        0.9327          0.0656
    ## hemaYes                            0.0527        0.0673         -0.0656
    ## sepsNo                             0.7637        0.8550         -0.2148
    ## sepsYes                            0.2363        0.1450          0.2148
    ## traumaNo                           0.9844        0.9949         -0.0848
    ## traumaYes                          0.0156        0.0051          0.0848
    ## orthoNo                            0.9982        0.9992         -0.0231
    ## orthoYes                           0.0018        0.0008          0.0231
    ## cardiohx                           0.2042        0.1597          0.1105
    ## chfhx                              0.1946        0.1678          0.0676
    ## dementhx                           0.0691        0.1163         -0.1859
    ## psychhx                            0.0458        0.0805         -0.1663
    ## chrpulhx                           0.1442        0.2180         -0.2099
    ## renalhx                            0.0485        0.0420          0.0306
    ## liverhx                            0.0623        0.0746         -0.0511
    ## gibledhx                           0.0247        0.0369         -0.0783
    ## malighx                            0.2033        0.2456         -0.1050
    ## immunhx                            0.2912        0.2554          0.0788
    ## transhx                            0.1497        0.0943          0.1552
    ## amihx                              0.0435        0.0296          0.0683
    ## das2d3pc                          20.7008       20.3715          0.0654
    ## aps1                              60.7390       50.9335          0.4837
    ## scoma1                            18.9734       22.2532         -0.1160
    ## meanbp1                           68.1978       84.8686         -0.4869
    ## wblc1                             16.2657       15.2635          0.0799
    ## hrt1                             118.9281      112.8730          0.1460
    ## resp1                             26.6516       28.9781         -0.1641
    ## temp1                             37.5947       37.6329         -0.0209
    ## pafi1                            192.4334      240.6266         -0.4566
    ## alb1                               2.9776        3.1635         -0.2010
    ## hema1                             30.5091       32.6997         -0.2954
    ## bili1                              2.7057        1.9973          0.1329
    ## crea1                              2.4734        1.9236          0.2678
    ## sod1                             136.3329      137.0372         -0.0927
    ## pot1                               4.0495        4.0773         -0.0274
    ## paco21                            36.7920       39.9526         -0.2880
    ## ph1                                7.3802        7.3935         -0.1163
    ## surv2md1                           0.5685        0.6072         -0.1954
    ##                             Var. Ratio eCDF Mean eCDF Max
    ## distance                        1.1421    0.2982   0.4446
    ## age                             0.8175    0.0285   0.0703
    ## sexFemale                            .    0.0462   0.0462
    ## sexMale                              .    0.0462   0.0462
    ## raceblack                            .    0.0114   0.0114
    ## raceother                            .    0.0050   0.0050
    ## racewhite                            .    0.0063   0.0063
    ## edu                             1.0147    0.0181   0.0511
    ## income$11-$25k                       .    0.0062   0.0062
    ## income$25-$50k                       .    0.0391   0.0391
    ## income> $50k                         .    0.0165   0.0165
    ## incomeUnder $11k                     .    0.0618   0.0618
    ## ninsclasMedicaid                     .    0.0395   0.0395
    ## ninsclasMedicare                     .    0.0327   0.0327
    ## ninsclasMedicare & Medicaid          .    0.0144   0.0144
    ## ninsclasNo insurance                 .    0.0099   0.0099
    ## ninsclasPrivate                      .    0.0624   0.0624
    ## ninsclasPrivate & Medicare           .    0.0143   0.0143
    ## cat1ARF                              .    0.0290   0.0290
    ## cat1CHF                              .    0.0261   0.0261
    ## cat1Cirrhosis                        .    0.0268   0.0268
    ## cat1Colon Cancer                     .    0.0012   0.0012
    ## cat1Coma                             .    0.0525   0.0525
    ## cat1COPD                             .    0.0858   0.0858
    ## cat1Lung Cancer                      .    0.0073   0.0073
    ## cat1MOSF w/Malignancy                .    0.0045   0.0045
    ## cat1MOSF w/Sepsis                    .    0.1721   0.1721
    ## cancerNone                           .    0.0439   0.0439
    ## cancerLocalized                      .    0.0267   0.0267
    ## cancerMetastatic                     .    0.0172   0.0172
    ## dnr1No                               .    0.0696   0.0696
    ## dnr1Yes                              .    0.0696   0.0696
    ## wtkilo1                         0.8835    0.0661   0.1387
    ## respNo                               .    0.1277   0.1277
    ## respYes                              .    0.1277   0.1277
    ## cardNo                               .    0.1395   0.1395
    ## cardYes                              .    0.1395   0.1395
    ## neuroNo                              .    0.1079   0.1079
    ## neuroYes                             .    0.1079   0.1079
    ## gastrNo                              .    0.0453   0.0453
    ## gastrYes                             .    0.0453   0.0453
    ## renalNo                              .    0.0264   0.0264
    ## renalYes                             .    0.0264   0.0264
    ## metaNo                               .    0.0059   0.0059
    ## metaYes                              .    0.0059   0.0059
    ## hemaNo                               .    0.0146   0.0146
    ## hemaYes                              .    0.0146   0.0146
    ## sepsNo                               .    0.0912   0.0912
    ## sepsYes                              .    0.0912   0.0912
    ## traumaNo                             .    0.0105   0.0105
    ## traumaYes                            .    0.0105   0.0105
    ## orthoNo                              .    0.0010   0.0010
    ## orthoYes                             .    0.0010   0.0010
    ## cardiohx                             .    0.0445   0.0445
    ## chfhx                                .    0.0268   0.0268
    ## dementhx                             .    0.0472   0.0472
    ## psychhx                              .    0.0348   0.0348
    ## chrpulhx                             .    0.0737   0.0737
    ## renalhx                              .    0.0066   0.0066
    ## liverhx                              .    0.0124   0.0124
    ## gibledhx                             .    0.0122   0.0122
    ## malighx                              .    0.0423   0.0423
    ## immunhx                              .    0.0358   0.0358
    ## transhx                              .    0.0554   0.0554
    ## amihx                                .    0.0139   0.0139
    ## das2d3pc                        0.8429    0.0250   0.0669
    ## aps1                            1.1609    0.0797   0.2127
    ## scoma1                          0.8116    0.0346   0.0683
    ## meanbp1                         0.7759    0.0926   0.2117
    ## wblc1                           1.2088    0.0190   0.0561
    ## hrt1                            1.0260    0.0344   0.0782
    ## resp1                           1.0330    0.0325   0.0910
    ## temp1                           1.1024    0.0070   0.0280
    ## pafi1                           0.8184    0.1115   0.1816
    ## alb1                            1.8947    0.0359   0.0990
    ## hema1                           0.7109    0.0508   0.1479
    ## bili1                           1.4504    0.0244   0.1119
    ## crea1                           1.0276    0.0397   0.2011
    ## sod1                            0.9799    0.0100   0.0568
    ## pot1                            0.9501    0.0059   0.0295
    ## paco21                          0.5935    0.0439   0.1081
    ## ph1                             1.1322    0.0145   0.0880
    ## surv2md1                        1.0663    0.0475   0.0957
    ## 
    ## Summary of Balance for Matched Data:
    ##                             Means Treated Means Control Std. Mean Diff.
    ## distance                           0.4490        0.4462          0.0125
    ## age                               60.6865       60.9277         -0.0154
    ## sexFemale                          0.4235        0.4280         -0.0092
    ## sexMale                            0.5765        0.5720          0.0092
    ## raceblack                          0.1517        0.1524         -0.0018
    ## raceother                          0.0665        0.0691         -0.0105
    ## racewhite                          0.7818        0.7786          0.0078
    ## edu                               11.8187       11.8230         -0.0014
    ## income$11-$25k                     0.2092        0.2040          0.0127
    ## income$25-$50k                     0.1653        0.1653          0.0000
    ## income> $50k                       0.0872        0.0839          0.0113
    ## incomeUnder $11k                   0.5384        0.5468         -0.0168
    ## ninsclasMedicaid                   0.0981        0.0955          0.0091
    ## ninsclasMedicare                   0.2414        0.2408          0.0015
    ## ninsclasMedicare & Medicaid        0.0581        0.0620         -0.0168
    ## ninsclasNo insurance               0.0562        0.0568         -0.0027
    ## ninsclasPrivate                    0.3234        0.3138          0.0205
    ## ninsclasPrivate & Medicare         0.2227        0.2311         -0.0201
    ## cat1ARF                            0.4442        0.4597         -0.0314
    ## cat1CHF                            0.1078        0.1065          0.0044
    ## cat1Cirrhosis                      0.0316        0.0310          0.0044
    ## cat1Colon Cancer                   0.0006        0.0000          0.0302
    ## cat1Coma                           0.0516        0.0549         -0.0158
    ## cat1COPD                           0.0374        0.0342          0.0201
    ## cat1Lung Cancer                    0.0032        0.0032          0.0000
    ## cat1MOSF w/Malignancy              0.0826        0.0755          0.0274
    ## cat1MOSF w/Sepsis                  0.2408        0.2350          0.0125
    ## cancerNone                         0.7657        0.7586          0.0175
    ## cancerLocalized                    0.1704        0.1698          0.0018
    ## cancerMetastatic                   0.0639        0.0717         -0.0336
    ## dnr1No                             0.9148        0.9128          0.0075
    ## dnr1Yes                            0.0852        0.0872         -0.0075
    ## wtkilo1                           70.2949       69.6818          0.0221
    ## respNo                             0.6649        0.6443          0.0456
    ## respYes                            0.3351        0.3557         -0.0456
    ## cardNo                             0.6101        0.6198         -0.0196
    ## cardYes                            0.3899        0.3802          0.0196
    ## neuroNo                            0.9296        0.9367         -0.0314
    ## neuroYes                           0.0704        0.0633          0.0314
    ## gastrNo                            0.8238        0.8212          0.0066
    ## gastrYes                           0.1762        0.1788         -0.0066
    ## renalNo                            0.9335        0.9406         -0.0283
    ## renalYes                           0.0665        0.0594          0.0283
    ## metaNo                             0.9561        0.9548          0.0064
    ## metaYes                            0.0439        0.0452         -0.0064
    ## hemaNo                             0.9374        0.9361          0.0058
    ## hemaYes                            0.0626        0.0639         -0.0058
    ## sepsNo                             0.7863        0.7895         -0.0076
    ## sepsYes                            0.2137        0.2105          0.0076
    ## traumaNo                           0.9890        0.9897         -0.0052
    ## traumaYes                          0.0110        0.0103          0.0052
    ## orthoNo                            0.9994        0.9994          0.0000
    ## orthoYes                           0.0006        0.0006          0.0000
    ## cardiohx                           0.2072        0.2053          0.0048
    ## chfhx                              0.2027        0.1995          0.0082
    ## dementhx                           0.0794        0.0717          0.0305
    ## psychhx                            0.0536        0.0549         -0.0062
    ## chrpulhx                           0.1582        0.1556          0.0074
    ## renalhx                            0.0516        0.0497          0.0090
    ## liverhx                            0.0704        0.0710         -0.0027
    ## gibledhx                           0.0291        0.0310         -0.0125
    ## malighx                            0.2279        0.2356         -0.0192
    ## immunhx                            0.2873        0.2744          0.0284
    ## transhx                            0.1181        0.1201         -0.0054
    ## amihx                              0.0316        0.0310          0.0032
    ## das2d3pc                          20.5340       20.5931         -0.0117
    ## aps1                              57.5236       57.2828          0.0119
    ## scoma1                            18.8535       19.1382         -0.0101
    ## meanbp1                           72.9819       72.7153          0.0078
    ## wblc1                             15.6449       15.5786          0.0053
    ## hrt1                             117.0291      117.7017         -0.0162
    ## resp1                             28.3021       28.0516          0.0177
    ## temp1                             37.6403       37.6069          0.0183
    ## pafi1                            208.6051      209.5906         -0.0093
    ## alb1                               3.0506        3.0488          0.0019
    ## hema1                             31.0002       30.8875          0.0152
    ## bili1                              2.6110        2.5803          0.0058
    ## crea1                              2.3341        2.2728          0.0299
    ## sod1                             136.4538      136.5210         -0.0088
    ## pot1                               4.0511        4.0250          0.0258
    ## paco21                            37.5972       37.5759          0.0019
    ## ph1                                7.3893        7.3904         -0.0094
    ## surv2md1                           0.5823        0.5798          0.0127
    ##                             Var. Ratio eCDF Mean eCDF Max Std. Pair Dist.
    ## distance                        1.0270    0.0027   0.0155          0.0127
    ## age                             0.8466    0.0196   0.0465          1.2209
    ## sexFemale                            .    0.0045   0.0045          0.9762
    ## sexMale                              .    0.0045   0.0045          0.9762
    ## raceblack                            .    0.0006   0.0006          0.7005
    ## raceother                            .    0.0026   0.0026          0.5132
    ## racewhite                            .    0.0032   0.0032          0.8109
    ## edu                             0.9271    0.0057   0.0168          1.0566
    ## income$11-$25k                       .    0.0052   0.0052          0.7681
    ## income$25-$50k                       .    0.0000   0.0000          0.2737
    ## income> $50k                         .    0.0032   0.0032          0.5650
    ## incomeUnder $11k                     .    0.0084   0.0084          0.9889
    ## ninsclasMedicaid                     .    0.0026   0.0026          0.6050
    ## ninsclasMedicare                     .    0.0006   0.0006          0.8341
    ## ninsclasMedicare & Medicaid          .    0.0039   0.0039          0.4929
    ## ninsclasNo insurance                 .    0.0006   0.0006          0.4034
    ## ninsclasPrivate                      .    0.0097   0.0097          0.9563
    ## ninsclasPrivate & Medicare           .    0.0084   0.0084          0.8341
    ## cat1ARF                              .    0.0155   0.0155          1.0085
    ## cat1CHF                              .    0.0013   0.0013          0.6496
    ## cat1Cirrhosis                        .    0.0006   0.0006          0.3967
    ## cat1Colon Cancer                     .    0.0006   0.0006          0.0302
    ## cat1Coma                             .    0.0032   0.0032          0.4716
    ## cat1COPD                             .    0.0032   0.0032          0.4055
    ## cat1Lung Cancer                      .    0.0000   0.0000          0.0065
    ## cat1MOSF w/Malignancy                .    0.0071   0.0071          0.5308
    ## cat1MOSF w/Sepsis                    .    0.0058   0.0058          0.7346
    ## cancerNone                           .    0.0071   0.0071          0.8427
    ## cancerLocalized                      .    0.0006   0.0006          0.7515
    ## cancerMetastatic                     .    0.0077   0.0077          0.5321
    ## dnr1No                               .    0.0019   0.0019          0.6059
    ## dnr1Yes                              .    0.0019   0.0019          0.6059
    ## wtkilo1                         1.0484    0.0176   0.0600          1.0234
    ## respNo                               .    0.0207   0.0207          0.9738
    ## respYes                              .    0.0207   0.0207          0.9738
    ## cardNo                               .    0.0097   0.0097          0.9604
    ## cardYes                              .    0.0097   0.0097          0.9604
    ## neuroNo                              .    0.0071   0.0071          0.4940
    ## neuroYes                             .    0.0071   0.0071          0.4940
    ## gastrNo                              .    0.0026   0.0026          0.7404
    ## gastrYes                             .    0.0026   0.0026          0.7404
    ## renalNo                              .    0.0071   0.0071          0.4803
    ## renalYes                             .    0.0071   0.0071          0.4803
    ## metaNo                               .    0.0013   0.0013          0.4348
    ## metaYes                              .    0.0013   0.0013          0.4348
    ## hemaNo                               .    0.0013   0.0013          0.5319
    ## hemaYes                              .    0.0013   0.0013          0.5319
    ## sepsNo                               .    0.0032   0.0032          0.7705
    ## sepsYes                              .    0.0032   0.0032          0.7705
    ## traumaNo                             .    0.0006   0.0006          0.1721
    ## traumaYes                            .    0.0006   0.0006          0.1721
    ## orthoNo                              .    0.0000   0.0000          0.0013
    ## orthoYes                             .    0.0000   0.0000          0.0013
    ## cardiohx                             .    0.0019   0.0019          0.8119
    ## chfhx                                .    0.0032   0.0032          0.8365
    ## dementhx                             .    0.0077   0.0077          0.5446
    ## psychhx                              .    0.0013   0.0013          0.4942
    ## chrpulhx                             .    0.0026   0.0026          0.7350
    ## renalhx                              .    0.0019   0.0019          0.4476
    ## liverhx                              .    0.0006   0.0006          0.5263
    ## gibledhx                             .    0.0019   0.0019          0.3534
    ## malighx                              .    0.0077   0.0077          0.8406
    ## immunhx                              .    0.0129   0.0129          0.8838
    ## transhx                              .    0.0019   0.0019          0.5989
    ## amihx                                .    0.0006   0.0006          0.2690
    ## das2d3pc                        0.8462    0.0175   0.0355          1.1711
    ## aps1                            1.0223    0.0085   0.0368          1.0358
    ## scoma1                          0.9312    0.0097   0.0181          0.9440
    ## meanbp1                         1.0379    0.0079   0.0252          1.0619
    ## wblc1                           1.1796    0.0065   0.0265          0.9137
    ## hrt1                            0.8795    0.0125   0.0394          1.0809
    ## resp1                           1.0550    0.0100   0.0316          1.0985
    ## temp1                           0.8440    0.0095   0.0284          1.1020
    ## pafi1                           1.0366    0.0101   0.0336          1.1020
    ## alb1                            1.9500    0.0087   0.0458          0.7992
    ## hema1                           0.8833    0.0126   0.0374          1.1618
    ## bili1                           0.8867    0.0052   0.0859          0.6232
    ## crea1                           0.7359    0.0161   0.0697          0.9196
    ## sod1                            0.8606    0.0057   0.0207          1.1056
    ## pot1                            0.9200    0.0067   0.0278          1.0467
    ## paco21                          1.1562    0.0064   0.0194          1.0402
    ## ph1                             1.0152    0.0061   0.0368          1.0009
    ## surv2md1                        0.9148    0.0132   0.0303          1.1158
    ## 
    ## Sample Sizes:
    ##           Control Treated
    ## All          3551    2184
    ## Matched      1549    1549
    ## Unmatched    2002     635
    ## Discarded       0       0

``` r
love.plot(psm_rhc,binary="std",thresholds = 0.1,title = "Covariate Balance: 1:1 Propensity Score Matching (Caliper = 0.03)") %>% 
   ggsave(
    filename = "results/psm_love_plot.png",
    plot = .,
    width = 8.5,
    height = 11.5,
    dpi = 300,
    bg = "white"
  )
knitr::include_graphics("results/psm_love_plot.png")
```

<img src="results/psm_love_plot.png" alt="" width="816" /> \## extract
matched data

``` r
matched_rhc <- match_data(psm_rhc)
```

# estimate marginal odds ratio and risk ratio for the treated cohorts

``` r
# Doubly robust weighted outcome regression on matched cohort
fit_psm <- glm(
  outcome_formula,
  data = matched_rhc,
  weights = weights,
  family = quasibinomial
)
```

``` r
# Marginal Odds Ratio (ATT) with pair-clustered standard errors
psm_or <- avg_comparisons(
  fit_psm,
  variables = "treat",
  vcov = ~subclass,
  newdata = subset(matched_rhc, treat == 1),
  wts = "weights",
  comparison = "lnoravg",
  transform = "exp"
)
psm_or
```

    ## 
    ##  Estimate Pr(>|z|)    S 2.5 % 97.5 %
    ##      1.31   <0.001 14.2  1.15   1.49
    ## 
    ## Term: treat
    ## Type: response
    ## Comparison: ln(odds(1) / odds(0))

``` r
# Marginal Risk Ratio (ATT) with pair-clustered standard errors
psm_rr <- avg_comparisons(
  fit_psm,
  variables = "treat",
  vcov = ~subclass,
  newdata = subset(matched_rhc, treat == 1),
  wts = "weights",
  comparison = "lnratioavg",
  transform = "exp"
)
psm_rr
```

    ## 
    ##  Estimate Pr(>|z|)    S 2.5 % 97.5 %
    ##      1.19   <0.001 14.2  1.09    1.3
    ## 
    ## Term: treat
    ## Type: response
    ## Comparison: ln(mean(1) / mean(0))

``` r
# Using 1:1 nearest-neighbor propensity score matching with a 0.03 caliper across 50 baseline demographic, clinical, and physiological covariates, 1,549 patients managed with right heart catheterization were matched to 1,549 comparable control patients. In doubly robust logistic regression with cluster-robust standard errors, right heart catheterization was associated with a 19% higher relative risk of 30-day mortality (Risk Ratio: 1.19, 95% CI: 1.09–1.30; Odds Ratio: 1.31, 95% CI: 1.15–1.49; p < 0.001).
```

## Inverse Probability of Treatment Weighting (IPTW - ATT)

``` r
## estimate the IPW weights
weighted_att <- weightit(
  psm_formula,
  data = rhc_heart_cat,
  method = "glm",
  estimand = "ATT"
)

summary(weighted_att)
```

    ##                   Summary of weights
    ## 
    ## ─ Weight ranges:
    ## 
    ##           Min                                  Max
    ## Treated 1.     │                             1.   
    ## Control 0.003 ╞═══════════════════════════╡ 24.488
    ## 
    ## ─ Units with the 5 most extreme weights by group:
    ##                                            
    ##              12     10      5      3      2
    ##  Treated      1      1      1      1      1
    ##            3216   4007   2174   1000    505
    ##  Control 16.323 18.476 18.681 19.758 24.488
    ## 
    ## ─ Weight statistics:
    ## 
    ##         Coef of Var   MAD Entropy # Zeros
    ## Treated       0.    0.      0.          0
    ## Control       1.825 0.903   0.727       0
    ## 
    ## ─ Effective Sample Sizes:
    ## 
    ##            Control Treated
    ## Unweighted 3551.      2184
    ## Weighted    820.49    2184

``` r
summary(weighted_att)
```

    ##                   Summary of weights
    ## 
    ## ─ Weight ranges:
    ## 
    ##           Min                                  Max
    ## Treated 1.     │                             1.   
    ## Control 0.003 ╞═══════════════════════════╡ 24.488
    ## 
    ## ─ Units with the 5 most extreme weights by group:
    ##                                            
    ##              12     10      5      3      2
    ##  Treated      1      1      1      1      1
    ##            3216   4007   2174   1000    505
    ##  Control 16.323 18.476 18.681 19.758 24.488
    ## 
    ## ─ Weight statistics:
    ## 
    ##         Coef of Var   MAD Entropy # Zeros
    ## Treated       0.    0.      0.          0
    ## Control       1.825 0.903   0.727       0
    ## 
    ## ─ Effective Sample Sizes:
    ## 
    ##            Control Treated
    ## Unweighted 3551.      2184
    ## Weighted    820.49    2184

``` r
love.plot(weighted_att,binary="std",thresholds = 0.1,title = "Covariate Balance: Inverse Probability of Treatment Weighting (ATT)") %>% 
  ggsave(
  filename = "results/iptw_love_plot.png",
  plot = .,
  width = 8.5,
  height = 11.5,
  dpi = 300,
  bg = "white"
)
knitr::include_graphics("results/iptw_love_plot.png")
```

<img src="results/iptw_love_plot.png" alt="" width="816" /> \#
estimating marginal odds ratio and risk ratio for the treated cohort

``` r
# Doubly robust weighted outcome model across full cohort
fit_ipw_att <- glm(
  outcome_formula,
  data = rhc_heart_cat,
  weights = weighted_att$weights,
  family = quasibinomial())

# Marginal Odds Ratio (ATT) with HC3 robust standard errors
iptw_or <- avg_comparisons(
  fit_ipw_att,
  variables = "treat",
  vcov = "HC3",
  wts = weighted_att$weights,
  comparison = "lnoravg",
  transform = "exp"
)
iptw_or
```

    ## 
    ##  Estimate Pr(>|z|)    S 2.5 % 97.5 %
    ##      1.34   <0.001 14.7  1.17   1.54
    ## 
    ## Term: treat
    ## Type: response
    ## Comparison: ln(odds(1) / odds(0))

``` r
# Marginal Risk Ratio (ATT) with HC3 robust standard errors
iptw_rr <- avg_comparisons(
  fit_ipw_att,
  variables = "treat",
  vcov = "HC3",
  wts = weighted_att$weights,
  comparison = "lnratioavg",
  transform = "exp")

iptw_rr
```

    ## 
    ##  Estimate Pr(>|z|)    S 2.5 % 97.5 %
    ##      1.21   <0.001 14.1   1.1   1.33
    ## 
    ## Term: treat
    ## Type: response
    ## Comparison: ln(mean(1) / mean(0))

``` r
# Across all N = 5,735 patients, IPTW-ATT achieved |SMD| < 0.10 on every baseline covariate while reducing the Control Effective Sample Size from 3,551 to 820.49 due to high-propensity control weights (max weight 24.49). Doubly robust IPTW-ATT yielded closely aligned estimates: OR = 1.34 (95% CI: 1.17–1.54) and RR = 1.21 (95% CI: 1.10–1.33; p < 0.001).
```

## References

1.  Connors AF Jr, Speroff T, Dawson NV, et al. The effectiveness of
    right heart catheterization in the initial care of critically ill
    patients. SUPPORT Investigators. JAMA. 1996;276(11):889–897.
    <doi:10.1001/jama.1996.03540110043030>
2.  Harrell FE Jr. Vanderbilt University Department of Biostatistics
    Dataset Repository: Right Heart Catheterization Dataset (rhc).
    Available at: <https://hbiostat.org>
