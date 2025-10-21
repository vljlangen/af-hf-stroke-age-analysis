# Age-Dependent Association Between Heart Failure and Stroke Risk in Atrial Fibrillation

## Overview

This R script performs a comprehensive survival analysis examining the age-dependent relationship between heart failure and stroke incidence in patients with atrial fibrillation. The analysis uses Lexis objects for multi-state survival modeling and generates multiple visualizations showing incidence rate ratios (IRR) and absolute rate differences (ARD) across different age groups.

## Article Information

**Title:** Age-Dependent Association Between Heart Failure and Stroke Risk in Atrial Fibrillation: A Nationwide Cohort Study

**Authors:** Eero Jalli, Jussi Jaakkola, Ville Langén, K. E. Juhani Airaksinen, Olli Halminen, Jukka Putaala, Pirjo Mustonen, Jari Haukka, Juha Hartikainen, Miika Linna, Elis Kouki, Mika Lehto, Konsta Teppo

## Data Requirements

- **Input file:** `incidentCohort.sav` (SPSS format)
- **Required variables:**
  - `SID`: Subject ID
  - `Age`: Age at cohort entry
  - `CohortEntryDate`: Date of cohort entry
  - `DateISorLoppuOrDeath`: Date of stroke, end of follow-up, or death
  - `kuolpvmSPSSdate`: Death date
  - `ostodate`: Anticoagulation start date
  - `LastAKdateplus120days`: Anticoagulation end date (120 days after last prescription)
  - Various comorbidity variables (Hypertension, Diabetes, Heart Failure, etc.)

## Analysis Structure

### 1. Data Preparation
- Load incident cohort dataset
- Create Lexis objects for survival analysis
- Split follow-up at anticoagulation start/end dates
- Create time-varying covariates

### 2. Main Analyses

#### A. With Anticoagulation (OAC)
- **Rate tables:** Incidence rates by age groups and covariates
- **Poisson regression models:** 
  - Base model with all covariates
  - Model with diabetes × calendar period interaction
- **Age-specific analysis:**
  - Continuous age modeling using natural splines
  - Heart failure × age interaction analysis
  - Absolute rate differences (ARD) calculations

#### B. Without Anticoagulation (NO OAC)
- Similar analysis structure as above but excluding anticoagulation periods
- Separate models and visualizations for comparison

#### C. Subgroup Analysis
- Analysis excluding patients with prior stroke
- Focus on incident stroke risk

### 3. Generated Outputs

#### Figures (PDF format):
1. `figure1_unadj_rates.pdf` - Unadjusted incidence rates (with/without OAC)
2. `figure2_IRR_adjusted.pdf` - Adjusted IRR for heart failure vs no heart failure
3. `figure3_IRR_NO_OAC.pdf` - IRR without anticoagulation periods
4. `figure4_ARD_adjusted.pdf` - Absolute rate differences (adjusted)
5. `figure5_ARD_NO_OAC.pdf` - Absolute rate differences (no OAC)
6. `figure6_UnadjustedIRR_allfollowup.pdf` - Unadjusted IRR by age
7. `figure7_IRR_adjusted_no_stroke.pdf` - IRR excluding prior stroke patients
8. `figure8_ard_no_stroke.pdf` - ARD excluding prior stroke patients

#### HTML Tables:
- `RateTableISallaftercohort.html` - Rate table with OAC
- `RateTableISallaftercohortNOOAC.html` - Rate table without OAC
- `IRRTulosISallaftercohort.html` - IRR results

## Key Statistical Methods

- **Lexis objects:** Multi-state survival analysis
- **Poisson regression:** For count data (stroke events)
- **Natural splines:** For non-linear age effects
- **Rate ratios (IRR):** Relative risk comparisons
- **Absolute rate differences (ARD):** Absolute risk comparisons
- **Confidence intervals:** 95% CI for all estimates

## Required R Packages

```r
library(cohorttools)
library(haven)
library(ggplot2)
library(RColorBrewer)
library(Epi)
library(splines)
library(scales)
library(gridExtra)
library(showtext)
```

## Usage

1. Ensure `incidentCohort.sav` is in the working directory
2. Install required R packages
3. Run the script: `source("HF_stroke_age.R")`
4. Generated figures and tables will be saved in the current directory


