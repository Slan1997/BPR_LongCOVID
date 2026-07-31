# Clustering Methods in Epidemiological Studies: A Case Study Investigating Phenotypes of SARS-CoV-2 Infections and Risk of Long COVID

This repository contains the R code used for the analyses presented in the manuscript:

> **Clustering Methods in Epidemiological Studies: A Case Study Investigating Phenotypes of SARS-CoV-2 Infections and Risk of Long COVID**

## Overview
This project compares two clustering approaches using data from the **Respiratory Virus Transmission Network – Sentinel (RVTN-S)** household study:

- **Bayesian Profile Regression (BPR)**
- **Latent Class Analysis (LCA)**

The primary objective is to illustrate how these methods can be applied in epidemiological studies while comparing their implementation, interpretation, and resulting participant characteristics associated with Long COVID risk.

---

## Study Workflow

The analytical pipeline consists of:

1. Data preprocessing and quality control
2. Construction of the Long COVID outcome
3. Missing data assessment and single imputation
4. Descriptive analyses
5. Redundancy analysis
6. Latent Class Analysis (LCA)
7. Bayesian Profile Regression (BPR)
8. Cluster stability assessment across random seeds
9. Comparison of LCA and BPR clustering results
10. Sensitivity analyses using an alternative Long COVID definition

---

## Repository Structure

| File | Description |
|------|-------------|
| **BPR new defn1007.Rmd** | Main analysis workflow reproducing the manuscript, including data preprocessing, descriptive analyses, missing-data handling, Bayesian Profile Regression, Latent Class Analysis, model comparison, sensitivity analyses, and generation of manuscript figures and tables. |
| **Profile_Regression_Plotting_Functions.R** | Custom visualization functions for Bayesian Profile Regression, including risk profile plots, heatmaps, radar plots, and cluster summaries. |
| **LCA101425.R** | Fits Latent Class Analysis models across multiple candidate numbers of classes and random seeds and evaluates model fit using BIC, AIC, G², and χ² statistics. |
| **checkLCA_stability.R** | Evaluates the reproducibility of LCA clustering results across random seeds. |
| **try_diff_seeds1013.R** | Assesses Bayesian Profile Regression stability across multiple random seeds and different initial numbers of clusters (10, 15, and 20). |
| **try_diff_seeds1_sens.R** | Performs Bayesian Profile Regression sensitivity analyses under an alternative Long COVID outcome definition. |

---

## Methods

### Latent Class Analysis (LCA)

LCA is used to identify latent participant subgroups based on demographic characteristics, infection history, symptoms during acute infection, and comorbidities. Model selection is performed by comparing candidate models with different numbers of latent classes using the Bayesian Information Criterion (BIC).

### Bayesian Profile Regression (BPR)

Bayesian Profile Regression jointly models participant clustering and Long COVID risk using a Bayesian nonparametric mixture model. Unlike LCA, BPR simultaneously estimates cluster membership and disease risk while accounting for uncertainty in cluster assignments through Markov chain Monte Carlo (MCMC) sampling.

---

## Software

Analyses were conducted in **R** using packages including:

- PReMiuM
- poLCA
- mice
- tidyverse
- ggplot2
- Hmisc
- gtsummary
- gt
- table1
- kableExtra
- caret
- corrplot

---

## Data Availability

The RVTN-S data used in this study contain protected participant information and are **not publicly available**.

Consequently, this repository contains the analysis code only. Users wishing to reproduce the analyses will need appropriate access to the RVTN-S study data.
