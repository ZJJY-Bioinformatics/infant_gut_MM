# Infant Gut Microbiome Analysis for LOS Study

This repository contains the analysis pipeline for our study on the relationship between **early antibiotic exposure, gut microbiota maturation, DL-endopeptidase activity, and late-onset sepsis (LOS) in preterm infants**. 

---

## 📖 Summary

Early antibiotic exposure increases late-onset sepsis (LOS) risk in preterm infants, potentially via gut dysbiosis. Analyzing 4,938 longitudinal fecal samples from preterm infants in China, the USA, and the UK, we identified a differential pace of gut microbiota development among preterm infants. Delayed maturation accounted for over one-third of LOS risk associated with early antibiotic exposure.  

Deficiency of a bacterial **DL-endopeptidase** represented a hallmark of delayed microbiota development and correlated with elevated LOS risk. Supplementation with DL-endopeptidase-producing *Enterococcus faecium* or *Limosilactobacillus reuteri* activated **NOD2 receptor** via muramyl dipeptide (MDP), regulated macrophage differentiation and polarization, restrained hyperinflammation via **CYLD induction**, and protected neonatal mice from LOS.  

A pilot randomized controlled trial showed that *L. reuteri* supplementation enhanced fecal NOD2 activation in preterm infants. These findings identify DL-endopeptidase deficiency associated with microbiota immaturity as a key factor linking antibiotics to LOS, suggesting a diagnostic marker and therapeutic target for preventing LOS.  

---

## 📂 Repository Structure

Each step of the analysis is implemented in separate R scripts:  

```
1.profile/                # Data profiling and preprocessing
2.bac_slow_fast/          # Classification of microbiota development pace
3.factor/                 # Factor analysis
4.median/                 # Median analysis
5.slope_diversity/        # Diversity analysis
6.shap_value/             # SHAP value calculation for feature importance
7.cox_hr_sur_curve/       # Cox model, hazard ratios, survival curves
8.NOD2_analysis/          # NOD2-related mechanistic analysis
9.PMS_cohort/             # PMS cohort validation
10.out_valid/             # External validation
11.wet_valid/             # Wet-lab validation (includes Pilot trial reference)
12.ten_days_valid/        # Ten-day validation analysis
13.Pilot_metagenome/      # Pilot metagenome analysis
14.abs_abundance_pilot/   # Absolute abundance analysis in pilot dataset
15.scRNA-seq/             # scRNA-seq
```

---

## ⚙️ Requirements

- **R (≥ 4.1)**  
- Recommended packages:  
  - `tidyverse`  
  - `survival`  
  - `randomForest`  
  - `xgboost`  
  - `SHAPforxgboost`  
  - `vegan`  
  - `phyloseq`  
  - `data.table`  

Install all required packages in R:  

```R
install.packages(c("tidyverse", "survival", "randomForest", "xgboost", 
                   "SHAPforxgboost", "vegan", "phyloseq", "data.table"))
```

---