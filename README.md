# Trace elements in Hector's dolphins (*Cephalorhynchus hectori*)

This repository contains the dataset and R scripts associated with the study of trace element concentrations in kidney and liver tissues of Hector's dolphins from New Zealand.

## Repository contents

| File | Description |
|---|---|
| `Hectors dolphin dataset with metadata_EH(substituted).xlsx` | Dataset containing trace element concentrations and individual metadata. |
| `Kidney_vs_Liver_paired_LLOQ.R` | Paired tissue comparisons, including pooled and sex-specific analyses, bootstrap confidence intervals and multiple-comparison corrections. |
| `Hectors_log_transformed_substituted.R` | Log-transformed regression analyses examining sex, total body length and mercury–selenium relationships, including sensitivity analyses, model diagnostics and Figure 2. |
| `Age_class_analysis.R` | Age-class comparisons using Kruskal–Wallis tests and Holm-adjusted Dunn's post hoc tests, including Figures 3 and 4. |
| `Figure_1_1200dpi.R` | Calculation and visualisation of median trace element concentrations by tissue and sex (Figure 1). |

## Data processing

Trace element concentrations are expressed in mg/kg wet weight. The statistical analyses focus on cadmium (Cd), copper (Cu), mercury (Hg), selenium (Se) and zinc (Zn).

Concentrations below the lower limit of quantification (LLOQ) were substituted with LLOQ/2 for inferential analyses. Tissue-specific descriptive statistics for Figure 1 and the paired tissue comparisons exclude concentrations below the LLOQ.

All scripts use worksheet `R` of the Excel dataset.

## Software requirements

Analyses were conducted in R. The required packages can be installed using:

```r
install.packages(c(
  "tidyverse", "readxl", "broom", "lmtest",
  "sandwich", "car", "patchwork", "rstatix",
  "ggpubr", "lawstat", "ragg"
))
```

## Reproducing the analyses

1. Download the dataset and R scripts.
2. Update the input and output file paths in each script to match your local directory.
3. Install the required R packages.
4. Run each script independently.

Statistical results, diagnostic plots and figures are exported automatically. Horizontal jitter in the age-class figures may vary between runs without affecting the underlying statistical results.

## Associated publication

Stockin, K.A., Gaw, S., Stainthorpe, R., Scott, J.P.R., Betty, E.L. & Hanninger, E.M.F. (in press). Essential and non-essential trace elements in endemic, endangered Hector's dolphins (Cephalorhynchus hectori) in Aotearoa New Zealand. Marine Pollution Bulletin.

https://doi.org/10.1016/j.marpolbul.2026.120728
