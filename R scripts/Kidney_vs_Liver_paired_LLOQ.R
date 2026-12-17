setwd("C:/Users/ehanninger/OneDrive - Massey University/Desktop/Cerg/Hectors toxicology")


# ============================================================
# KIDNEY VS LIVER: MEANS AND MEDIANS
# Both sexes combined | Paired by Doc ID
# ============================================================

packages <- c("readxl", "dplyr", "tidyr")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)

# 1. LOAD DATA

file_path <- paste0(
  "C:/Users/ehanninger/OneDrive - Massey University/",
  "Desktop/CERG/Hectors toxicology/",
  "Hectors dolphin dataset with metadata_EH(substituted).xlsx"
)

dat <- read_excel(file_path, sheet = "R")

elements <- c("Cd", "Cu", "Hg", "Se", "Zn")

dat <- dat %>%
  mutate(
    `Doc ID` = trimws(as.character(`Doc ID`)),
    Organ = tolower(trimws(as.character(Organ)))
  ) %>%
  filter(Organ %in% c("kidney", "liver"))

for (el in elements) {
  dat[[el]] <- as.numeric(as.character(dat[[el]]))
}

# 2. CHECK DUPLICATES

duplicates <- dat %>%
  count(`Doc ID`, Organ) %>%
  filter(n > 1)

if (nrow(duplicates) > 0) {
  print(duplicates)
  stop("Duplicate Doc ID / organ combinations.")
}

# 3. MATCH KIDNEY AND LIVER BY INDIVIDUAL

paired <- dat %>%
  select(`Doc ID`, Organ, all_of(elements)) %>%
  pivot_wider(
    names_from = Organ,
    values_from = all_of(elements),
    names_sep = "_"
  )

# 4. ANALYSIS SETTINGS

set.seed(123)
B <- 20000

# Descriptive statistics only: filter each tissue within the matched cohort.
lloq <- data.frame(Element = c("Cd", "Cu", "Hg", "Se", "Zn"),
                   Kidney = c(0.03, 0.24, 0.15, 0.24, 0.24),
                   Liver = c(0.02, 0.30, 0.12, 0.30, 0.30))
above_lloq <- function(x, el, tissue) {
  x[is.finite(x) & x >= lloq[match(el, lloq$Element), tissue]]
}

# 5. ANALYSE EACH ELEMENT

results <- lapply(elements, function(el) {
  
  kidney <- paired[[paste0(el, "_kidney")]]
  liver <- paired[[paste0(el, "_liver")]]
  
  valid <- is.finite(kidney) & is.finite(liver)
  
  kidney <- kidney[valid]
  liver <- liver[valid]

    kidney_desc <- above_lloq(kidney, el, "Kidney")
    liver_desc <- above_lloq(liver, el, "Liver")
  
  d <- kidney - liver
  n <- length(d)
  
  if (n < 3) {
    stop(paste("Insufficient pairs for", el))
  }
  
  # ASSUMPTIONS / DATA CHECKS
  
  normality_p <- shapiro.test(d)$p.value
  zero_differences <- sum(d == 0)
  
  # MEANS: PAIRED BOOTSTRAP
  # Resample paired differences, not individual tissues.
  
  boot_means <- replicate(
    B,
    mean(sample(d, size = n, replace = TRUE))
  )
  
  mean_ci <- quantile(
    boot_means,
    probs = c(0.025, 0.975),
    names = FALSE
  )
  
  mean_significant <- (
    mean_ci[1] > 0 || mean_ci[2] < 0
  )
  
  # MEDIANS: EXACT PAIRED SIGN TEST
  # No normality or symmetry assumption.
  
  positive <- sum(d > 0)
  negative <- sum(d < 0)
  
  sign_result <- binom.test(
    positive,
    positive + negative,
    p = 0.5,
    alternative = "two.sided"
  )
  
  data.frame(
    Element = el,
    N_pairs = n,
      N_kidney_above_LLOQ = length(kidney_desc),
      N_liver_above_LLOQ = length(liver_desc),
    
    Kidney_mean = mean(kidney_desc),
    Liver_mean = mean(liver_desc),
    Kidney_SD = sd(kidney_desc),
    Liver_SD = sd(liver_desc),
    
    Kidney_median = median(kidney_desc),
    Liver_median = median(liver_desc),
    
    Mean_difference = mean(d),
    Mean_CI_lower = mean_ci[1],
    Mean_CI_upper = mean_ci[2],
    Mean_CI_excludes_zero = mean_significant,
    
    Median_paired_difference = median(d),
    Median_p_raw = sign_result$p.value,
    
    Shapiro_p = normality_p,
    Zero_differences = zero_differences
  )
})

results <- bind_rows(results)

# 6. HOLM CORRECTION FOR MEDIAN TESTS

results$Median_p_Holm <- p.adjust(
  results$Median_p_raw,
  method = "holm"
)

results$Median_significant <- (
  results$Median_p_Holm < 0.05
)

# 7. PRINT RESULTS

options(width = 250)

cat("\n===== DESCRIPTIVE STATISTICS =====\n")
print(
  results[, c(
    "Element", "N_pairs",
    "N_kidney_above_LLOQ", "N_liver_above_LLOQ",
    "Kidney_mean", "Liver_mean",
    "Kidney_SD", "Liver_SD",
    "Kidney_median", "Liver_median"
  )],
  row.names = FALSE,
  digits = 5
)

cat("\n===== MEAN COMPARISONS: PAIRED BOOTSTRAP =====\n")
print(
  results[, c(
    "Element", "Mean_difference",
    "Mean_CI_lower", "Mean_CI_upper",
    "Mean_CI_excludes_zero"
  )],
  row.names = FALSE,
  digits = 6
)

cat("\n===== MEDIAN COMPARISONS: PAIRED SIGN TEST =====\n")
print(
  results[, c(
    "Element", "Median_paired_difference",
    "Median_p_raw", "Median_p_Holm",
    "Median_significant"
  )],
  row.names = FALSE,
  digits = 6
)

cat("\n===== ASSUMPTION / DATA CHECKS =====\n")
print(
  results[, c(
    "Element", "N_pairs",
    "N_kidney_above_LLOQ", "N_liver_above_LLOQ",
    "Shapiro_p", "Zero_differences"
  )],
  row.names = FALSE,
  digits = 6
)

# 8. SAVE RESULTS

write.csv(
  results,
  "kidney_liver_mean_median_results_paired_LLOQ.csv",
  row.names = FALSE
)

cat("\nAnalysis complete.\n")




# ============================================================
# KIDNEY VS LIVER: FEMALES AND MALES SEPARATELY
# Means, medians, assumptions, significance
# ============================================================

packages <- c("readxl", "dplyr", "tidyr", "lawstat")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(lawstat)

# 1. LOAD DATA

file_path <- paste0(
  "C:/Users/ehanninger/OneDrive - Massey University/",
  "Desktop/CERG/Hectors toxicology/",
  "Hectors dolphin dataset with metadata_EH(substituted).xlsx"
)

dat <- read_excel(file_path, sheet = "R")

# Check the actual sex column and coding
print(names(dat))
print(unique(dat$Sex))

elements <- c("Cd", "Cu", "Hg", "Se", "Zn")

# 2. PREPARE DATA

dat <- dat %>%
  mutate(
    `Doc ID` = trimws(as.character(`Doc ID`)),
    Organ = tolower(trimws(as.character(Organ))),
    Sex = tolower(trimws(as.character(Sex))),
    Sex = case_when(
      Sex %in% c("f", "female") ~ "Female",
      Sex %in% c("m", "male") ~ "Male",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    Organ %in% c("kidney", "liver"),
    !is.na(Sex)
  )

for (el in elements) {
  dat[[el]] <- as.numeric(as.character(dat[[el]]))
}

# Check duplicate samples and inconsistent sex labels

duplicates <- dat %>%
  count(`Doc ID`, Organ) %>%
  filter(n > 1)

if (nrow(duplicates) > 0) {
  print(duplicates)
  stop("Duplicate Doc ID / organ combinations.")
}

sex_conflicts <- dat %>%
  group_by(`Doc ID`) %>%
  summarise(n_sexes = n_distinct(Sex), .groups = "drop") %>%
  filter(n_sexes > 1)

if (nrow(sex_conflicts) > 0) {
  print(sex_conflicts)
  stop("Inconsistent sex labels for matched samples.")
}

paired <- dat %>%
  select(`Doc ID`, Sex, Organ, all_of(elements)) %>%
  pivot_wider(
    names_from = Organ,
    values_from = all_of(elements),
    names_sep = "_"
  )

# 3. ANALYSIS

set.seed(123)
B <- 20000

results <- list()

for (sex_group in c("Female", "Male")) {
  
  sub <- paired %>% filter(Sex == sex_group)
  
  for (el in elements) {
    
    kidney <- sub[[paste0(el, "_kidney")]]
    liver  <- sub[[paste0(el, "_liver")]]
    
    valid <- is.finite(kidney) & is.finite(liver)
    
    kidney <- kidney[valid]
    liver <- liver[valid]

    kidney_desc <- above_lloq(kidney, el, "Kidney")
    liver_desc <- above_lloq(liver, el, "Liver")
    
    d <- kidney - liver
    n <- length(d)
    
    if (n < 3) {
      warning(paste("Too few pairs:", sex_group, el))
      next
    }
    
    # ASSUMPTIONS
    shapiro_p <- shapiro.test(d)$p.value
    
    symmetry_p <- tryCatch(
      lawstat::symmetry.test(
        d, option = "MGG"
      )$p.value,
      error = function(e) NA_real_
    )
    
    # MEAN COMPARISON
    # Paired t-test if normality not rejected.
    # Otherwise bootstrap CI of paired mean difference.
    # Bonferroni adjustment across five elements.
    
    if (shapiro_p >= 0.05) {
      
      mean_test <- t.test(
        kidney, liver,
        paired = TRUE,
        conf.level = 0.99
      )
      
      mean_method <- "Paired t-test"
      mean_p <- mean_test$p.value
      mean_ci <- mean_test$conf.int
      
    } else {
      
      boot_means <- replicate(
        B,
        mean(sample(d, n, replace = TRUE))
      )
      
      mean_ci <- quantile(
        boot_means,
        probs = c(0.005, 0.995),
        names = FALSE
      )
      
      mean_method <- "Paired bootstrap"
      mean_p <- NA_real_
    }
    
    mean_significant <- (
      mean_ci[1] > 0 || mean_ci[2] < 0
    )
    
    # MEDIAN COMPARISON
    # Wilcoxon if symmetry not rejected.
    # Sign test otherwise.
    
    if (!is.na(symmetry_p) && symmetry_p >= 0.05) {
      
      median_test <- wilcox.test(
        kidney, liver,
        paired = TRUE,
        exact = FALSE
      )
      
      median_method <- "Paired Wilcoxon"
      median_p <- median_test$p.value
      
    } else {
      
      positive <- sum(d > 0)
      negative <- sum(d < 0)
      
      median_test <- binom.test(
        positive,
        positive + negative,
        p = 0.5
      )
      
      median_method <- "Paired sign test"
      median_p <- median_test$p.value
    }
    
    results[[length(results) + 1]] <- data.frame(
      Sex = sex_group,
      Element = el,
      N_pairs = n,
      N_kidney_above_LLOQ = length(kidney_desc),
      N_liver_above_LLOQ = length(liver_desc),
      
      Kidney_mean = mean(kidney_desc),
      Liver_mean = mean(liver_desc),
      Kidney_SD = sd(kidney_desc),
      Liver_SD = sd(liver_desc),
      
      Kidney_median = median(kidney_desc),
      Liver_median = median(liver_desc),
      
      Mean_paired_difference = mean(d),
      Mean_method = mean_method,
      Mean_p_raw = mean_p,
      Mean_CI_lower = mean_ci[1],
      Mean_CI_upper = mean_ci[2],
      Mean_significant = mean_significant,
      
      Median_paired_difference = median(d),
      Median_method = median_method,
      Median_p_raw = median_p,
      
      Shapiro_p = shapiro_p,
      Symmetry_p = symmetry_p,
      Zero_differences = sum(d == 0)
    )
  }
}

results <- bind_rows(results)

# 4. MULTIPLE-COMPARISON CORRECTION
# Holm correction for median tests within each sex.
# Mean tests use 99% confidence intervals.

results <- results %>%
  group_by(Sex) %>%
  mutate(
    Median_p_Holm = p.adjust(
      Median_p_raw,
      method = "holm"
    ),
    Median_significant = Median_p_Holm < 0.05
  ) %>%
  ungroup()

# 5. PRINT RESULTS

options(width = 250)

for (sex_group in c("Female", "Male")) {
  
  x <- results %>% filter(Sex == sex_group)
  
  cat("\n====================================\n")
  cat("SEX:", sex_group, "\n")
  cat("====================================\n")
  
  cat("\nDESCRIPTIVE STATISTICS\n")
  print(
    as.data.frame(x[, c(
      "Element", "N_pairs",
    "N_kidney_above_LLOQ", "N_liver_above_LLOQ",
      "Kidney_mean", "Liver_mean",
      "Kidney_SD", "Liver_SD",
      "Kidney_median", "Liver_median"
    )]),
    row.names = FALSE,
    digits = 5
  )
  
  cat("\nMEAN COMPARISONS\n")
  print(
    as.data.frame(x[, c(
      "Element", "Mean_method",
      "Mean_paired_difference",
      "Mean_p_raw",
      "Mean_CI_lower", "Mean_CI_upper",
      "Mean_significant"
    )]),
    row.names = FALSE,
    digits = 6
  )
  
  cat("\nMEDIAN COMPARISONS\n")
  print(
    as.data.frame(x[, c(
      "Element", "Median_method",
      "Median_paired_difference",
      "Median_p_raw",
      "Median_p_Holm",
      "Median_significant"
    )]),
    row.names = FALSE,
    digits = 6
  )
  
  cat("\nASSUMPTION CHECKS\n")
  print(
    as.data.frame(x[, c(
      "Element", "N_pairs",
    "N_kidney_above_LLOQ", "N_liver_above_LLOQ",
      "Shapiro_p", "Symmetry_p",
      "Zero_differences"
    )]),
    row.names = FALSE,
    digits = 6
  )
}

# 6. SAVE

write.csv(
  results,
  "kidney_liver_comparison_by_sex_paired_LLOQ.csv",
  row.names = FALSE
)

cat("\nAnalysis complete.\n")

