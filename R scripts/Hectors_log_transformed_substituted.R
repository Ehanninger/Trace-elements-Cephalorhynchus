# ============================================================
# HECTOR'S DOLPHIN TOXICOLOGY ANALYSIS
# CLEAN FINAL SCRIPT
# Metals: Cd, Cu, Zn, Se, Hg
# Excel sheet: R
# ============================================================

library(tidyverse)
library(readxl)
library(broom)
library(lmtest)
library(sandwich)
library(car)

# ============================================================
# 1. FILE PATHS
# ============================================================

file_path <- "C:/Users/ehanninger/OneDrive - Massey University/Desktop/CERG/Hectors toxicology/Hectors dolphin dataset with metadata_EH(substituted).xlsx"

output_folder <- "C:/Users/ehanninger/OneDrive - Massey University/Desktop/CERG/Hectors toxicology/Final_R_outputs_clean"

dir.create(output_folder, showWarnings = FALSE)

diagnostic_folder <- file.path(output_folder, "diagnostic_plots")
dir.create(diagnostic_folder, showWarnings = FALSE)

# ============================================================
# 2. READ AND CLEAN DATA
# ============================================================

metals <- c("Cd", "Cu", "Zn", "Se", "Hg")

df <- read_excel(file_path, sheet = "R") %>%
  mutate(
    `TBL (cm)` = na_if(as.character(`TBL (cm)`), "ND"),
    `TBL (cm)` = as.numeric(`TBL (cm)`),
    across(all_of(metals), as.numeric),
    Sex = factor(Sex),
    Organ = factor(Organ)
  )

long <- df %>%
  select(
    Organ,
    `Doc ID`,
    Sex,
    `Age class`,
    `TBL (cm)`,
    Source,
    Location,
    all_of(metals)
  ) %>%
  pivot_longer(
    cols = all_of(metals),
    names_to = "Metal",
    values_to = "Concentration_mgkg"
  )


# ============================================================
# 3. PRIMARY SEX + TBL MODELS
# log(metal) ~ Sex + TBL
# ============================================================

model_data <- long %>%
  filter(
    !is.na(Concentration_mgkg),
    Concentration_mgkg > 0,
    !is.na(Sex),
    !is.na(`TBL (cm)`)
  )

sex_tbl_coefficients <- model_data %>%
  group_by(Organ, Metal) %>%
  group_modify(~ {
    model <- lm(log(Concentration_mgkg) ~ Sex + `TBL (cm)`, data = .x)
    tidy(model)
  }) %>%
  ungroup()

sex_tbl_fit <- model_data %>%
  group_by(Organ, Metal) %>%
  group_modify(~ {
    model <- lm(log(Concentration_mgkg) ~ Sex + `TBL (cm)`, data = .x)
    glance(model)
  }) %>%
  ungroup()

write.csv(
  sex_tbl_coefficients,
  file.path(output_folder, "02_sex_TBL_model_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  sex_tbl_fit,
  file.path(output_folder, "03_sex_TBL_model_fit.csv"),
  row.names = FALSE
)

# ============================================================
# 4. DIAGNOSTIC PLOTS FOR SEX + TBL MODELS
# ============================================================

for (current_organ in unique(model_data$Organ)) {
  for (current_metal in unique(model_data$Metal)) {
    
    dat <- model_data %>%
      filter(
        Organ == current_organ,
        Metal == current_metal
      )
    
    model <- lm(log(Concentration_mgkg) ~ Sex + `TBL (cm)`, data = dat)
    
    pdf(
      file.path(
        diagnostic_folder,
        paste0("Sex_TBL_", current_organ, "_", current_metal, "_diagnostics.pdf")
      ),
      width = 8,
      height = 8
    )
    
    par(mfrow = c(2, 2))
    plot(model)
    dev.off()
  }
}

# ============================================================
# 5. SEX + TBL SENSITIVITY ANALYSES
# HC3, influence diagnostics, and flagged-observation checks
# ============================================================

get_sex_tbl_sensitivity <- function(dat) {
  
  current_organ <- as.character(unique(dat$Organ))
  current_metal <- as.character(unique(dat$Metal))
  
  dat <- dat %>%
    mutate(row_id = row_number())
  
  model <- lm(log(Concentration_mgkg) ~ Sex + `TBL (cm)`, data = dat)
  
  n <- nrow(dat)
  p <- length(coef(model))
  
  influence <- dat %>%
    mutate(
      fitted = fitted(model),
      residual = resid(model),
      standardised_residual = rstandard(model),
      studentised_residual = rstudent(model),
      cooks_distance = cooks.distance(model),
      leverage = hatvalues(model),
      influential_cooks = cooks_distance > (4 / n),
      high_leverage = leverage > (2 * p / n),
      large_studentised_residual = abs(studentised_residual) > 3,
      flagged_any = influential_cooks | high_leverage | large_studentised_residual
    )
  
  coef_original <- tidy(model) %>%
    mutate(
      Organ = current_organ,
      Metal = current_metal,
      Analysis = "Original"
    )
  
  coef_hc3 <- coeftest(model, vcov = vcovHC(model, type = "HC3")) %>%
    broom::tidy() %>%
    mutate(
      Organ = current_organ,
      Metal = current_metal,
      Analysis = "Original_HC3"
    )
  
  fit_original <- glance(model) %>%
    mutate(
      Organ = current_organ,
      Metal = current_metal,
      Analysis = "Original",
      n = n
    )
  
  vif_table <- tibble(
    Organ = current_organ,
    Metal = current_metal,
    term = names(vif(model)),
    VIF = as.numeric(vif(model))
  )
  
  flagged_rows <- influence %>%
    filter(flagged_any) %>%
    pull(row_id)
  
  if (length(flagged_rows) > 0 && nrow(dat) - length(flagged_rows) >= 5) {
    
    dat_sens <- dat %>%
      filter(!row_id %in% flagged_rows)
    
    model_sens <- lm(log(Concentration_mgkg) ~ Sex + `TBL (cm)`, data = dat_sens)
    
    coef_sens <- tidy(model_sens) %>%
      mutate(
        Organ = current_organ,
        Metal = current_metal,
        Analysis = "Sensitivity_excluding_flagged"
      )
    
    coef_sens_hc3 <- coeftest(model_sens, vcov = vcovHC(model_sens, type = "HC3")) %>%
      broom::tidy() %>%
      mutate(
        Organ = current_organ,
        Metal = current_metal,
        Analysis = "Sensitivity_excluding_flagged_HC3"
      )
    
    fit_sens <- glance(model_sens) %>%
      mutate(
        Organ = current_organ,
        Metal = current_metal,
        Analysis = "Sensitivity_excluding_flagged",
        n = nrow(dat_sens)
      )
    
  } else {
    
    coef_sens <- tibble()
    coef_sens_hc3 <- tibble()
    fit_sens <- tibble()
  }
  
  list(
    coefficients = bind_rows(coef_original, coef_hc3, coef_sens, coef_sens_hc3),
    fit = bind_rows(fit_original, fit_sens),
    influence = influence %>%
      mutate(
        Organ_checked = current_organ,
        Metal_checked = current_metal
      ),
    vif = vif_table
  )
}

sex_tbl_results_list <- model_data %>%
  group_by(Organ, Metal) %>%
  group_split() %>%
  map(get_sex_tbl_sensitivity)

sex_tbl_sensitivity_coefficients <- bind_rows(map(sex_tbl_results_list, "coefficients"))
sex_tbl_sensitivity_fit <- bind_rows(map(sex_tbl_results_list, "fit"))
sex_tbl_influence <- bind_rows(map(sex_tbl_results_list, "influence"))
sex_tbl_vif <- bind_rows(map(sex_tbl_results_list, "vif"))

write.csv(
  sex_tbl_sensitivity_coefficients,
  file.path(output_folder, "04_sex_TBL_sensitivity_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  sex_tbl_sensitivity_fit,
  file.path(output_folder, "05_sex_TBL_sensitivity_model_fit.csv"),
  row.names = FALSE
)

write.csv(
  sex_tbl_influence,
  file.path(output_folder, "06_sex_TBL_influence_table.csv"),
  row.names = FALSE
)

write.csv(
  sex_tbl_vif,
  file.path(output_folder, "07_sex_TBL_VIF.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Hg-Se TOXICOLOGICAL MODELS
#
# Question:
# Is mercury concentration associated with selenium concentration?
#
# Simple model:
# log(Hg) ~ log(Se)
#
# Adjusted model:
# log(Hg) ~ log(Se) + Sex + TBL
#
# Note:
# Sex and TBL are covariates in the adjusted model.
# Their coefficients are saved in the full output but are not
# the focus of this Hg-Se section.
# ============================================================

hgse_data <- df %>%
  filter(
    !is.na(Hg),
    !is.na(Se),
    Hg > 0,
    Se > 0
  )

get_hgse_model <- function(dat, organ_name, model_type) {
  
  dat <- dat %>%
    filter(Organ == organ_name)
  
  if (model_type == "adjusted") {
    
    dat <- dat %>%
      filter(
        !is.na(Sex),
        !is.na(`TBL (cm)`)
      )
    
    model <- lm(
      log(Hg) ~ log(Se) + Sex + `TBL (cm)`,
      data = dat
    )
    
  } else {
    
    model <- lm(
      log(Hg) ~ log(Se),
      data = dat
    )
  }
  
  dat <- dat %>%
    mutate(row_id = row_number())
  
  n <- nrow(dat)
  p <- length(coef(model))
  
  influence <- dat %>%
    mutate(
      fitted = fitted(model),
      residual = resid(model),
      standardised_residual = rstandard(model),
      studentised_residual = rstudent(model),
      cooks_distance = cooks.distance(model),
      leverage = hatvalues(model),
      influential_cooks = cooks_distance > (4 / n),
      high_leverage = leverage > (2 * p / n),
      large_studentised_residual = abs(studentised_residual) > 3,
      flagged_any = influential_cooks | high_leverage | large_studentised_residual,
      Organ_checked = organ_name,
      Model_checked = model_type
    )
  
  coef_original <- tidy(model) %>%
    mutate(
      Organ = organ_name,
      Model = model_type,
      Analysis = "Original"
    )
  
  coef_hc3 <- coeftest(
    model,
    vcov = vcovHC(model, type = "HC3")
  ) %>%
    broom::tidy() %>%
    mutate(
      Organ = organ_name,
      Model = model_type,
      Analysis = "Original_HC3"
    )
  
  fit_original <- glance(model) %>%
    mutate(
      Organ = organ_name,
      Model = model_type,
      Analysis = "Original",
      n = n
    )
  
  flagged_rows <- influence %>%
    filter(flagged_any) %>%
    pull(row_id)
  
  if (length(flagged_rows) > 0 && nrow(dat) - length(flagged_rows) >= 5) {
    
    dat_sens <- dat %>%
      filter(!row_id %in% flagged_rows)
    
    if (model_type == "adjusted") {
      
      model_sens <- lm(
        log(Hg) ~ log(Se) + Sex + `TBL (cm)`,
        data = dat_sens
      )
      
    } else {
      
      model_sens <- lm(
        log(Hg) ~ log(Se),
        data = dat_sens
      )
    }
    
    coef_sens <- tidy(model_sens) %>%
      mutate(
        Organ = organ_name,
        Model = model_type,
        Analysis = "Sensitivity_excluding_flagged"
      )
    
    coef_sens_hc3 <- coeftest(
      model_sens,
      vcov = vcovHC(model_sens, type = "HC3")
    ) %>%
      broom::tidy() %>%
      mutate(
        Organ = organ_name,
        Model = model_type,
        Analysis = "Sensitivity_excluding_flagged_HC3"
      )
    
    fit_sens <- glance(model_sens) %>%
      mutate(
        Organ = organ_name,
        Model = model_type,
        Analysis = "Sensitivity_excluding_flagged",
        n = nrow(dat_sens)
      )
    
  } else {
    
    coef_sens <- tibble()
    coef_sens_hc3 <- tibble()
    fit_sens <- tibble()
  }
  
  pdf(
    file.path(
      diagnostic_folder,
      paste0("Hg_as_response_Se_", organ_name, "_", model_type, "_diagnostics.pdf")
    ),
    width = 8,
    height = 8
  )
  
  par(mfrow = c(2, 2))
  plot(model)
  dev.off()
  
  list(
    coefficients = bind_rows(coef_original, coef_hc3, coef_sens, coef_sens_hc3),
    fit = bind_rows(fit_original, fit_sens),
    influence = influence
  )
}

hgse_results <- list(
  Kidney_simple   = get_hgse_model(hgse_data, "Kidney", "simple"),
  Kidney_adjusted = get_hgse_model(hgse_data, "Kidney", "adjusted"),
  Liver_simple    = get_hgse_model(hgse_data, "Liver", "simple"),
  Liver_adjusted  = get_hgse_model(hgse_data, "Liver", "adjusted")
)

# Full output: contains log(Se), Sex, and TBL terms
hgse_coefficients_full <- bind_rows(map(hgse_results, "coefficients"))

# Main Hg-Se output: only the selenium term
hgse_coefficients_main <- hgse_coefficients_full %>%
  filter(term == "log(Se)")

hgse_fit <- bind_rows(map(hgse_results, "fit"))

hgse_influence <- bind_rows(map(hgse_results, "influence"))

write.csv(
  hgse_coefficients_main,
  file.path(output_folder, "08_Hg_Se_MAIN_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  hgse_coefficients_full,
  file.path(output_folder, "08_Hg_Se_FULL_coefficients.csv"),
  row.names = FALSE
)

write.csv(
  hgse_fit,
  file.path(output_folder, "09_Hg_Se_model_fit.csv"),
  row.names = FALSE
)

write.csv(
  hgse_influence,
  file.path(output_folder, "10_Hg_Se_influence_table.csv"),
  row.names = FALSE
)

# ============================================================
# 6A. Hg-Se FIGURE
# Unadjusted and adjusted associations
#
# Top row:
#   Simple models: log(Hg) ~ log(Se)
#
# Bottom row:
#   Adjusted partial-residual relationships from:
#   log(Hg) ~ log(Se) + Sex + TBL
# ============================================================

library(patchwork)


# ------------------------------------------------------------
# Function for formatting p-values
# ------------------------------------------------------------

format_p <- function(p) {
  if (p < 0.001) {
    "p < 0.001"
  } else {
    paste0("p = ", formatC(p, format = "f", digits = 3))
  }
}


# ------------------------------------------------------------
# Function for simple regression panels
# ------------------------------------------------------------

make_simple_hgse_plot <- function(dat, organ_name, panel_letter) {
  
  plot_dat <- dat %>%
    filter(Organ == organ_name) %>%
    mutate(
      log_Hg = log(Hg),
      log_Se = log(Se)
    )
  
  model <- lm(log_Hg ~ log_Se, data = plot_dat)
  
  model_summary <- summary(model)
  
  intercept <- coef(model)[1]
  slope <- coef(model)[2]
  slope_se <- model_summary$coefficients["log_Se", "Std. Error"]
  slope_p <- model_summary$coefficients["log_Se", "Pr(>|t|)"]
  r_squared <- model_summary$r.squared
  
  annotation <- paste0(
    "\u03b2 = ", formatC(slope, format = "f", digits = 3),
    "\nSE = ", formatC(slope_se, format = "f", digits = 3),
    "\nR\u00b2 = ", formatC(r_squared, format = "f", digits = 3),
    "\n", format_p(slope_p)
  )
  
  ggplot(
    plot_dat,
    aes(x = log_Se, y = log_Hg)
  ) +
    geom_point(
      size = 2.2,
      alpha = 0.85
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.9
    ) +
    annotate(
      "text",
      x = min(plot_dat$log_Se, na.rm = TRUE),
      y = max(plot_dat$log_Hg, na.rm = TRUE),
      label = annotation,
      hjust = 0,
      vjust = 1,
      size = 3.6
    ) +
    labs(
      title = paste0(panel_letter, "  ", organ_name, ": unadjusted"),
      x = "log selenium concentration (mg/kg)",
      y = "log mercury concentration (mg/kg)"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0),
      axis.title = element_text(size = 11)
    )
}


# ------------------------------------------------------------
# Function for adjusted partial-residual panels
# ------------------------------------------------------------

make_adjusted_hgse_plot <- function(dat, organ_name, panel_letter) {
  
  plot_dat <- dat %>%
    filter(
      Organ == organ_name,
      !is.na(Sex),
      !is.na(`TBL (cm)`)
    ) %>%
    mutate(
      log_Hg = log(Hg),
      log_Se = log(Se)
    )
  
  model <- lm(
    log_Hg ~ log_Se + Sex + `TBL (cm)`,
    data = plot_dat
  )
  
  model_summary <- summary(model)
  
  slope <- coef(model)["log_Se"]
  slope_se <- model_summary$coefficients["log_Se", "Std. Error"]
  slope_p <- model_summary$coefficients["log_Se", "Pr(>|t|)"]
  
  # Component-plus-residual values for log(Se)
  plot_dat <- plot_dat %>%
    mutate(
      partial_residual =
        residuals(model) + slope * log_Se
    )
  
  annotation <- paste0(
    "Adjusted for sex and TBL",
    "\n\u03b2 = ", formatC(slope, format = "f", digits = 3),
    "\nSE = ", formatC(slope_se, format = "f", digits = 3),
    "\n", format_p(slope_p)
  )
  
  ggplot(
    plot_dat,
    aes(x = log_Se, y = partial_residual)
  ) +
    geom_point(
      size = 2.2,
      alpha = 0.85
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.9
    ) +
    annotate(
      "text",
      x = min(plot_dat$log_Se, na.rm = TRUE),
      y = max(plot_dat$partial_residual, na.rm = TRUE),
      label = annotation,
      hjust = 0,
      vjust = 1,
      size = 3.6
    ) +
    labs(
      title = paste0(panel_letter, "  ", organ_name, ": adjusted"),
      x = "log selenium concentration (mg/kg)",
      y = "Partial residual for log mercury"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0),
      axis.title = element_text(size = 11)
    )
}


# ------------------------------------------------------------
# Create individual panels
# ------------------------------------------------------------

plot_A <- make_simple_hgse_plot(
  hgse_data,
  organ_name = "Kidney",
  panel_letter = "A"
)

plot_B <- make_simple_hgse_plot(
  hgse_data,
  organ_name = "Liver",
  panel_letter = "B"
)

plot_C <- make_adjusted_hgse_plot(
  hgse_data,
  organ_name = "Kidney",
  panel_letter = "C"
)

plot_D <- make_adjusted_hgse_plot(
  hgse_data,
  organ_name = "Liver",
  panel_letter = "D"
)


# ------------------------------------------------------------
# Combine figure
# ------------------------------------------------------------

hgse_figure <- (plot_A | plot_B) /
  (plot_C | plot_D)

hgse_figure

ggsave(
  filename = file.path(
    output_folder,
    "11_Hg_Se_unadjusted_and_adjusted_figure.pdf"
  ),
  plot = hgse_figure,
  width = 11,
  height = 9,
  units = "in"
)

ggsave(
  filename = file.path(
    output_folder,
    "11_Hg_Se_unadjusted_and_adjusted_figure.tiff"
  ),
  plot = hgse_figure,
  width = 11,
  height = 9,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

