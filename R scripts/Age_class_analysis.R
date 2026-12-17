# ============================================================
# HECTOR'S DOLPHIN TOXICOLOGY ANALYSIS
# AGE-CLASS ANALYSIS
#
# Grouping variable: Age_class_revised
# Metals: Cd, Cu, Zn, Se, Hg
# Organs: analysed separately
# Excel sheet: R
#
# Statistical analysis:
# 1. Descriptive statistics
# 2. Kruskal-Wallis tests
# 3. Dunn's post hoc tests
# 4. Holm correction for multiple pairwise comparisons
# 5. Box-and-whisker plots with jittered raw observations
# ============================================================

# ============================================================
# 0. PACKAGES
# ============================================================

# Install these once if required:
#
# install.packages(c(
#   "tidyverse",
#   "readxl",
#   "rstatix",
#   "ggpubr"
# ))

library(tidyverse)
library(readxl)
library(rstatix)
library(ggpubr)


# ============================================================
# 1. FILE PATHS
# ============================================================

file_path <- paste0(
  "C:/Users/ehanninger/OneDrive - Massey University/",
  "Desktop/CERG/Hectors toxicology/",
  "Hectors dolphin dataset with metadata_EH(substituted).xlsx"
)

output_folder <- paste0(
  "C:/Users/ehanninger/OneDrive - Massey University/",
  "Desktop/CERG/Hectors toxicology/",
  "Age_class_revised_outputs"
)

plot_folder <- file.path(
  output_folder,
  "boxplots"
)

combined_plot_folder <- file.path(
  output_folder,
  "combined_figures"
)

dir.create(
  output_folder,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  plot_folder,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  combined_plot_folder,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2. USER SETTINGS
# ============================================================

metals <- c(
  "Cd",
  "Cu",
  "Zn",
  "Se",
  "Hg"
)

# Original concentration scale is used by default, matching
# the example figure.
#
# Change to TRUE if log10-scaled y-axes are later required.
use_log10_y_axis <- FALSE

# Adjusted p-value threshold used to display brackets.
significance_threshold <- 0.05


# ============================================================
# 3. READ AND CHECK DATA
# ============================================================

df_raw <- read_excel(
  file_path,
  sheet = "R"
)

required_columns <- c(
  "Organ",
  "Doc ID",
  "Sex",
  "TBL (cm)",
  "Age_class_revised",
  metals
)

missing_columns <- setdiff(
  required_columns,
  names(df_raw)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "The following required columns are missing from the Excel sheet: ",
      paste(missing_columns, collapse = ", ")
    )
  )
}


# ============================================================
# 4. CLEAN DATA
# ============================================================

df <- df_raw %>%
  mutate(
    `TBL (cm)` = na_if(
      as.character(`TBL (cm)`),
      "ND"
    ),
    `TBL (cm)` = as.numeric(`TBL (cm)`),
    
    across(
      all_of(metals),
      ~ suppressWarnings(as.numeric(.x))
    ),
    
    Organ = str_squish(
      as.character(Organ)
    ),
    
    Sex = str_squish(
      as.character(Sex)
    ),
    
    Age_class_revised = str_squish(
      as.character(Age_class_revised)
    ),
    
    Age_class_revised = na_if(
      Age_class_revised,
      ""
    ),
    
    Age_class_revised = na_if(
      Age_class_revised,
      "NA"
    ),
    
    Age_class_revised = na_if(
      Age_class_revised,
      "N/A"
    )
  )


# Preserve the order in which age classes occur in the Excel file.
age_class_levels <- df %>%
  filter(
    !is.na(Age_class_revised)
  ) %>%
  distinct(
    Age_class_revised
  ) %>%
  pull(
    Age_class_revised
  )

df <- df %>%
  mutate(
    Age_class_revised = factor(
      Age_class_revised,
      levels = c(
        "Neonate",
        "Juvenile",
        "Subadult",
        "Adult"
      ),
      ordered = TRUE
    ),
    Organ = factor(Organ)
  )

# ============================================================
# 5. CONVERT TO LONG FORMAT
# ============================================================

long <- df %>%
  select(
    Organ,
    `Doc ID`,
    Sex,
    `Age class`,
    Age_class_revised,
    `TBL (cm)`,
    Source,
    Location,
    all_of(metals)
  ) %>%
  pivot_longer(
    cols = all_of(metals),
    names_to = "Metal",
    values_to = "Concentration_mgkg"
  ) %>%
  mutate(
    Metal = factor(
      Metal,
      levels = metals
    )
  )


# ============================================================
# 6. DATA USED FOR AGE-CLASS ANALYSIS
# ============================================================

age_class_data <- long %>%
  filter(
    !is.na(Organ),
    !is.na(Metal),
    !is.na(Age_class_revised),
    !is.na(Concentration_mgkg)
  ) %>%
  droplevels()


# Export the complete analysis dataset.
write.csv(
  age_class_data,
  file.path(
    output_folder,
    "01_age_class_analysis_data.csv"
  ),
  row.names = FALSE
)




# ============================================================
# CHECK AGE-CLASS TEST ASSUMPTIONS
# Uses existing object: long
# ============================================================

age_check_data <- long %>%
  filter(
    !is.na(Organ),
    !is.na(Metal),
    !is.na(Concentration_mgkg),
    !is.na(`Age class`)
  ) %>%
  mutate(
    `Age class` = factor(
      `Age class`,
      levels = c("Neonate", "Juvenile", "Subadult", "Adult")
    )
  )

assumption_results <- age_check_data %>%
  group_by(Organ, Metal) %>%
  group_modify(~ {
    
    dat <- .x
    
    model <- lm(
      Concentration_mgkg ~ `Age class`,
      data = dat
    )
    
    shapiro_result <- shapiro.test(residuals(model))
    
    levene_result <- car::leveneTest(
      Concentration_mgkg ~ `Age class`,
      data = dat,
      center = median
    )
    
    tibble(
      total_n = nrow(dat),
      Shapiro_W = unname(shapiro_result$statistic),
      Shapiro_p = shapiro_result$p.value,
      Levene_F = levene_result$`F value`[1],
      Levene_p = levene_result$`Pr(>F)`[1],
      residuals_approximately_normal =
        shapiro_result$p.value >= 0.05,
      variances_approximately_equal =
        levene_result$`Pr(>F)`[1] >= 0.05,
      interpretation = case_when(
        shapiro_result$p.value >= 0.05 &
          levene_result$`Pr(>F)`[1] >= 0.05 ~
          "One-way ANOVA assumptions appear acceptable",
        
        shapiro_result$p.value >= 0.05 &
          levene_result$`Pr(>F)`[1] < 0.05 ~
          "Normal residuals but unequal variances: consider Welch ANOVA",
        
        shapiro_result$p.value < 0.05 ~
          "Residual normality not supported: Kruskal-Wallis is defensible",
        
        TRUE ~
          "Inspect diagnostic plots"
      )
    )
  }) %>%
  ungroup()

print(assumption_results)

write.csv(
  assumption_results,
  file.path(
    output_folder,
    "Age_class_assumption_checks.csv"
  ),
  row.names = FALSE
)



# ============================================================
# 7. SAMPLE SIZES AND DESCRIPTIVE STATISTICS
# ============================================================

age_class_descriptive_statistics <- age_class_data %>%
  group_by(
    Organ,
    Metal,
    Age_class_revised
  ) %>%
  summarise(
    n = n(),
    n_unique_animals = n_distinct(`Doc ID`),
    
    minimum = min(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    first_quartile = quantile(
      Concentration_mgkg,
      probs = 0.25,
      na.rm = TRUE
    ),
    
    median = median(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    third_quartile = quantile(
      Concentration_mgkg,
      probs = 0.75,
      na.rm = TRUE
    ),
    
    maximum = max(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    IQR = IQR(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    mean = mean(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    standard_deviation = sd(
      Concentration_mgkg,
      na.rm = TRUE
    ),
    
    standard_error = standard_deviation / sqrt(n),
    
    .groups = "drop"
  )

write.csv(
  age_class_descriptive_statistics,
  file.path(
    output_folder,
    "02_age_class_descriptive_statistics.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 8. DATA AVAILABILITY TABLE
#
# This shows whether each organ-metal combination contains
# enough age classes for statistical analysis.
# ============================================================

age_class_data_availability <- age_class_data %>%
  group_by(
    Organ,
    Metal
  ) %>%
  summarise(
    total_n = n(),
    number_of_age_classes = n_distinct(
      Age_class_revised
    ),
    smallest_group_n = min(
      table(Age_class_revised)
    ),
    largest_group_n = max(
      table(Age_class_revised)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    analysis_possible = number_of_age_classes >= 2
  )

write.csv(
  age_class_data_availability,
  file.path(
    output_folder,
    "03_age_class_data_availability.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 9. SAFE KRUSKAL-WALLIS FUNCTION
# ============================================================

run_kruskal_wallis <- function(dat) {
  
  current_organ <- as.character(
    unique(dat$Organ)
  )
  
  current_metal <- as.character(
    unique(dat$Metal)
  )
  
  dat <- dat %>%
    filter(
      !is.na(Age_class_revised),
      !is.na(Concentration_mgkg)
    ) %>%
    droplevels()
  
  number_of_groups <- n_distinct(
    dat$Age_class_revised
  )
  
  if (number_of_groups < 2) {
    
    return(
      tibble(
        Organ = current_organ,
        Metal = current_metal,
        statistic = NA_real_,
        df = NA_real_,
        p = NA_real_,
        method = "Kruskal-Wallis",
        total_n = nrow(dat),
        number_of_age_classes = number_of_groups,
        test_completed = FALSE,
        error_message = "Fewer than two age classes"
      )
    )
  }
  
  tryCatch(
    {
      
      result <- kruskal.test(
        Concentration_mgkg ~ Age_class_revised,
        data = dat
      )
      
      tibble(
        Organ = current_organ,
        Metal = current_metal,
        statistic = unname(
          result$statistic
        ),
        df = unname(
          result$parameter
        ),
        p = result$p.value,
        method = result$method,
        total_n = nrow(dat),
        number_of_age_classes = number_of_groups,
        test_completed = TRUE,
        error_message = NA_character_
      )
    },
    
    error = function(e) {
      
      tibble(
        Organ = current_organ,
        Metal = current_metal,
        statistic = NA_real_,
        df = NA_real_,
        p = NA_real_,
        method = "Kruskal-Wallis",
        total_n = nrow(dat),
        number_of_age_classes = number_of_groups,
        test_completed = FALSE,
        error_message = conditionMessage(e)
      )
    }
  )
}


# ============================================================
# 10. RUN KRUSKAL-WALLIS TESTS
# ============================================================

kruskal_results <- age_class_data %>%
  group_by(
    Organ,
    Metal
  ) %>%
  group_split() %>%
  map_dfr(
    run_kruskal_wallis
  ) %>%
  mutate(
    p_display = case_when(
      is.na(p) ~ NA_character_,
      p < 0.0001 ~ "<0.0001",
      TRUE ~ formatC(
        p,
        format = "f",
        digits = 4
      )
    ),
    
    significant = case_when(
      is.na(p) ~ NA,
      p < 0.05 ~ TRUE,
      TRUE ~ FALSE
    )
  )

write.csv(
  kruskal_results,
  file.path(
    output_folder,
    "04_Kruskal_Wallis_results.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 11. SAFE DUNN POST HOC FUNCTION
# ============================================================

run_dunn_test <- function(dat) {
  
  current_organ <- as.character(
    unique(dat$Organ)
  )
  
  current_metal <- as.character(
    unique(dat$Metal)
  )
  
  dat <- dat %>%
    filter(
      !is.na(Age_class_revised),
      !is.na(Concentration_mgkg)
    ) %>%
    droplevels()
  
  number_of_groups <- n_distinct(
    dat$Age_class_revised
  )
  
  if (number_of_groups < 2) {
    return(
      tibble()
    )
  }
  
  tryCatch(
    {
      
      dat %>%
        dunn_test(
          Concentration_mgkg ~ Age_class_revised,
          p.adjust.method = "holm"
        ) %>%
        mutate(
          Organ = current_organ,
          Metal = current_metal
        ) %>%
        select(
          Organ,
          Metal,
          everything()
        )
    },
    
    error = function(e) {
      
      tibble(
        Organ = current_organ,
        Metal = current_metal,
        .y. = "Concentration_mgkg",
        group1 = NA_character_,
        group2 = NA_character_,
        n1 = NA_integer_,
        n2 = NA_integer_,
        statistic = NA_real_,
        p = NA_real_,
        p.adj = NA_real_,
        p.adj.signif = NA_character_,
        error_message = conditionMessage(e)
      )
    }
  )
}


# ============================================================
# 12. RUN DUNN POST HOC TESTS
# ============================================================

dunn_results <- age_class_data %>%
  group_by(
    Organ,
    Metal
  ) %>%
  group_split() %>%
  map_dfr(
    run_dunn_test
  )

if (nrow(dunn_results) > 0) {
  
  if (!"error_message" %in% names(dunn_results)) {
    dunn_results$error_message <- NA_character_
  }
  
  dunn_results <- dunn_results %>%
    mutate(
      p_display = case_when(
        is.na(p) ~ NA_character_,
        p < 0.0001 ~ "<0.0001",
        TRUE ~ formatC(
          p,
          format = "f",
          digits = 4
        )
      ),
      
      p_adjusted_display = case_when(
        is.na(p.adj) ~ NA_character_,
        p.adj < 0.0001 ~ "<0.0001",
        TRUE ~ formatC(
          p.adj,
          format = "f",
          digits = 4
        )
      ),
      
      significant_holm = case_when(
        is.na(p.adj) ~ NA,
        p.adj <= significance_threshold ~ TRUE,
        TRUE ~ FALSE
      )
    )
}

write.csv(
  dunn_results,
  file.path(
    output_folder,
    "05_Dunn_posthoc_Holm_results.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 13. EXPORT SIGNIFICANT PAIRWISE COMPARISONS
# ============================================================

significant_dunn_results <- dunn_results %>%
  filter(
    !is.na(p.adj),
    p.adj <= significance_threshold
  )

write.csv(
  significant_dunn_results,
  file.path(
    output_folder,
    "06_Dunn_significant_Holm_comparisons.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 14. FORMAT P-VALUES FOR PLOT ANNOTATIONS
# ============================================================

format_adjusted_p <- function(p_value) {
  
  case_when(
    is.na(p_value) ~ NA_character_,
    p_value < 0.0001 ~ "Holm-adjusted p < 0.0001",
    TRUE ~ paste0(
      "Holm-adjusted p = ",
      formatC(
        p_value,
        format = "f",
        digits = 4
      )
    )
  )
}


# ============================================================
# 15. FUNCTION TO CREATE AN INDIVIDUAL BOXPLOT
# ============================================================

create_age_class_plot <- function(
    dat,
    dunn_table,
    organ_name,
    metal_name
) {
  
  plot_dat <- dat %>%
    filter(
      as.character(Organ) == organ_name,
      as.character(Metal) == metal_name,
      !is.na(Age_class_revised),
      !is.na(Concentration_mgkg)
    ) %>%
    droplevels()
  
  if (nrow(plot_dat) == 0) {
    return(NULL)
  }
  
  group_counts <- plot_dat %>%
    count(
      Age_class_revised,
      name = "n"
    )
  
  axis_labels <- setNames(
    paste0(
      group_counts$Age_class_revised,
      "\n(n=",
      group_counts$n,
      ")"
    ),
    group_counts$Age_class_revised
  )
  
  plot_title <- paste0(
    organ_name,
    " ",
    metal_name
  )
  
  y_axis_title <- paste0(
    organ_name,
    " ",
    metal_name,
    " concentration (mg/kg)"
  )
  
  maximum_y <- max(
    plot_dat$Concentration_mgkg,
    na.rm = TRUE
  )
  
  minimum_y <- min(
    plot_dat$Concentration_mgkg,
    na.rm = TRUE
  )
  
  y_range <- maximum_y - minimum_y
  
  if (
    !is.finite(y_range) ||
    y_range <= 0
  ) {
    y_range <- max(
      abs(maximum_y),
      1
    )
  }
  
  comparison_table <- dunn_table %>%
    filter(
      Organ == organ_name,
      Metal == metal_name,
      !is.na(p.adj),
      p.adj <= significance_threshold
    ) %>%
    arrange(
      p.adj
    )
  
  if (nrow(comparison_table) > 0) {
    
    comparison_table <- comparison_table %>%
      mutate(
        y.position = maximum_y +
          seq_len(n()) * y_range * 0.12,
        
        p_label = format_adjusted_p(
          p.adj
        )
      )
  }
  
  plot_object <- ggplot(
    plot_dat,
    aes(
      x = Age_class_revised,
      y = Concentration_mgkg
    )
  ) +
    
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      linewidth = 0.7,
      fill = "white"
    ) +
    
    geom_jitter(
      aes(
        group = Age_class_revised
      ),
      width = 0.12,
      height = 0,
      size = 2.4,
      alpha = 0.75
    ) +
    
    scale_x_discrete(
      labels = axis_labels,
      drop = TRUE
    ) +
    
    labs(
      title = plot_title,
      x = NULL,
      y = y_axis_title
    ) +
    
    theme_classic(
      base_size = 12
    ) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0
      ),
      
      axis.title.y = element_text(
        face = "bold"
      ),
      
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5,
        vjust = 1
      ),
      
      plot.margin = margin(
        t = 15,
        r = 15,
        b = 10,
        l = 10
      )
    )
  
  if (use_log10_y_axis) {
    
    if (
      all(
        plot_dat$Concentration_mgkg > 0
      )
    ) {
      
      plot_object <- plot_object +
        scale_y_log10() +
        labs(
          y = paste0(
            y_axis_title,
            " — log10 scale"
          )
        )
    }
  }
  
  if (nrow(comparison_table) > 0) {
    
    plot_object <- plot_object +
      stat_pvalue_manual(
        comparison_table,
        label = "p_label",
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        tip.length = 0.01,
        bracket.size = 0.5,
        size = 6,
        inherit.aes = FALSE
      ) +
      
      expand_limits(
        y = max(
          comparison_table$y.position
        ) + y_range * 0.10
      )
  }
  
  plot_object
}


# ============================================================
# 16. GENERATE AND SAVE ALL INDIVIDUAL BOXPLOTS
# ============================================================

organ_names <- age_class_data %>%
  distinct(
    Organ
  ) %>%
  arrange(
    Organ
  ) %>%
  pull(
    Organ
  ) %>%
  as.character()

plot_list <- list()

for (current_organ in organ_names) {
  
  for (current_metal in metals) {
    
    current_plot <- create_age_class_plot(
      dat = age_class_data,
      dunn_table = dunn_results,
      organ_name = current_organ,
      metal_name = current_metal
    )
    
    if (!is.null(current_plot)) {
      
      plot_name <- paste(
        current_organ,
        current_metal,
        sep = "_"
      )
      
      plot_list[[plot_name]] <- current_plot
      
      safe_organ_name <- str_replace_all(
        current_organ,
        "[^A-Za-z0-9]+",
        "_"
      )
      
      safe_metal_name <- str_replace_all(
        current_metal,
        "[^A-Za-z0-9]+",
        "_"
      )
      
      pdf_filename <- file.path(
        plot_folder,
        paste0(
          safe_organ_name,
          "_",
          safe_metal_name,
          "_Age_class_revised_boxplot.pdf"
        )
      )
      
      tiff_filename <- file.path(
        plot_folder,
        paste0(
          safe_organ_name,
          "_",
          safe_metal_name,
          "_Age_class_revised_boxplot.tiff"
        )
      )
      
      ggsave(
        filename = pdf_filename,
        plot = current_plot,
        width = 7,
        height = 6,
        units = "in"
      )
      
      ggsave(
        filename = tiff_filename,
        plot = current_plot,
        width = 7,
        height = 6,
        units = "in",
        dpi = 600,
        compression = "lzw"
      )
    }
  }
}


# ============================================================
# 17. CREATE COMBINED FIGURE FOR EACH ORGAN
#
# One panel for each metal.
# Significance brackets are retained.
# ============================================================

# Required panel order:
# A = Se, B = Hg, C = Cd, D = Zn, E = Cu
metal_order <- c("Se", "Hg", "Cd", "Zn", "Cu")

for (current_organ in organ_names) {
  
  organ_plot_names <- paste(
    current_organ,
    metal_order,
    sep = "_"
  )
  
  organ_plot_names <- organ_plot_names[
    organ_plot_names %in% names(plot_list)
  ]
  
  organ_plots <- plot_list[organ_plot_names]
  
  if (length(organ_plots) > 0) {
    
    # Apply larger fonts to every existing individual plot
    organ_plots <- lapply(
      organ_plots,
      function(p) {
        
        p +
          theme(
            # Overall default for any text not separately specified
            text = element_text(size = 24),
            
            # Metal/plot title
            plot.title = element_text(
              size = 28,
              face = "bold",
              hjust = 0.5
            ),
            
            plot.subtitle = element_text(
              size = 24,
              hjust = 0.5
            ),
            
            # X- and y-axis titles
            axis.title.x = element_text(
              size = 20,
              face = "bold",
              margin = margin(t = 14)
            ),
            
            axis.title.y = element_text(
              size = 20,
              face = "bold",
              margin = margin(r = 14)
            ),
            
            # Age-class labels and y-axis numbers
            axis.text.x = element_text(
              size = 20,
              colour = "black",
              angle = 0,
              hjust = 0.5,
              vjust = 0.5,
              margin = margin(t = 8)
            ),
            
            axis.text.y = element_text(
              size = 20,
              colour = "black"
            ),
            
            # Tick marks
            axis.ticks = element_line(
              linewidth = 0.8,
              colour = "black"
            ),
            
            axis.ticks.length = unit(
              0.25,
              "cm"
            ),
            
            # Legends
            legend.title = element_text(
              size = 24,
              face = "bold"
            ),
            
            legend.text = element_text(
              size = 22
            ),
            
            legend.key.size = unit(
              1.2,
              "cm"
            ),
            
            legend.spacing.y = unit(
              0.3,
              "cm"
            ),
            
            # Facet labels, if present
            strip.text = element_text(
              size = 26,
              face = "bold"
            ),
            
            # Plot margins so large text is not cut off
            plot.margin = margin(
              t = 20,
              r = 25,
              b = 25,
              l = 25
            )
          )
      }
    )
    
    panel_labels <- LETTERS[
      seq_along(organ_plots)
    ]
    
    combined_organ_figure <- ggarrange(
      plotlist = organ_plots,
      ncol = 2,
      nrow = ceiling(length(organ_plots) / 2),
      labels = panel_labels,
      font.label = list(
        size = 30,
        face = "bold"
      ),
      label.x = 0.01,
      label.y = 0.99,
      align = "hv",
      common.legend = FALSE
    )
    
    safe_organ_name <- str_replace_all(
      current_organ,
      "[^A-Za-z0-9]+",
      "_"
    )
    
    ggsave(
      filename = file.path(
        combined_plot_folder,
        paste0(
          safe_organ_name,
          "_all_metals_Age_class_revised.pdf"
        )
      ),
      plot = combined_organ_figure,
      width = 16,
      height = 20,
      units = "in",
      limitsize = FALSE
    )
    
    ggsave(
      filename = file.path(
        combined_plot_folder,
        paste0(
          safe_organ_name,
          "_all_metals_Age_class_revised.tiff"
        )
      ),
      plot = combined_organ_figure,
      width = 16,
      height = 20,
      units = "in",
      dpi = 600,
      compression = "lzw",
      limitsize = FALSE
    )
  }
}
# ============================================================
# 18. OPTIONAL COMBINED KIDNEY Cd AND Hg FIGURE
#
# This specifically reproduces the general arrangement of
# the example figure:
#
# A = kidney cadmium
# B = kidney mercury
# ============================================================

kidney_cd_name <- "Kidney_Cd"
kidney_hg_name <- "Kidney_Hg"

if (
  kidney_cd_name %in% names(plot_list) &&
  kidney_hg_name %in% names(plot_list)
) {
  
  kidney_cd_hg_figure <- ggarrange(
    plot_list[[kidney_cd_name]],
    plot_list[[kidney_hg_name]],
    ncol = 2,
    nrow = 1,
    labels = c(
      "A",
      "B"
    ),
    font.label = list(
      size = 15,
      face = "bold"
    ),
    align = "hv"
  )
  
  ggsave(
    filename = file.path(
      combined_plot_folder,
      "Kidney_Cd_Hg_Age_class_revised_figure.pdf"
    ),
    plot = kidney_cd_hg_figure,
    width = 13,
    height = 6,
    units = "in"
  )
  
  ggsave(
    filename = file.path(
      combined_plot_folder,
      "Kidney_Cd_Hg_Age_class_revised_figure.tiff"
    ),
    plot = kidney_cd_hg_figure,
    width = 13,
    height = 6,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
}


# ============================================================
# 19. CREATE A SUMMARY TABLE
#
# Includes Kruskal-Wallis results and the number of significant
# Holm-adjusted pairwise comparisons.
# ============================================================

significant_comparison_counts <- significant_dunn_results %>%
  count(
    Organ,
    Metal,
    name = "number_of_significant_pairwise_comparisons"
  )

age_class_analysis_summary <- kruskal_results %>%
  left_join(
    significant_comparison_counts,
    by = c(
      "Organ",
      "Metal"
    )
  ) %>%
  mutate(
    number_of_significant_pairwise_comparisons =
      replace_na(
        number_of_significant_pairwise_comparisons,
        0L
      )
  ) %>%
  arrange(
    Organ,
    factor(
      Metal,
      levels = metals
    )
  )

write.csv(
  age_class_analysis_summary,
  file.path(
    output_folder,
    "07_age_class_analysis_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 20. PRINT RESULTS TO R CONSOLE
# ============================================================

cat(
  "\n============================================================\n",
  "AGE-CLASS ANALYSIS COMPLETE\n",
  "============================================================\n\n",
  "Grouping variable:\n",
  "Age_class_revised\n\n",
  "Age classes included:\n",
  paste(
    age_class_levels,
    collapse = ", "
  ),
  "\n\n",
  "Outputs saved to:\n",
  output_folder,
  "\n\n"
)

cat(
  "Kruskal-Wallis results:\n"
)

print(
  age_class_analysis_summary %>%
    select(
      Organ,
      Metal,
      total_n,
      number_of_age_classes,
      statistic,
      df,
      p,
      significant,
      number_of_significant_pairwise_comparisons
    )
)

cat(
  "\nSignificant Holm-adjusted Dunn comparisons:\n"
)

if (nrow(significant_dunn_results) > 0) {
  
  print(
    significant_dunn_results %>%
      select(
        Organ,
        Metal,
        group1,
        group2,
        statistic,
        p,
        p.adj,
        p.adj.signif
      )
  )
  
} else {
  
  cat(
    "No Holm-adjusted pairwise comparisons were significant.\n"
  )
}

cat(
  "\nAnalysis complete.\n"
)



