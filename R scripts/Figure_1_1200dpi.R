

# ============================================================
# FIGURE 1 — MEDIAN TRACE ELEMENT CONCENTRATIONS
# Complete, rerunnable script
# Output: TIFF, 1200 dpi
# ============================================================

# PACKAGES ---------------------------------------------------

packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "ragg")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

# FILE PATHS -------------------------------------------------

folder <- paste0(
  "C:/Users/ehanninger/OneDrive - Massey University/",
  "Desktop/CERG/Hectors toxicology"
)

setwd(folder)

input_file <- file.path(folder, "Hectors dolphin dataset with metadata_EH(substituted).xlsx")
output_tiff <- file.path(folder, "Figure_1_Median_Concentrations_1200dpi.tiff")

output_csv <- file.path(
  folder,
  "Figure_1_Median_Values.csv"
)

# READ DATA --------------------------------------------------

df <- read_excel(input_file, sheet = "R")

# TISSUE-SPECIFIC LLOQs --------------------------------------

lloq <- data.frame(
  Metal = rep(c("Cd", "Cu", "Hg", "Se", "Zn"), each = 2),
  Organ = rep(c("Kidney", "Liver"), times = 5),
  LLOQ = c(
    0.03, 0.02,   # Cd
    0.24, 0.30,   # Cu
    0.15, 0.12,   # Hg
    0.24, 0.30,   # Se
    0.24, 0.30    # Zn
  )
)

# PREPARE DATA -----------------------------------------------

long_data <- df %>%
  mutate(
    Organ = trimws(as.character(Organ)),
    Sex = trimws(as.character(Sex))
  ) %>%
  filter(
    Organ %in% c("Kidney", "Liver"),
    Sex %in% c("F", "M")
  ) %>%
  select(Organ, Sex, Cd, Cu, Hg, Se, Zn) %>%
  pivot_longer(
    cols = c(Cd, Cu, Hg, Se, Zn),
    names_to = "Metal",
    values_to = "Concentration"
  ) %>%
  mutate(
    Concentration = as.numeric(Concentration)
  ) %>%
  left_join(
    lloq,
    by = c("Metal", "Organ")
  ) %>%
  filter(
    !is.na(Concentration),
    is.finite(Concentration),
    Concentration >= LLOQ
  )

# CALCULATE MEDIANS ------------------------------------------

medians <- long_data %>%
  group_by(Metal, Organ, Sex) %>%
  summarise(
    Median = median(Concentration),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    Metal = factor(
      Metal,
      levels = c("Zn", "Se", "Hg", "Cu", "Cd")
    ),
    Group = factor(
      paste(Sex, Organ),
      levels = c(
        "F Kidney", "F Liver",
        "M Kidney", "M Liver"
      ),
      labels = c(
        "Female kidney", "Female liver",
        "Male kidney", "Male liver"
      )
    ),
    y_position = as.numeric(Metal) +
      ifelse(Sex == "F", 0.12, -0.12)
  )

if (nrow(medians) != 20) {
  stop("Expected 20 medians, found ", nrow(medians))
}

print(as.data.frame(medians))

# CREATE FIGURE ----------------------------------------------

p <- ggplot(
  medians,
  aes(
    x = Median,
    y = y_position,
    colour = Group,
    shape = Group
  )
) +
  geom_point(
    size = 3.6,
    stroke = 1.1
  ) +
  scale_y_continuous(
    breaks = 1:5,
    labels = c("Zn", "Se", "Hg", "Cu", "Cd"),
    expand = expansion(add = 0.5)
  ) +
  scale_x_log10(
    breaks = c(1, 10),
    labels = c("1", "10"),
    minor_breaks = NULL
  ) +
  scale_colour_manual(
    values = c(
      "Female kidney" = "#D95F02",
      "Female liver" = "#D95F02",
      "Male kidney" = "#0072B2",
      "Male liver" = "#0072B2"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Female kidney" = 16,
      "Female liver" = 1,
      "Male kidney" = 15,
      "Male liver" = 0
    )
  ) +
  labs(
    x = expression(
      "Median concentration (mg kg"^{-1} *
        " wet weight)"
    ),
    y = NULL,
    colour = NULL,
    shape = NULL
  ) +
  coord_cartesian(
    xlim = c(0.45, 60)
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 13),
    axis.text = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "grey85",
      linewidth = 0.4
    ),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 15, 10, 10)
  )

# SAVE TIFF --------------------------------------------------
ggplot2::ggsave(
  filename = output_tiff,
  plot = p,
  device = ragg::agg_tiff,
  width = 10,
  height = 6.5,
  units = "in",
  dpi = 1200,
  compression = "lzw",
  bg = "white"
)

stopifnot(file.exists(output_tiff), file.info(output_tiff)$size > 0)
write.csv(medians, output_csv, row.names = FALSE)
cat("\nTIFF saved:", normalizePath(output_tiff), "\n12000 x 7800 pixels, 1200 dpi\n")

# Display in the default graphics device after saving
if (interactive()) {
  graphics.off()
  print(p)
}

