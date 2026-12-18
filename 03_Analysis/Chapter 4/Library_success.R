library(readxl)
library(ggplot2)
library(dplyr)
library(tidyverse)

setwd("~/Library/CloudStorage/Box-Box/Data/Method_comparison")

# ============================================================
# IMPORT DATA
# ============================================================

Library <- read_xlsx("Library_QC.xlsx")

# ============================================================
# PREPARE DATA
# ============================================================

Library_plot <- Library %>%
  mutate(
    Sample = trimws(as.character(Sample))
  ) %>%
  
  # Remove extraction blanks
  filter(!grepl("EBC", Sample, ignore.case = TRUE)) %>%
  
  mutate(
    # Add SE prefix and pad numbers to four digits
    Sample = if_else(
      grepl("^SE", Sample, ignore.case = TRUE),
      Sample,
      paste0(
        "SE",
        stringr::str_pad(Sample, width = 4, pad = "0")
      )
    ),
    
    # Order inhibition levels
    Inhibition_Level = factor(
      Inhibition_Level,
      levels = c("Low", "Medium", "High")
    ),
    
    # Library dilution
    Library_Dilution = factor(
      as.character(Dilution_TorF),
      levels = c("FALSE", "TRUE"),
      labels = c("Undiluted", "1:10 Dilution")
    ),
    
    # Library success
    Library_success = factor(
      Library_success,
      levels = c("No", "Yes")
    ),
    
    # Method
    Method = factor(
      Method,
      levels = c("BEMC", "BEST")
    )
  )

# Order samples numerically
sample_order <- Library_plot %>%
  distinct(Sample) %>%
  mutate(
    Sample_Number = as.numeric(
      stringr::str_extract(Sample, "\\d+")
    )
  ) %>%
  arrange(Sample_Number) %>%
  pull(Sample)

Library_plot$Sample <- factor(
  Library_plot$Sample,
  levels = sample_order
)
# ============================================================
# LIBRARY SUCCESS BY SAMPLE, GROUPED BY INHIBITION
# ============================================================

Success <- ggplot(
  Library_plot,
  aes(
    x = Sample,
    y = Library_Dilution,
    fill = Library_success,
    shape = Method
  )
) +
  
  geom_jitter(
    colour = "black",
    width = 0.15,
    height = 0.1,
    size = 4,
    stroke = 1
  ) +
  
  scale_shape_manual(
    values = c(
      "BEMC" = 21,
      "BEST" = 24
    )
  ) +
  
  scale_fill_manual(
    name = "Library Success",
    values = c(
      "No" = "#d95f02",
      "Yes" = "#66a61e"
    )
  ) +
  
  facet_grid(
    ~ Inhibition_Level,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_x_discrete(
    drop = TRUE
  ) +
  
  labs(
    x = "Sample",
    y = "Library Dilution",
    shape = "Method"
  ) +
  
  theme_bw() +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 11
    ),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    strip.text = element_text(
      size = 13,
      face = "bold"
    ),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

print(Success)

# ============================================================
# SAVE FIGURE
# ============================================================

ggsave(
  "LibrarySuccess_bySample_Inhibition_Dilution.png",
  plot = Success,
  width = 12,
  height = 6,
  units = "in",
  dpi = 300
)
