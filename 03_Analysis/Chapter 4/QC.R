library(readxl)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)

setwd("/Users/siobhanevans/Library/CloudStorage/Box-Box/Data/Method_comparison/")


Library <- read_xlsx("Library_QC.xlsx")

Library_successful <- Library %>%
  mutate(
    Sample = trimws(as.character(Sample))
  ) %>%
  filter(
    Sample != "EBC",
    Library_success == "Yes",
    as.character(Dilution_TorF) == "FALSE"
  ) %>%
  mutate(
    Total_posttrim_reads = Unique_reads + Duplicate_reads,
    Percent_unique = Unique_reads / Total_posttrim_reads,
    Percent_duplicate = Duplicate_reads / Total_posttrim_reads
  )

Library_successful$Sample <- factor(
  Library_successful$Sample,
  levels = c(
    "SE0009", "SE0039", "SE0040", "SE0066",
    "SE0068", "SE0093", "SE0096", "SE0118",
    "SE0120", "SE0139"
  )
)

# % Unique reads
Per_Unique <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = Percent_unique,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  scale_fill_brewer(
    palette = "Paired",
    name = "Sample",
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        colour = "black",
        size = 3,
        alpha = 1
      )
    )
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  theme_bw() +
  labs(
    x = "Method",
    y = "Percent Unique Reads"
  )

Per_Unique

# Unique reads
Unique <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = Unique_reads,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  scale_fill_brewer(
    palette = "Paired",
    name = "Sample",
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        colour = "black",
        size = 3,
        alpha = 1
      )
    )
  ) +
  scale_y_log10() +
  theme_bw() +
  labs(
    x = "Method",
    y = "Raw Unique Reads"
  )

Unique

# Duplication
Dup_rate <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = dup_rate,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  scale_fill_brewer(
    palette = "Paired",
    name = "Sample",
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        colour = "black",
        size = 3,
        alpha = 1
      )
    )
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  theme_bw() +
  labs(
    x = "Method",
    y = "Duplication Rate"
  )

Dup_rate

# Average fragment length
Frag_length <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = average_frag_length,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  scale_fill_brewer(
    palette = "Paired",
    name = "Sample",
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        colour = "black",
        size = 3,
        alpha = 1
      )
    )
  ) +
  theme_bw() +
  labs(
    x = "Method",
    y = "Average Fragment Length (bp)"
  )

Frag_length

ggsave(
  "PercentUnique_bymethod.png",
  plot = Per_Unique,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

ggsave(
  "DuplicationRate_bymethod.png",
  plot = Dup_rate,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

ggsave(
  "FragmentLength_bymethod.png",
  plot = Frag_length,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

ggsave(
  "Uniquereads_bymethod.png",
  plot = Unique,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

Combined_plot <- (
    Unique +
    Per_Unique +
      Dup_rate +
      Frag_length
  ) +
    plot_layout(
      ncol = 2,
      guides = "collect"
    ) +
    plot_annotation(
      tag_levels = "A",
      title = "Comparison of BEMC and BEST Library Performance"
    ) &
    theme(
      legend.position = "right"
    )

Combined_plot

ggsave(
  "Library_Method_Comparison.png",
  plot = Combined_plot,
  width = 16,
  height = 12,
  units = "in",
  dpi = 300
)

# GC Content for supplementary
GC_content <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = GC_content,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  scale_fill_brewer(
    palette = "Paired",
    name = "Sample",
    guide = guide_legend(
      override.aes = list(
        shape = 21,
        colour = "black",
        size = 3,
        alpha = 1
      )
    )
  ) +
  theme_bw() +
  labs(
    x = "Method",
    y = "GC Content"
  )

GC_content

ggsave(
  "GCcontent_bymethod.png",
  plot = GC_content,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

# ============================================================
# GC CONTENT BY SAMPLE AND METHOD
# EXCLUDING DILUTED LIBRARIES
# ============================================================

# ============================================================
# GC CONTENT TABLE BY SAMPLE AND METHOD
# ============================================================

GC_table <- Library_successful %>%
  group_by(Sample, Method) %>%
  summarise(
    Mean_GC = mean(GC_content, na.rm = TRUE) * 100,
    SD_GC = sd(GC_content, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    GC_mean_SD = sprintf(
      "%.2f ± %.2f",
      Mean_GC,
      SD_GC
    )
  ) %>%
  select(Sample, Method, GC_mean_SD) %>%
  pivot_wider(
    names_from = Method,
    values_from = GC_mean_SD
  )

# View table
print(GC_table, n = Inf)

# Save table
write.csv(
  GC_table,
  "GC_Content_Thesis_Table.csv",
  row.names = FALSE
)

# Replicate check for supplementary
Replicate_check <- ggplot(
  Library_successful,
  aes(
    x = Method,
    y = Unique_reads,
    fill = factor(Sample)
  )
) +
  geom_jitter(
    shape = 21,
    colour = "black",
    width = 0.15,
    size = 4,
    stroke = 0.8
  ) +
  facet_wrap(~ Sample) +
  scale_y_log10() +
  theme_bw() +
  labs(
    x = "Method",
    y = "Raw Unique Reads",
    fill = "Sample"
  )

Replicate_check

ggsave(
  "Replicate_check_bysample.png",
  plot = Replicate_check,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
