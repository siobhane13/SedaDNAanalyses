setwd("/Users/siobhanevans/Library/CloudStorage/Box-Box/Data/Method_comparison")

library(ggplot2)
library(readr)
library(scales)
library(tidyverse)

damage_summary <- read_csv("Damage_Bayes.csv")

alpha_ctot_med <- median(damage_summary$Alpha_CtoT_Mean)
beta_ctot_med  <- median(damage_summary$Beta_CtoT_Mean)

alpha_gtoa_med <- median(damage_summary$Alpha_GtoA_Mean)
beta_gtoa_med  <- median(damage_summary$Beta_GtoA_Mean)

damage_summary <- damage_summary %>%
  mutate(
    CtoT_State = case_when(
      Alpha_CtoT_Mean < alpha_ctot_med &
        Beta_CtoT_Mean < beta_ctot_med ~ "Low α / Low β",
      
      Alpha_CtoT_Mean >= alpha_ctot_med &
        Beta_CtoT_Mean < beta_ctot_med ~ "High α / Low β",
      
      Alpha_CtoT_Mean < alpha_ctot_med &
        Beta_CtoT_Mean >= beta_ctot_med ~ "Low α / High β",
      
      TRUE ~ "High α / High β"
    ),
    
    GtoA_State = case_when(
      Alpha_GtoA_Mean < alpha_gtoa_med &
        Beta_GtoA_Mean < beta_gtoa_med ~ "Low α / Low β",
      
      Alpha_GtoA_Mean >= alpha_gtoa_med &
        Beta_GtoA_Mean < beta_gtoa_med ~ "High α / Low β",
      
      Alpha_GtoA_Mean < alpha_gtoa_med &
        Beta_GtoA_Mean >= beta_gtoa_med ~ "Low α / High β",
      
      TRUE ~ "High α / High β"
    )
  )

# ACAD vs BEST heatmap
heatmap_data <- damage_summary %>%
  select(
    Sample,
    Method,
    CtoT_State,
    GtoA_State
  ) %>%
  pivot_longer(
    c(CtoT_State, GtoA_State),
    names_to = "Direction",
    values_to = "State"
  )

ggplot(
  heatmap_data,
  aes(
    x = Direction,
    y = Sample,
    fill = State
  )
) +
  geom_tile(color = "white") +
  facet_wrap(~Method) +
  scale_fill_manual(
    values = c(
      "Low α / Low β" = "grey90",
      "High α / Low β" = "gold",
      "Low α / High β" = "skyblue",
      "High α / High β" = "firebrick"
    )
  ) +
  theme_minimal(base_size = 14)






library(tidyverse)
library(scales)

################################################################################
# PREPARE DATA
################################################################################

# Assign replicate labels
damage_summary <- damage_summary %>%
  arrange(
    Sample,
    Method,
    Dilution,
    Library
  ) %>%
  group_by(
    Sample,
    Method,
    Dilution
  ) %>%
  mutate(
    Replicate = row_number()
  ) %>%
  ungroup() %>%
  mutate(
    ReplicateLetter = LETTERS[Replicate],
    RowLabel = case_when(
      Dilution ~ paste0(Sample, "-D"),
      TRUE ~ paste0(Sample, "-", ReplicateLetter)
    )
  )

# Convert to long format
heatmap_data <- damage_summary %>%
  pivot_longer(
    cols = c(
      Alpha_CtoT_Mean,
      Alpha_GtoA_Mean,
      Beta_CtoT_Mean,
      Beta_GtoA_Mean
    ),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(
    Metric = factor(
      Metric,
      levels = c(
        "Alpha_CtoT_Mean",
        "Alpha_GtoA_Mean",
        "Beta_CtoT_Mean",
        "Beta_GtoA_Mean"
      ),
      labels = c(
        "α C→T",
        "α G→A",
        "β C→T",
        "β G→A"
      )
    )
  )

################################################################################
# FIGURE 1
# ACAD vs BEST (UNDILUTED ONLY)
################################################################################

heatmap_undiluted <- heatmap_data %>%
  filter(!Dilution)

# Order samples by combined alpha/beta signal
sample_order <- damage_summary %>%
  mutate(
    DamageScore =
      (Alpha_CtoT_Mean * Beta_CtoT_Mean) +
      (Alpha_GtoA_Mean * Beta_GtoA_Mean)
  ) %>%
  group_by(Sample) %>%
  summarise(
    MeanDamage = mean(DamageScore),
    .groups = "drop"
  ) %>%
  arrange(desc(MeanDamage)) %>%
  pull(Sample)

# Build ordering: A then B
row_order_undiluted <- damage_summary %>%
  filter(!Dilution) %>%
  mutate(
    Sample = factor(
      Sample,
      levels = sample_order
    )
  ) %>%
  arrange(
    Sample,
    Replicate
  ) %>%
  pull(RowLabel) %>%
  unique()

# Create grouped sample ordering
sample_groups <- damage_summary %>%
  filter(!Dilution) %>%
  mutate(
    Sample = factor(
      Sample,
      levels = sample_order
    )
  ) %>%
  arrange(
    Sample,
    Replicate
  ) %>%
  group_split(Sample)

# Build row order with spacers
row_order_undiluted <- c()

for(i in seq_along(sample_groups)) {
  
  row_order_undiluted <- c(
    row_order_undiluted,
    unique(sample_groups[[i]]$RowLabel)
  )
  
  if(i < length(sample_groups)) {
    row_order_undiluted <- c(
      row_order_undiluted,
      paste0("Spacer_", i)
    )
  }
}

# Create blank spacer rows
spacer_rows <- expand_grid(
  RowLabel = grep(
    "^Spacer_",
    row_order_undiluted,
    value = TRUE
  ),
  Metric = unique(heatmap_undiluted$Metric)
) %>%
  mutate(
    Sample = NA,
    Method = rep(unique(heatmap_undiluted$Method),
                 length.out = n()),
    Dilution = NA,
    Value = NA,
    ScaledValue = NA
  )

# Duplicate spacers for both ACAD and BEST
spacer_rows <- expand_grid(
  RowLabel = grep(
    "^Spacer_",
    row_order_undiluted,
    value = TRUE
  ),
  Metric = unique(heatmap_undiluted$Metric),
  Method = unique(heatmap_undiluted$Method)
) %>%
  mutate(
    Sample = NA,
    Dilution = NA,
    Value = NA,
    ScaledValue = NA
  )

# Add spacers
heatmap_undiluted <- bind_rows(
  heatmap_undiluted,
  spacer_rows
)

# Apply row order
heatmap_undiluted$RowLabel <- factor(
  heatmap_undiluted$RowLabel,
  levels = rev(unique(row_order_undiluted))
)

# Scale within metric
heatmap_undiluted <- heatmap_undiluted %>%
  group_by(Metric) %>%
  mutate(
    ScaledValue = rescale(Value)
  ) %>%
  ungroup()

# Plot 1
damage_heatmap_undiluted_ACAD_BEST <- ggplot(
  heatmap_undiluted,
  aes(
    Metric,
    RowLabel,
    fill = ScaledValue
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = round(Value, 2),
      colour = ScaledValue > 0.5
    ),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "black",
      "FALSE" = "white"
    ),
    guide = "none"
  ) +
  facet_wrap(
    ~ Method,
    nrow = 1
  ) +
  scale_fill_viridis_c(
    option = "magma",
    na.value = "white"
  ) +
  scale_y_discrete(
    labels = function(x)
      ifelse(
        grepl("^Spacer_", x),
        "",
        x
      )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    )
  ) +
  labs(
    title = NULL,
    x = NULL,
    y = NULL,
    fill = "Relative\nwithin metric"
  )

damage_heatmap_undiluted_ACAD_BEST

ggsave(
  "Damage_ACADvsBEST_Undiluted.png",
  plot = damage_heatmap_undiluted_ACAD_BEST,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


################################################################################
# FIGURE 2
# BEST UNDILUTED VS DILUTED
################################################################################

# Samples which actually have a dilution
dilution_samples <- damage_summary %>%
  filter(Dilution) %>%
  pull(Sample) %>%
  unique()

heatmap_dilution <- heatmap_data %>%
  filter(
    Method == "BEST",
    Sample %in% dilution_samples
  )

# Order A -> B -> D
row_order_dilution <- damage_summary %>%
  filter(
    Method == "BEST",
    Sample %in% dilution_samples
  ) %>%
  mutate(
    RepOrder = case_when(
      str_detect(RowLabel, "-A$") ~ 1,
      str_detect(RowLabel, "-B$") ~ 2,
      str_detect(RowLabel, "-D$") ~ 3,
      TRUE ~ 99
    ),
    Sample = factor(
      Sample,
      levels = sample_order
    )
  ) %>%
  arrange(
    Sample,
    RepOrder
  ) %>%
  pull(RowLabel) %>%
  unique()

# Create sample-level groups
sample_groups <- damage_summary %>%
  filter(
    Method == "BEST",
    Sample %in% dilution_samples
  ) %>%
  mutate(
    RepOrder = case_when(
      str_detect(RowLabel, "-A$") ~ 1,
      str_detect(RowLabel, "-B$") ~ 2,
      str_detect(RowLabel, "-D$") ~ 3
    )
  ) %>%
  arrange(Sample, RepOrder) %>%
  group_split(Sample)

# Build row order with blank spacer rows
row_order_dilution <- c()

for(i in seq_along(sample_groups)) {
  
  row_order_dilution <- c(
    row_order_dilution,
    unique(sample_groups[[i]]$RowLabel)
  )
  
  if(i < length(sample_groups)) {
    
    row_order_dilution <- c(
      row_order_dilution,
      paste0("Spacer_", i)
    )
    
  }
}

# Create blank rows
spacer_rows <- expand_grid(
  RowLabel = grep(
    "^Spacer_",
    row_order_dilution,
    value = TRUE
  ),
  Metric = unique(heatmap_dilution$Metric)
) %>%
  mutate(
    Sample = NA,
    Method = "BEST",
    Dilution = NA,
    Value = NA,
    ScaledValue = NA
  )

# Add blank rows
heatmap_dilution <- bind_rows(
  heatmap_dilution,
  spacer_rows
)

# Apply ordering
heatmap_dilution$RowLabel <- factor(
  heatmap_dilution$RowLabel,
  levels = rev(row_order_dilution)
)


# Scale within metric
heatmap_dilution <- heatmap_dilution %>%
  group_by(Metric) %>%
  mutate(
    ScaledValue = rescale(Value)
  ) %>%
  ungroup()

# Plot 2
damage_heatmap_dilutedBEST <-ggplot(
  heatmap_dilution,
  aes(
    Metric,
    RowLabel,
    fill = ScaledValue
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = round(Value, 2),
      colour = ScaledValue > 0.5
    ),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "black",
      "FALSE" = "white"
    ),
    guide = "none"
  ) +
  scale_fill_viridis_c(
    option = "magma",
    na.value = "white"
  ) +
  scale_y_discrete(
    labels = function(x)
      ifelse(
        grepl("^Spacer_", x),
        "",
        x
      )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "BEST Libraries: Undiluted vs Diluted",
    x = NULL,
    y = NULL,
    fill = "Relative\nwithin metric"
  )

damage_heatmap_dilutedBEST

ggsave(
  "Damage_BESTvsBEST_Diluted.png",
  plot = damage_heatmap_dilutedBEST,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
