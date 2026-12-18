############################################################
# 1. LOAD PACKAGES AND SET WORKING DIRECTORY
############################################################

library(tidyverse)

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/")

############################################################
# 2. PARAMETERS
############################################################

coverage_threshold <- 100
smile_threshold <- 0.05

############################################################
# 3. FIND MAPDAMAGE FILES
############################################################

damage_files <- list.files(
  ".",
  pattern = "^(3pGtoA_freq|5pCtoT_freq)\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

misinc_files <- list.files(
  ".",
  pattern = "^misincorporation\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

############################################################
# 4. CALCULATE COVERAGE
############################################################

coverage_table <- map_dfr(misinc_files, function(file) {
  
  df <- read.delim(
    file,
    comment.char = "#"
  )
  
  sample_id <- str_extract(
    basename(dirname(file)),
    "(?<=mapdamage_dedup_).*?(?=_ENV)"
  )
  
  species <- basename(dirname(dirname(file)))
  
  coverage <- df %>%
    filter(Pos %in% 1:25) %>%
    summarise(
      MeanCoverage = mean(Total, na.rm = TRUE)
    ) %>%
    pull(MeanCoverage)
  
  tibble(
    Sample = sample_id,
    Species = species,
    MeanCoverage = coverage
  )
})

############################################################
# 5. RETAIN HIGH-COVERAGE TAXA
############################################################

good_species <- coverage_table %>%
  filter(
    MeanCoverage >= coverage_threshold
  )

############################################################
# 6. LOAD DAMAGE FREQUENCIES
############################################################

damage_data <- map_dfr(damage_files, function(file) {
  
  df <- read.delim(
    file,
    header = TRUE,
    stringsAsFactors = FALSE
  )
  
  names(df)[1:2] <- c("pos", "frequency")
  
  sample_id <- str_extract(
    basename(dirname(file)),
    "(?<=mapdamage_dedup_).*?(?=_ENV)"
  )
  
  species <- basename(dirname(dirname(file)))
  
  damage_type <- case_when(
    str_detect(basename(file), "^5pCtoT") ~ "5' C>T",
    str_detect(basename(file), "^3pGtoA") ~ "3' G>A"
  )
  
  df %>%
    mutate(
      Sample = sample_id,
      Species = species,
      Damage = damage_type
    )
})

############################################################
# 7. REMOVE CONTROLS AND LOW-COVERAGE TAXA
############################################################

damage_data <- damage_data %>%
  filter(
    str_detect(Sample, "^SE")
  ) %>%
  semi_join(
    good_species,
    by = c("Sample", "Species")
  )

############################################################
# 8. AVERAGE SPECIES WITHIN EACH SAMPLE
############################################################

sample_means <- damage_data %>%
  group_by(
    Sample,
    Damage,
    pos
  ) %>%
  summarise(
    frequency = mean(frequency, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
# 9. CALCULATE DAMAGE SCORES
############################################################

damage_scores_by_end <- sample_means %>%
  group_by(
    Sample,
    Damage
  ) %>%
  summarise(
    DamageScore =
      mean(frequency[pos %in% 1:3], na.rm = TRUE) -
      mean(frequency[pos %in% 10:25], na.rm = TRUE),
    .groups = "drop"
  )

############################################################
# 10. CALCULATE SMILE SCORES
############################################################

sample_scores <- damage_scores_by_end %>%
  pivot_wider(
    names_from = Damage,
    values_from = DamageScore
  ) %>%
  mutate(
    SmileScore = pmin(
      `5' C>T`,
      `3' G>A`
    )
  ) %>%
  arrange(desc(SmileScore))

print(sample_scores)

############################################################
# 11. RETAIN DAMAGED SAMPLES
############################################################

good_samples <- sample_scores %>%
  filter(
    SmileScore > smile_threshold
  ) %>%
  pull(Sample)

sample_means <- sample_means %>%
  filter(
    Sample %in% good_samples
  )

cat(
  "\nSamples retained:",
  length(unique(sample_means$Sample)),
  "\n"
)

############################################################
# 12. CALCULATE MEAN DAMAGE OF RETAINED SAMPLES
############################################################

mean_damage <- sample_means %>%
  group_by(
    Damage,
    pos
  ) %>%
  summarise(
    mean_frequency = mean(frequency, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
# 13. PREPARE POSITIONS FOR OVERALL PLOT
############################################################

sample_means <- sample_means %>%
  mutate(
    plot_pos = if_else(
      Damage == "3' G>A",
      -pos,
      pos
    )
  )

mean_damage <- mean_damage %>%
  mutate(
    plot_pos = if_else(
      Damage == "3' G>A",
      -pos,
      pos
    )
  )

sample_means$Damage <- factor(
  sample_means$Damage,
  levels = c("5' C>T", "3' G>A")
)

mean_damage$Damage <- factor(
  mean_damage$Damage,
  levels = c("5' C>T", "3' G>A")
)

############################################################
# FIGURE 1: OVERALL ANCIENT DNA DAMAGE PROFILE
############################################################

overall_damage <- ggplot() +
  
  # Individual sample profiles
  geom_line(
    data = sample_means,
    aes(
      x = plot_pos,
      y = frequency,
      group = Sample
    ),
    colour = "grey75",
    alpha = 0.4,
    linewidth = 0.6
  ) +
  
  # Mean profile across retained samples
  geom_line(
    data = mean_damage,
    aes(
      x = plot_pos,
      y = mean_frequency
    ),
    colour = "black",
    linewidth = 1.5
  ) +
  
  facet_wrap(
    ~Damage,
    nrow = 1,
    scales = "free_x"
  ) +
  
  scale_x_continuous(
    breaks = c(
      -25, -20, -15, -10, -5, -1,
      1, 5, 10, 15, 20, 25
    ),
    labels = c(
      "25", "20", "15", "10", "5", "1",
      "1", "5", "10", "15", "20", "25"
    )
  ) +
  
  coord_cartesian(
    ylim = c(0, 0.30)
  ) +
  
  labs(
    x = "Distance from Read Terminus",
    y = "Frequency"
  ) +
  
  theme_classic()

overall_damage

ggsave(
  "mean_damage.png",
  overall_damage,
  width = 18,
  height = 12,
  dpi = 300
)

############################################################
# FIGURE 2: SPECIES-SPECIFIC DAMAGE PROFILES
# NOTAMACROPUS AND SARCOPHILUS
############################################################

############################################################
# 14. SELECT RETAINED SAMPLES AND TWO TAXA
############################################################

supp_damage <- damage_data %>%
  filter(
    Sample %in% good_samples,
    Species %in% c(
      "Notamacropus_eugenii",
      "Sarcophilus"
    )
  ) %>%
  mutate(
    Species = recode(
      Species,
      "Notamacropus_eugenii" = "Notamacropus",
      "Sarcophilus" = "Sarcophilus"
    ),
    
    Damage = factor(
      Damage,
      levels = c(
        "5' C>T",
        "3' G>A"
      )
    )
  )

############################################################
# 15. PREPARE POSITIONS FOR SPECIES-SPECIFIC PLOT
############################################################

supp_damage <- supp_damage %>%
  mutate(
    plot_pos = if_else(
      Damage == "3' G>A",
      26 - pos,
      pos
    )
  )

############################################################
# 16. PLOT SPECIES-SPECIFIC DAMAGE
############################################################

supp_plot <- ggplot(
  supp_damage,
  aes(
    x = plot_pos,
    y = frequency
  )
) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  facet_grid(
    Sample ~ Species + Damage
  ) +
  
  scale_x_continuous(
    breaks = c(
      1, 5, 10, 15, 20, 25
    )
  ) +
  
  coord_cartesian(
    ylim = c(0, 0.30)
  ) +
  
  labs(
    title = "Species-specific ancient DNA damage profiles",
    x = "Distance from read terminus",
    y = "Frequency"
  ) +
  
  theme_classic() +
  
  theme(
    strip.background = element_blank(),
    
    strip.text = element_text(
      face = "bold",
      size = 9
    ),
    
    panel.spacing = unit(
      0.4,
      "lines"
    )
  )

supp_plot

ggsave(
  "Supplementary_Notamacropus_Sarcophilus_Damage.png",
  supp_plot,
  width = 8,
  height = 12,
  dpi = 600
)

############################################################
# TABLE: TERMINAL CYTOSINE DEAMINATION RANGES
############################################################

terminal_damage_ranges <- supp_damage %>%
  filter(pos == 1) %>%
  group_by(Species, Damage) %>%
  summarise(
    N_samples = n_distinct(Sample),
    Minimum = round(min(frequency, na.rm = TRUE) * 100, 2),
    Maximum = round(max(frequency, na.rm = TRUE) * 100, 2),
    Mean = round(mean(frequency, na.rm = TRUE) * 100, 2),
    SD = round(sd(frequency, na.rm = TRUE) * 100, 2),
    .groups = "drop"
  ) %>%
  mutate(
    Range = paste0(Minimum, "–", Maximum, "%")
  ) %>%
  select(
    Species,
    Damage,
    N_samples,
    Minimum,
    Maximum,
    Range,
    Mean,
    SD
  )

print(terminal_damage_ranges, n = Inf)

############################################################
# EXPORT TABLE
############################################################

write.csv(
  terminal_damage_ranges,
  "Terminal_Deamination_Ranges.csv",
  row.names = FALSE
)
