# ============================================================
# DNA PRESERVATION ANALYSIS
# Siobhan Evans
#
# QUESTIONS:
# 1. Does cave differ in temperature?
# 2. Does cave differ in fragment length, damage rate or decay rate?
# 3. Which environmental variables best predict preservation?
# 4. Does age influence preservation?
# 5. Do preservation metrics collectively vary with environment?
# 6. Export a summary table of model results.
# ============================================================

# ============================================================
# DNA PRESERVATION ANALYSIS
# ============================================================

library(tidyverse)
library(readxl)
library(readr)
library(janitor)
library(vegan)
library(broom)

# ============================================================
# IMPORT DATA
# ============================================================

setwd("/Users/siobhanevans/Library/CloudStorage/Box-Box/Data/DNA_Preservation")

damage_summary <- read_csv("Damage_Bayes.csv") %>%
  clean_names()

metadata <- read_excel(
  "metadata_Siobhan_PhD.xlsx",
  skip = 2
)

# ============================================================
# JOIN DATASETS
# ============================================================

df <- metadata %>%
  left_join(
    damage_summary,
    by = c("SAMPLE" = "sample")
  )

# ============================================================
# ENVIRONMENTAL VARIABLES
# ============================================================

df <- df %>%
  mutate(
    mean_internal_temp =
      rowMeans(
        select(
          .,
          Internal_temp_Autumn,
          Internal_temp_Winter,
          Internal_temp_Spring,
          Internal_temp_Summer
        ),
        na.rm = TRUE
      )
  )

# ============================================================
# PRESERVATION VARIABLES
# ============================================================

df <- df %>%
  mutate(
    damage_rate =
      (alpha_cto_t_mean + alpha_gto_a_mean) / 2,
    
    decay_rate =
      (beta_cto_t_mean + beta_gto_a_mean) / 2
  )

# ============================================================
# DATA CLEANING
# ============================================================

analysis_df <- df %>%
  mutate(
    Fragment_Length =
      as.numeric(Fragment_Length),
    
    age_numeric =
      as.numeric(
        str_extract(
          AGE,
          "^[0-9.]+"
        )
      )
  )

# ============================================================
# SAMPLE AVAILABILITY
# ============================================================

analysis_df %>%
  summarise(
    n_fragment = sum(!is.na(Fragment_Length)),
    n_damage = sum(!is.na(damage_rate)),
    n_decay = sum(!is.na(decay_rate)),
    n_temp = sum(!is.na(mean_internal_temp)),
    n_pH = sum(!is.na(Relative_pH)),
    n_depth = sum(!is.na(Relative_Depth)),
    n_age = sum(!is.na(age_numeric))
  )

# ============================================================
# CAVE TEMPERATURE SUMMARY
# ============================================================

cave_summary <- analysis_df %>%
  group_by(CAVE) %>%
  summarise(
    n_samples = n(),
    mean_temp = mean(mean_internal_temp, na.rm = TRUE),
    mean_damage = mean(damage_rate, na.rm = TRUE),
    mean_decay = mean(decay_rate, na.rm = TRUE),
    mean_fragment = mean(Fragment_Length, na.rm = TRUE)
  )

print(cave_summary)

# ============================================================
# ANOVA: DO CAVES DIFFER?
# ============================================================

frag_cave <- aov(
  Fragment_Length ~ CAVE,
  data = analysis_df
)

damage_cave <- aov(
  damage_rate ~ CAVE,
  data = analysis_df
)

decay_cave <- aov(
  decay_rate ~ CAVE,
  data = analysis_df
)

summary(frag_cave)
summary(damage_cave)
summary(decay_cave)

# ============================================================
# ENVIRONMENTAL MODELS
# (NO CAVE INCLUDED)
# ============================================================

frag_mod <- lm(
  Fragment_Length ~
    Relative_pH +
    Relative_Depth +
    mean_internal_temp,
  data = analysis_df
)

damage_mod <- lm(
  damage_rate ~
    Relative_pH +
    Relative_Depth +
    mean_internal_temp,
  data = analysis_df
)

decay_mod <- lm(
  decay_rate ~
    Relative_pH +
    Relative_Depth +
    mean_internal_temp,
  data = analysis_df
)

summary(frag_mod)
summary(damage_mod)
summary(decay_mod)

# ============================================================
# AGE MODELS
# ============================================================

dated_df <- analysis_df %>%
  filter(!is.na(age_numeric))

frag_age <- lm(
  Fragment_Length ~ age_numeric,
  data = dated_df
)

damage_age <- lm(
  damage_rate ~ age_numeric,
  data = dated_df
)

decay_age <- lm(
  decay_rate ~ age_numeric,
  data = dated_df
)

summary(frag_age)
summary(damage_age)
summary(decay_age)

# ============================================================
# ENVIRONMENTAL PERMANOVA
# ============================================================

perma_env <- analysis_df %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate,
    Relative_pH,
    Relative_Depth,
    mean_internal_temp
  ) %>%
  na.omit()

dna_env <- perma_env %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate
  )

dist_env <- dist(
  scale(dna_env)
)

env_perm <- adonis2(
  dist_env ~
    Relative_pH +
    Relative_Depth +
    mean_internal_temp,
  data = perma_env,
  permutations = 9999
)

env_perm

# ============================================================
# CAVE PERMANOVA
# ============================================================

perma_cave <- analysis_df %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate,
    CAVE
  ) %>%
  na.omit()

dna_cave <- perma_cave %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate
  )

dist_cave <- dist(
  scale(dna_cave)
)

cave_perm <- adonis2(
  dist_cave ~ CAVE,
  data = perma_cave,
  permutations = 9999
)

cave_perm

# ============================================================
# THESIS SUMMARY TABLE
# ============================================================

summary_table <- tibble(
  
  Analysis = c(
    "Fragment Length ~ Cave",
    "Damage Rate ~ Cave",
    "Decay Rate ~ Cave",
    "Environmental PERMANOVA",
    "Cave PERMANOVA"
  ),
  
  Statistic = c(
    summary(frag_cave)[[1]]$`F value`[1],
    summary(damage_cave)[[1]]$`F value`[1],
    summary(decay_cave)[[1]]$`F value`[1],
    env_perm$F[1],
    cave_perm$F[1]
  ),
  
  R2 = c(
    NA,
    NA,
    NA,
    env_perm$R2[1],
    cave_perm$R2[1]
  ),
  
  P_value = c(
    summary(frag_cave)[[1]]$`Pr(>F)`[1],
    summary(damage_cave)[[1]]$`Pr(>F)`[1],
    summary(decay_cave)[[1]]$`Pr(>F)`[1],
    env_perm$`Pr(>F)`[1],
    cave_perm$`Pr(>F)`[1]
  )
  
)

summary_table

write.csv(
  summary_table,
  "DNA_Preservation_Summary_Table.csv",
  row.names = FALSE
)

# ============================================================
# COMBINED RESULTS TABLE
# ============================================================

results_table <- bind_rows(
  
  tidy(frag_mod) %>%
    mutate(response = "Fragment_Length"),
  
  tidy(damage_mod) %>%
    mutate(response = "Damage_Rate"),
  
  tidy(decay_mod) %>%
    mutate(response = "Decay_Rate")
  
) %>%
  
  select(
    response,
    term,
    estimate,
    std.error,
    statistic,
    p.value
  )

results_table

write.csv(
  results_table,
  "DNA_Preservation_Model_Results.csv",
  row.names = FALSE
)

# ============================================================
# FIGURES
# ============================================================

# Cave differences

ggplot(
  analysis_df,
  aes(CAVE, damage_rate)
) +
  geom_boxplot() +
  coord_flip() +
  theme_bw()

ggplot(
  analysis_df,
  aes(CAVE, decay_rate)
) +
  geom_boxplot() +
  coord_flip() +
  theme_bw()

ggplot(
  analysis_df,
  aes(CAVE, Fragment_Length)
) +
  geom_boxplot() +
  coord_flip() +
  theme_bw()

# Environmental relationships

ggplot(
  analysis_df,
  aes(mean_internal_temp, damage_rate)
) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_bw()

ggplot(
  analysis_df,
  aes(mean_internal_temp, decay_rate)
) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_bw()

ggplot(
  analysis_df,
  aes(mean_internal_temp, Fragment_Length)
) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_bw()

# Cave-level summaries

ggplot(
  cave_summary,
  aes(mean_temp, mean_damage)
) +
  geom_point(size = 4) +
  geom_text(aes(label = CAVE),
            nudge_y = 0.01) +
  theme_bw()

ggplot(
  cave_summary,
  aes(mean_temp, mean_decay)
) +
  geom_point(size = 4) +
  geom_text(aes(label = CAVE),
            nudge_y = 0.001) +
  theme_bw()

ggplot(
  cave_summary,
  aes(mean_temp, mean_fragment)
) +
  geom_point(size = 4) +
  geom_text(aes(label = CAVE),
            nudge_y = 2) +
  theme_bw()
