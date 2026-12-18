# ============================================================
# DNA PRESERVATION ANALYSIS
# ============================================================

library(tidyverse)
library(readxl)
library(readr)
library(janitor)
library(vegan)
library(broom)
library(car)

# ============================================================
# IMPORT DATA
# ============================================================

setwd("/Users/siobhanevans/Library/CloudStorage/Box-Box/Data/DNA_Preservation")

damage_summary <- read_csv("Damage_Bayes.csv") %>%
  clean_names()

metadata <- read_csv(
  "metadata_with_Bacon_ages.csv"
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
      ),
    
      mean_external_temp =
        rowMeans(
          select(
            .,
            External_temp_Autumn,
            External_temp_Winter,
            External_temp_Spring,
            External_temp_Summer
          ),
          na.rm = TRUE
        ),
    
    annual_temp_fluctuation =
      pmax(
        Internal_temp_Autumn,
        Internal_temp_Winter,
        Internal_temp_Spring,
        Internal_temp_Summer,
        na.rm = TRUE
      ) -
      pmin(
        Internal_temp_Autumn,
        Internal_temp_Winter,
        Internal_temp_Spring,
        Internal_temp_Summer,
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
    Fragment_Length = as.numeric(Fragment_Length),
    
    age_numeric =
      as.numeric(
        str_extract(
          AGE,
          "^[0-9.]+"
        )
      ),
    
    Age_ka = as.numeric(Age_ka),
    
    Age_Lower_ka =
      as.numeric(Age_Lower_ka),
    
    Age_Upper_ka =
      as.numeric(Age_Upper_ka),
    
    Relative_Humidity =
      as.numeric(Relative_Humidity),
    
    Sediment_Type =
      factor(Sediment_Type),
    
    CAVE = factor(CAVE)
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
    n_humidity = sum(!is.na(Relative_Humidity)),
    n_sediment = sum(!is.na(Sediment_Type)),
    n_pH = sum(!is.na(Relative_pH)),
    n_depth = sum(!is.na(Relative_Depth)),
    n_age = sum(!is.na(age_numeric)),
    n_age_model = sum(!is.na(Age_ka))
  )


# ============================================================
# CAVE SUMMARY
# ============================================================

cave_summary <- analysis_df %>%
  group_by(CAVE) %>%
  summarise(
    n_samples = n(),
    
    mean_temp =
      mean(mean_internal_temp, na.rm = TRUE),
    
    mean_fluctuation =
      mean(annual_temp_fluctuation, na.rm = TRUE),
    
    mean_humidity =
      mean(Relative_Humidity, na.rm = TRUE),
    
    sediment_types =
      paste(
        unique(as.character(
          na.omit(Sediment_Type)
        )),
        collapse = ", "
      ),
    
    n_sediment_types =
      n_distinct(Sediment_Type, na.rm = TRUE),
    
    mean_damage =
      mean(damage_rate, na.rm = TRUE),
    
    mean_decay =
      mean(decay_rate, na.rm = TRUE),
    
    mean_fragment =
      mean(Fragment_Length, na.rm = TRUE),
    
    .groups = "drop"
  )

print(cave_summary)

write.csv(
  cave_summary,
  "Cave_Summary_Statistics.csv",
  row.names = FALSE
)

# ============================================================
# ENVIRONMENTAL CORRELATION MATRIX AND VIF
# ============================================================

# ------------------------------------------------------------
# 1. Select environmental variables
# ------------------------------------------------------------

predictor_df <- analysis_df %>%
  select(
    mean_internal_temp,
    mean_external_temp,
    annual_temp_fluctuation,
    Relative_Humidity,
    Relative_pH,
    Relative_Depth,
    Age_ka,
    Sediment_Type
  ) %>%
  mutate(
    Sediment_Type = factor(
      case_when(
        str_trim(as.character(Sediment_Type)) == "Oganic" ~ "Organic",
        TRUE ~ str_trim(as.character(Sediment_Type))
      )
    )
  )

# ------------------------------------------------------------
# 2. Correlation matrix
# Continuous variables only
# ------------------------------------------------------------

correlation_df <- predictor_df %>%
  select(
    -Sediment_Type
  )

correlation_matrix <- cor(
  correlation_df,
  use = "pairwise.complete.obs"
)

print(round(correlation_matrix, 3))

write.csv(
  correlation_matrix,
  "Predictor_Correlation_Matrix.csv"
)

# ------------------------------------------------------------
# 3. Prepare data for VIF
# ------------------------------------------------------------

vif_df <- predictor_df %>%
  drop_na() %>%
  mutate(
    Sediment_Type = droplevels(Sediment_Type)
  )

# Check number of observations
cat(
  "Samples available for VIF:",
  nrow(vif_df),
  "\n"
)

# ============================================================
# VIF USING FRAGMENT LENGTH MODEL
# ============================================================

vif_df <- analysis_df %>%
  mutate(
    Sediment_Type = factor(
      case_when(
        str_trim(as.character(Sediment_Type)) == "Oganic" ~ "Organic",
        TRUE ~ str_trim(as.character(Sediment_Type))
      )
    )
  ) %>%
  select(
    Fragment_Length,
    mean_internal_temp,
    mean_external_temp,
    annual_temp_fluctuation,
    Relative_Humidity,
    Relative_pH,
    Relative_Depth,
    Age_ka,
    Sediment_Type
  ) %>%
  drop_na() %>%
  mutate(
    Sediment_Type = droplevels(Sediment_Type)
  )

cat("Complete observations:", nrow(vif_df), "\n")

vif_model <- lm(
  Fragment_Length ~
    mean_internal_temp +
    mean_external_temp +
    annual_temp_fluctuation +
    Relative_Humidity +
    Relative_pH +
    Relative_Depth +
    Age_ka +
    Sediment_Type,
  data = vif_df
)

vif_results <- car::vif(vif_model)

print(vif_results)

# Save results
vif_table <- as.data.frame(vif_results) %>%
  tibble::rownames_to_column("Variable")

write.csv(
  vif_table,
  "Environmental_VIF_Results.csv",
  row.names = FALSE
)

# ============================================================
# ENVIRONMENTAL ANOVAS
# ============================================================

# Required for Type III ANOVA
options(contrasts = c("contr.sum", "contr.poly"))

frag_env <- aov(
  Fragment_Length ~
    mean_internal_temp *
    Relative_pH *
    Relative_Humidity *
    Sediment_Type *
    Age_ka,
  data = analysis_df
)

damage_env <- aov(
  damage_rate ~
    mean_internal_temp *
    Relative_pH *
    Relative_Humidity *
    Sediment_Type *
    Age_ka,
  data = analysis_df
)

decay_env <- aov(
  decay_rate ~
    mean_internal_temp *
    Relative_pH *
    Relative_Humidity *
    Sediment_Type *
    Age_ka,
  data = analysis_df
)

# View ANOVAs in console

summary(frag_env)
summary(damage_env)
summary(decay_env)

# CHange order
frag_env_1 <- aov(
  Fragment_Length ~
    Age_ka *
    Relative_pH *
    mean_internal_temp *
    Relative_Humidity *
    Sediment_Type,
  data = analysis_df
)

damage_env_1 <- aov(
  damage_rate ~
    Age_ka *
    Relative_pH *
    mean_internal_temp *
    Relative_Humidity *
    Sediment_Type,
  data = analysis_df
)

decay_env_1 <- aov(
  decay_rate ~
    Age_ka *
    Relative_pH *
    mean_internal_temp *
    Relative_Humidity *
    Sediment_Type,
  data = analysis_df
)

# View ANOVAs in console

summary(frag_env_1)
summary(damage_env_1)
summary(decay_env_1)

Anova(frag_env, type = 3)
Anova(damage_env, type = 3)
Anova(decay_env, type = 3)

# ============================================================
# TYPE I ANOVA TABLES
# ============================================================

frag_type1 <- summary(frag_env_1)[[1]] %>%
  as.data.frame() %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Fragment_Length",
    ANOVA_Type = "Type_I"
  )

damage_type1 <- summary(damage_env_1)[[1]] %>%
  as.data.frame() %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Damage_Rate",
    ANOVA_Type = "Type_I"
  )

decay_type1 <- summary(decay_env_1)[[1]] %>%
  as.data.frame() %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Decay_Rate",
    ANOVA_Type = "Type_I"
  )

type1_results <- bind_rows(
  frag_type1,
  damage_type1,
  decay_type1
)

print(type1_results)

write.csv(
  type1_results,
  "Environmental_ANOVA_TypeI.csv",
  row.names = FALSE
)

# ============================================================
# TYPE III ANOVA TABLES
# ============================================================

frag_type3 <- as.data.frame(
  Anova(frag_env, type = 3)
) %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Fragment_Length",
    ANOVA_Type = "Type_III"
  )

damage_type3 <- as.data.frame(
  Anova(damage_env, type = 3)
) %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Damage_Rate",
    ANOVA_Type = "Type_III"
  )

decay_type3 <- as.data.frame(
  Anova(decay_env, type = 3)
) %>%
  rownames_to_column("Term") %>%
  mutate(
    Response = "Decay_Rate",
    ANOVA_Type = "Type_III"
  )

type3_results <- bind_rows(
  frag_type3,
  damage_type3,
  decay_type3
)

print(type3_results)

write.csv(
  type3_results,
  "Environmental_ANOVA_TypeIII.csv",
  row.names = FALSE
)

# ============================================================
# COMBINED RESULTS TABLE
# ============================================================

all_anova_results <- bind_rows(
  type1_results,
  type3_results
)

print(all_anova_results)

write.csv(
  all_anova_results,
  "Environmental_ANOVA_All_Results.csv",
  row.names = FALSE
)

# ============================================================
# SAVE FULL ANOVA OUTPUTS
# ============================================================

capture.output(
  summary(frag_env),
  file = "Fragment_Length_TypeI_ANOVA.txt"
)

capture.output(
  summary(damage_env),
  file = "Damage_Rate_TypeI_ANOVA.txt"
)

capture.output(
  summary(decay_env),
  file = "Decay_Rate_TypeI_ANOVA.txt"
)

capture.output(
  Anova(frag_env, type = 3),
  file = "Fragment_Length_TypeIII_ANOVA.txt"
)

capture.output(
  Anova(damage_env, type = 3),
  file = "Damage_Rate_TypeIII_ANOVA.txt"
)

capture.output(
  Anova(decay_env, type = 3),
  file = "Decay_Rate_TypeIII_ANOVA.txt"
)

# ============================================================
# CAVE ANOVAS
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

capture.output(
  summary(frag_cave),
  file = "Fragment_Length_Cave_ANOVA.txt"
)

capture.output(
  summary(damage_cave),
  file = "Damage_Rate_Cave_ANOVA.txt"
)

capture.output(
  summary(decay_cave),
  file = "Decay_Rate_Cave_ANOVA.txt"
)

# ============================================================
# ENVIRONMENTAL PERMANOVA
# ============================================================

perma_env <- analysis_df %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate,
    mean_internal_temp,
    Relative_Humidity,
    Relative_pH,
    Sediment_Type,
    Age_ka
  ) %>%
  na.omit()

dna_metrics_env <- perma_env %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate
  )

dna_scaled_env <- scale(
  dna_metrics_env
)

dist_env <- dist(
  dna_scaled_env
)

env_perm <- adonis2(
  dist_env ~
    Age_ka +
    Relative_pH +
    mean_internal_temp +
    Relative_Humidity +
    Sediment_Type,
  data = perma_env,
  permutations = 9999,
  by = "margin"
)

print(env_perm)

write.csv(
  as.data.frame(env_perm),
  "Environmental_PERMANOVA.csv"
)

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

dna_metrics_cave <- perma_cave %>%
  select(
    Fragment_Length,
    damage_rate,
    decay_rate
  )

dna_scaled_cave <- scale(
  dna_metrics_cave
)

dist_cave <- dist(
  dna_scaled_cave
)

dispersion <- betadisper(
  dist_cave,
  perma_cave$CAVE
)

anova(dispersion)

permutest(
  dispersion,
  permutations = 9999
)

cave_perm <- adonis2(
  dist_cave ~ CAVE,
  data = perma_cave,
  permutations = 9999
)

print(cave_perm)

write.csv(
  as.data.frame(cave_perm),
  "Cave_PERMANOVA.csv"
)

# ============================================================
# ENVIRONMENTAL PCoA
# ============================================================

pcoa_env <- cmdscale(
  dist_env,
  eig = TRUE,
  k = 2
)

var_explained_env <- round(
  100 * pcoa_env$eig /
    sum(pcoa_env$eig[pcoa_env$eig > 0]),
  1
)

pcoa_env_scores <- data.frame(
  Axis1 = pcoa_env$points[,1],
  Axis2 = pcoa_env$points[,2],
  Age_ka = perma_env$Age_ka
)

env_plot <- ggplot(
  pcoa_env_scores,
  aes(
    Axis1,
    Axis2,
    colour = Age_ka
  )
) +
  geom_point(size = 3) +
  scale_colour_viridis_c(
    name = "Age (ka)"
  ) +
  theme_bw() +
  labs(
    title = "PCoA of DNA Preservation Metrics",
    subtitle = "Environmental PERMANOVA",
    x = paste0(
      "PCoA Axis 1 (",
      var_explained_env[1],
      "%)"
    ),
    y = paste0(
      "PCoA Axis 2 (",
      var_explained_env[2],
      "%)"
    )
  )

print(env_plot)

# ============================================================
# CAVE PCoA
# ============================================================

pcoa_cave <- cmdscale(
  dist_cave,
  eig = TRUE,
  k = 2
)

var_explained_cave <- round(
  100 * pcoa_cave$eig /
    sum(pcoa_cave$eig[pcoa_cave$eig > 0]),
  1
)

pcoa_cave_scores <- data.frame(
  Axis1 = pcoa_cave$points[,1],
  Axis2 = pcoa_cave$points[,2],
  CAVE = perma_cave$CAVE
)

cave_plot <- ggplot(
  pcoa_cave_scores,
  aes(
    Axis1,
    Axis2,
    colour = CAVE
  )
) +
  geom_point(size = 3) +
  stat_ellipse(level = 0.68) +
  theme_bw() +
  labs(
    title = "PCoA of DNA Preservation Metrics",
    subtitle = paste(
      "PERMANOVA R² =",
      round(cave_perm$R2[1], 3),
      "| p =",
      signif(cave_perm$`Pr(>F)`[1], 3)
    ),
    x = paste0(
      "PCoA Axis 1 (",
      var_explained_cave[1],
      "%)"
    ),
    y = paste0(
      "PCoA Axis 2 (",
      var_explained_cave[2],
      "%)"
    )
  )

print(cave_plot)

ggsave(
  "PCoA_DNA_Preservation_by_Cave.png",
  cave_plot,
  width = 8,
  height = 6,
  dpi = 300
)




# ============================================================
# FRAGMENT LENGTH BY SEDIMENT TYPE
# ============================================================

fragment_sediment_summary <- analysis_df %>%
  group_by(Sediment_Type) %>%
  summarise(
    n = sum(!is.na(Fragment_Length)),
    Mean_Fragment_Length = mean(Fragment_Length, na.rm = TRUE),
    SD_Fragment_Length = sd(Fragment_Length, na.rm = TRUE),
    .groups = "drop"
  )

print(fragment_sediment_summary)

write.csv(
  fragment_sediment_summary,
  "Fragment_Length_by_Sediment_Type.csv",
  row.names = FALSE
)
