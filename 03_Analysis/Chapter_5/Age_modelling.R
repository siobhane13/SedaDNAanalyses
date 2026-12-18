# ==================================================
# Bacon age-depth modelling for cave chronologies
# ==================================================

library(rbacon)
library(readxl)
library(dplyr)
library(ggplot2)

# --------------------------------------------------
# Read dating spreadsheet
# --------------------------------------------------

dates <- read_excel("Dates.xlsx")

# Convert ka -> years BP
dates <- dates %>%
  mutate(
    age_bp   = AGE * 1000,
    error_bp = ERROR * 1000
  )

# --------------------------------------------------
# Create Bacon input files
# --------------------------------------------------

caves <- unique(dates$CAVE)

# Remove old files if they exist
unlink("Cores", recursive = TRUE)

for(cave in caves) {
  
  cave_data <- dates %>%
    filter(CAVE == cave) %>%
    arrange(Relative_Depth)
  
  bacon_df <- data.frame(
    id      = seq_len(nrow(cave_data)),
    obs.age = cave_data$age_bp,
    obs.err = cave_data$error_bp,
    depth   = cave_data$Relative_Depth,
    cc      = 0
  )
  
  dir.create(
    file.path("Cores", cave),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write.table(
    bacon_df,
    file.path(
      "Cores",
      cave,
      paste0(cave, ".csv")
    ),
    sep = ",",
    row.names = FALSE,
    quote = FALSE
  )
}

# --------------------------------------------------
# Check Alexandra file
# --------------------------------------------------

readLines("Cores/Alexandra/Alexandra.csv")[1:10]

# --------------------------------------------------
# Plot age-depth data
# --------------------------------------------------

ggplot(
  dates,
  aes(
    x = AGE,
    y = Relative_Depth
  )
) +
  geom_point(size = 3) +
  geom_path() +
  scale_y_reverse() +
  facet_wrap(~CAVE, scales = "free") +
  theme_bw()

# --------------------------------------------------
# Run Alexandra first
# --------------------------------------------------

Bacon(
  core = "Alexandra",
  thick = 20
)

alex_ages <- read.table(
  "Cores/Alexandra/Alexandra_26_ages.txt",
  header = FALSE
)

dim(alex_ages)

metadata <- read_excel(
  "metadata_Siobhan_PhD.xlsx",
  skip = 2
)

alexandra_samples <- metadata %>%
  filter(CAVE == "Alexandra")

alexandra_age_estimates <- t(
  sapply(
    alexandra_samples$Relative_Depth,
    function(x) {
      
      ages <- Bacon.Age.d(x)
      
      c(
        Age_BP = median(ages),
        Age_Lower = quantile(ages, 0.025),
        Age_Upper = quantile(ages, 0.975)
      )
      
    }
  )
)

alexandra_age_estimates <- as.data.frame(
  alexandra_age_estimates
)

alexandra_samples <- bind_cols(
  alexandra_samples,
  alexandra_age_estimates
)

alexandra_samples <- alexandra_samples %>%
  mutate(
    Age_ka = Age_BP / 1000,
    Age_Lower_ka = `Age_Lower.2.5%` / 1000,
    Age_Upper_ka = `Age_Upper.97.5%` / 1000
  )

write.csv(
  alexandra_samples,
  "Alexandra_Bacon_Ages.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Run Blanche
# --------------------------------------------------

Bacon(
  core = "Blanche",
  thick = 5
)

blanche_samples <- metadata %>%
  filter(CAVE == "Blanche")

blanche_age_estimates <- t(
  sapply(
    blanche_samples$Relative_Depth,
    function(x){
      
      ages <- Bacon.Age.d(x)
      
      c(
        Age_BP = median(ages),
        Age_Lower = quantile(ages, 0.025),
        Age_Upper = quantile(ages, 0.975)
      )
    }
  )
)

blanche_age_estimates <- as.data.frame(
  blanche_age_estimates
)

blanche_samples <- bind_cols(
  blanche_samples,
  blanche_age_estimates
)

blanche_samples <- blanche_samples %>%
  mutate(
    Age_ka = Age_BP / 1000,
    Age_Lower_ka = `Age_Lower.2.5%` / 1000,
    Age_Upper_ka = `Age_Upper.97.5%` / 1000
  )

write.csv(
  blanche_samples,
  "Blanche_Bacon_Ages.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Run Cathedral
# --------------------------------------------------

Bacon(
  core = "Cathedral",
  thick = 20
)

cathedral_samples <- metadata %>%
  filter(CAVE == "Cathedral")

cathedral_age_estimates <- t(
  sapply(
    cathedral_samples$Relative_Depth,
    function(x){
      
      ages <- Bacon.Age.d(x)
      
      c(
        Age_BP = median(ages),
        Age_Lower = quantile(ages, 0.025),
        Age_Upper = quantile(ages, 0.975)
      )
    }
  )
)

cathedral_age_estimates <- as.data.frame(
  cathedral_age_estimates
)

cathedral_samples <- bind_cols(
  cathedral_samples,
  cathedral_age_estimates
)

cathedral_samples <- cathedral_samples %>%
  mutate(
    Age_ka = Age_BP / 1000,
    Age_Lower_ka = `Age_Lower.2.5%` / 1000,
    Age_Upper_ka = `Age_Upper.97.5%` / 1000
  )

write.csv(
  cathedral_samples,
  "Cathedral_Bacon_Ages.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Run Grant
# --------------------------------------------------

Bacon(
  core = "Grant Hall",
  thick = 10
)

grant_samples <- metadata %>%
  filter(CAVE == "Grant Hall")

grant_age_estimates <- t(
  sapply(
    grant_samples$Relative_Depth,
    function(x){
      
      ages <- Bacon.Age.d(x)
      
      c(
        Age_BP = median(ages),
        Age_Lower = quantile(ages, 0.025),
        Age_Upper = quantile(ages, 0.975)
      )
    }
  )
)

grant_age_estimates <- as.data.frame(
  grant_age_estimates
)

grant_samples <- bind_cols(
  grant_samples,
  grant_age_estimates
)

grant_samples <- grant_samples %>%
  mutate(
    Age_ka = Age_BP / 1000,
    Age_Lower_ka = `Age_Lower.2.5%` / 1000,
    Age_Upper_ka = `Age_Upper.97.5%` / 1000
  )

write.csv(
  grant_samples,
  "GrantHall_Bacon_Ages.csv",
  row.names = FALSE
)



all_samples <- bind_rows(
  alexandra_samples,
  blanche_samples,
  cathedral_samples,
  grant_samples
)

write.csv(
  all_samples,
  "All_Caves_Bacon_Ages.csv",
  row.names = FALSE
)

# Combine all Bacon outputs

bacon_ages <- bind_rows(
  alexandra_samples,
  blanche_samples,
  cathedral_samples,
  grant_samples
) %>%
  select(
    SAMPLE,
    Age_BP,
    `Age_Lower.2.5%`,
    `Age_Upper.97.5%`,
    Age_ka,
    Age_Lower_ka,
    Age_Upper_ka
  )

# Join back to original metadata

metadata_with_ages <- metadata %>%
  left_join(
    bacon_ages,
    by = "SAMPLE"
  )

# Check

glimpse(metadata_with_ages)

# Save

write.csv(
  metadata_with_ages,
  "metadata_with_Bacon_ages.csv",
  row.names = FALSE
)
