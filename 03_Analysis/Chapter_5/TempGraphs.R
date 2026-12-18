####################################################################
# Libraries
####################################################################

library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(readxl)
library(tidyverse)
library(lubridate)
library(plotly)

setwd("/Users/siobhanevans/Library/CloudStorage/Box-Box/Data/DNA_Preservation")


####################################################################
# Function to break lines where temperature data are missing
####################################################################

# Break lines when:
# 1. More than one day separates consecutive measurements
# 2. A temperature reading is missing (NA)

break_gaps <- function(data, group_column, temp_column, max_gap = 1) {
  
  # Standardise dates
  data$Date <- as.Date(data$Date)
  
  # Sort by group and date
  data <- data[order(data[[group_column]], data$Date), ]
  
  # Identify missing temperature readings
  data$Missing <- is.na(data[[temp_column]])
  
  # Create segments separately for each temperature series
  data <- data %>%
    group_by(across(all_of(group_column))) %>%
    mutate(
      Gap = as.numeric(Date - lag(Date)),
      
      Segment = cumsum(
        Missing |
          lag(Missing, default = FALSE) |
          is.na(Gap) |
          Gap > max_gap
      )
    ) %>%
    ungroup()
  
  return(data)
}


####################################################################
# Inside vs Outside Temperatures
####################################################################


####################################################################
# Alexandra Cave
####################################################################

Alex <- read_excel("Alex_InsideVsOutside_2024-2025_Difference.xlsx")

Alex_clean <- Alex %>%
  select(
    Date,
    Inside_Avg = Total_Ave,
    Outside_Avg = Out_Avg
  )

Alex_long <- Alex_clean %>%
  pivot_longer(
    cols = c(Inside_Avg, Outside_Avg),
    names_to = "Location",
    values_to = "Temperature"
  )

Alex_long <- break_gaps(
  Alex_long,
  group_column = "Location",
  temp_column = "Temperature"
)

p <- ggplot(
  Alex_long,
  aes(
    x = Date,
    y = Temperature,
    color = Location,
    group = interaction(Location, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    color = "Location"
  ) +
  scale_color_manual(values = c(
    "Inside_Avg" = "steelblue",
    "Outside_Avg" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(p)
plot(p)

ggsave(
  "Alex_Temp.png",
  plot = p,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


####################################################################
# Blanche Cave
####################################################################

Blanche <- read_excel("Blanche_InsideVsOutside_2024-2025_Difference.xlsx")

Blanche_clean <- Blanche %>%
  select(
    Date,
    Inside_Avg = Total_Ave,
    Outside_Avg = Out_Avg
  )

Blanche_long <- Blanche_clean %>%
  pivot_longer(
    cols = c(Inside_Avg, Outside_Avg),
    names_to = "Location",
    values_to = "Temperature"
  )

Blanche_long <- break_gaps(
  Blanche_long,
  group_column = "Location",
  temp_column = "Temperature"
)

p1 <- ggplot(
  Blanche_long,
  aes(
    x = Date,
    y = Temperature,
    color = Location,
    group = interaction(Location, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    color = "Location"
  ) +
  scale_color_manual(values = c(
    "Inside_Avg" = "steelblue",
    "Outside_Avg" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(p1)
plot(p1)

ggsave(
  "Blanche_Temp.png",
  plot = p1,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


####################################################################
# Titans Shelter
####################################################################

Titans <- read_excel("Titans_InsideVsOutside_Difference.xlsx")

Titans_clean <- Titans %>%
  select(
    Date,
    Inside_Avg = In_Avg,
    Outside_Avg = Out_Avg
  )

Titans_long <- Titans_clean %>%
  pivot_longer(
    cols = c(Inside_Avg, Outside_Avg),
    names_to = "Location",
    values_to = "Temperature"
  )

Titans_long <- break_gaps(
  Titans_long,
  group_column = "Location",
  temp_column = "Temperature"
)

p4 <- ggplot(
  Titans_long,
  aes(
    x = Date,
    y = Temperature,
    color = Location,
    group = interaction(Location, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    color = "Location"
  ) +
  scale_color_manual(values = c(
    "Inside_Avg" = "steelblue",
    "Outside_Avg" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(p4)
plot(p4)

ggsave(
  "Titans_Temp.png",
  plot = p4,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


####################################################################
# Cathedral Cave
####################################################################

Cathedral <- read_excel("Cathedral_MyLogger.xlsx")

Cathedral_clean <- Cathedral %>%
  select(
    Date,
    Inside_Avg = Average_Internal,
    Outside_Avg = Average_External
  )

Cathedral_long <- Cathedral_clean %>%
  pivot_longer(
    cols = c(Inside_Avg, Outside_Avg),
    names_to = "Location",
    values_to = "Temperature"
  )

Cathedral_long <- break_gaps(
  Cathedral_long,
  group_column = "Location",
  temp_column = "Temperature"
)

p5 <- ggplot(
  Cathedral_long,
  aes(
    x = Date,
    y = Temperature,
    color = Location,
    group = interaction(Location, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  geom_point(size = 2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    color = "Location"
  ) +
  scale_color_manual(values = c(
    "Inside_Avg" = "steelblue",
    "Outside_Avg" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(p5)
plot(p5)

ggsave(
  "Cathedral_Temp.png",
  plot = p5,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

####################################################################
# Combined Inside vs Outside Temperature Plots
####################################################################

library(patchwork)

Combined_Temp <- ((p + p1) /
                    (p5 + p4)) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = list(c("A)", "B)", "C)", "D)"))
  ) &
  theme(
    plot.title = element_blank(),
    legend.position = "bottom",
    plot.tag = element_text(
      size = 18,
      face = "bold"
    ),
    plot.tag.position = c(0.02, 0.98)
  )

# Display combined plot
plot(Combined_Temp)

# Save combined figure
ggsave(
  "Combined_Cave_Temperatures.png",
  plot = Combined_Temp,
  width = 11,
  height = 7,
  units = "in",
  dpi = 300
)

####################################################################
# Deep vs Shallow Sediment Temperatures
####################################################################

####################################################################
# Alexandra Cave
####################################################################

# Read sediment temperature data
alex_deep_temp <- read_csv("Alex_sediment_deep_minmax.csv")
alex_shallow_temp <- read_csv("Alex_sediment_shallow_minmax.csv")

# Add depth categories and convert dates
alex_deep_temp <- alex_deep_temp %>%
  mutate(Depth = "Deep") %>%
  dplyr::rename(Date = `...1`) %>%
  mutate(Date = as.Date(Date, format = "%d/%m/%Y"))

alex_shallow_temp <- alex_shallow_temp %>%
  mutate(Depth = "Shallow") %>%
  dplyr::rename(Date = `...1`) %>%
  mutate(Date = as.Date(Date, format = "%d/%m/%Y"))

# Combine datasets
alex_sed_temp <- bind_rows(
  alex_deep_temp,
  alex_shallow_temp
)

# Break lines where temperature data are missing
alex_sed_temp <- break_gaps(
  alex_sed_temp,
  group_column = "Depth",
  temp_column = "Avg"
)

# Plot deep vs shallow average
Alex_average <- ggplot(
  alex_sed_temp,
  aes(
    x = Date,
    y = Avg,
    colour = Depth,
    group = interaction(Depth, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    colour = "Depth"
  ) +
  scale_color_manual(values = c(
    "Deep" = "steelblue",
    "Shallow" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(Alex_average)
plot(Alex_average)

ggsave(
  "Alex_sediment_Temp.png",
  plot = Alex_average,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


####################################################################
# Blanche Cave
####################################################################

# Read sediment temperature data
blanche_deep_temp <- read_csv("Blanche_sediment_deep_minmax.csv")
blanche_shallow_temp <- read_csv("Blanche_sediment_shallow_minmax.csv")

# Add depth categories and convert dates
blanche_deep_temp <- blanche_deep_temp %>%
  mutate(Depth = "Deep") %>%
  dplyr::rename(Date = `...1`) %>%
  mutate(Date = as.Date(Date, format = "%d/%m/%Y"))

blanche_shallow_temp <- blanche_shallow_temp %>%
  mutate(Depth = "Shallow") %>%
  dplyr::rename(Date = `...1`) %>%
  mutate(Date = as.Date(Date, format = "%d/%m/%Y"))

# Combine datasets
blanche_sed_temp <- bind_rows(
  blanche_deep_temp %>% dplyr::select(-Avg_Hum),
  blanche_shallow_temp %>% dplyr::select(-Avg_Hum)
)

# Break lines where temperature data are missing
blanche_sed_temp <- break_gaps(
  blanche_sed_temp,
  group_column = "Depth",
  temp_column = "Avg"
)

# Plot deep vs shallow average
Blanche_average <- ggplot(
  blanche_sed_temp,
  aes(
    x = Date,
    y = Avg,
    colour = Depth,
    group = interaction(Depth, Segment)
  )
) +
  geom_line(linewidth = 1.2, na.rm = TRUE) +
  labs(
    x = "Date",
    y = "Temperature (°C)",
    colour = "Depth"
  ) +
  scale_color_manual(values = c(
    "Deep" = "steelblue",
    "Shallow" = "firebrick"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top"
  )

ggplotly(Blanche_average)
plot(Blanche_average)

ggsave(
  "Blanche_sediment_Temp.png",
  plot = Blanche_average,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)


####################################################################
# Combined Deep vs Shallow Sediment Temperature Plots
####################################################################

library(patchwork)

Combined_Sediment_Temp <- (
  Alex_average + Blanche_average
) +
  plot_layout(
    guides = "collect",
    nrow = 2
  ) +
  plot_annotation(
    tag_levels = list(c("A)", "B)"))
  ) &
  theme(
    plot.title = element_blank(),
    legend.position = "bottom",
    plot.tag = element_text(
      size = 18,
      face = "bold"
    ),
    plot.tag.position = c(0.02, 0.98)
  )

# Display combined plot
plot(Combined_Sediment_Temp)

# Save combined figure
ggsave(
  "Combined_Sediment_Temperatures.png",
  plot = Combined_Sediment_Temp,
  width = 16,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Save PDF version for thesis
ggsave(
  "Combined_Sediment_Temperatures.pdf",
  plot = Combined_Sediment_Temp,
  width = 11,
  height = 5,
  units = "in"
)
