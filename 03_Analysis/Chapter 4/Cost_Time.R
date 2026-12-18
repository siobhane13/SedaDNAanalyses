library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggpattern)

setwd("~/Library/CloudStorage/Box-Box/Data/Method_comparison")

# -------------------------
# 1. IMPORT DATA
# -------------------------
df_cost <- read_excel("Library_prep_costs.xlsx")

# -------------------------
# 2. CLEAN DATA
# -------------------------
df_cost <- df_cost %>%
  mutate(
    Method = ifelse(Method == "ACAD", "BEMC", Method),
    cost_library = as.numeric(cost_library),
    
    # define consumable vs reagent
    Type = case_when(
      Component %in% c("Library", "PCR", "Cleanup") ~ "Consumable",
      Component %in% c("Reagent", "PCR_Reagent", "Cleanup_Reagent") ~ "Reagent"
    ),
    
    # define workflow step
    Step = case_when(
      Component %in% c("Library", "Reagent") ~ "Library",
      Component %in% c("PCR", "PCR_Reagent") ~ "PCR",
      Component %in% c("Cleanup", "Cleanup_Reagent") ~ "Purification"
    )
  )

# -------------------------
# 3. SET COMPONENT ORDER
# -------------------------
df_cost$Component <- factor(
  df_cost$Component,
  levels = c(
    "Library",
    "Reagent",
    "PCR",
    "PCR_Reagent",
    "Cleanup",
    "Cleanup_Reagent"
  )
)

# IMPORTANT:
# ensure stacking order follows component order
df_cost <- df_cost %>%
  arrange(Method, Component)

# -------------------------
# 4. TOTAL COSTS PER METHOD
# -------------------------
totals_cost <- df_cost %>%
  group_by(Method) %>%
  summarise(total_cost = sum(cost_library, na.rm = TRUE))

# -------------------------
# 5. COLOUR PALETTE
# -------------------------
custom_colors <- c(
  "Library" = "#1b9e77",
  "PCR" = "#d95f02",
  "Purification" = "#7570b3"
)

# -------------------------
# 6. FACTOR LEVELS
# -------------------------

# Workflow order
df_cost$Step <- factor(
  df_cost$Step,
  levels = c("Library", "PCR", "Purification")
)

# Component type order
df_cost$Type <- factor(
  df_cost$Type,
  levels = c("Consumable", "Reagent")
)

# -------------------------
# 7. COST PLOT
# -------------------------
cost <- ggplot(
  df_cost,
  aes(
    x = Method,
    y = cost_library,
    fill = Step,
    pattern = Type,
    alpha = Type,
    
    # stripe colour same as workflow colour
    pattern_colour = Step
  )
) +
  
  geom_bar_pattern(
    position = position_stack(reverse = FALSE),
    stat = "identity",
    width = 0.7,
    
    # softer stripe appearance
    pattern_fill = NA,
    pattern_density = 0.035,
    pattern_spacing = 0.03,
    pattern_angle = 45,
    pattern_size = 0.4
  ) +
  
  # total labels above bars
  geom_text(
    data = totals_cost,
    aes(
      x = Method,
      y = total_cost,
      label = round(total_cost, 2)
    ),
    inherit.aes = FALSE,
    vjust = -0.5,
    fontface = "bold",
    size = 4
  ) +
  
  # workflow colours
  scale_fill_manual(
    values = custom_colors,
    breaks = c("Library", "PCR", "Purification"),
    name = "Workflow Step"
  ) +
  
  # stripe colours match workflow colours
  scale_pattern_colour_manual(
    values = custom_colors,
    guide = "none"
  ) +
  
  # faded reagent background
  scale_alpha_manual(
    values = c(
      "Consumable" = 1,
      "Reagent" = 0.55
    ),
    guide = "none"
  ) +
  
  # patterns
  scale_pattern_manual(
    values = c(
      "Consumable" = "none",
      "Reagent" = "stripe"
    ),
    breaks = c("Consumable", "Reagent"),
    name = "Component"
  ) +
  
  labs(
    title = "Cost per Library by Method",
    x = "Library Prep Method",
    y = "Cost per Library ($AUD)"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold")
  ) +
  
  # clean legends
  guides(
    
    # COMPONENT TYPE FIRST
    pattern = guide_legend(
      order = 1,
      override.aes = list(
        fill = "grey70",
        pattern_colour = "grey30",
        alpha = 1
      )
    ),
    
    # WORKFLOW STEP SECOND
    fill = guide_legend(
      order = 2,
      override.aes = list(
        pattern = "none",
        alpha = 1
      )
    )
  ) +
  
  expand_limits(
    y = max(totals_cost$total_cost) * 1.1
  )


# ----------------------------------------------------
# Time Comparison (by method)
# ----------------------------------------------------

# -------------------------
# 1. IMPORT DATA
# -------------------------
df_time <- read_excel("Library_prep_time.xlsx")

# -------------------------
# 2. CLEAN DATA
# -------------------------
df_time <- df_time %>%
  mutate(
    Method = ifelse(Method == "ACAD", "BEMC", Method),
    Time = as.numeric(Time),
    
    # merge workflow steps
    Workflow_Step = case_when(
      Component == "Library" ~ "Library",
      
      Component %in% c(
        "PCR",
        "PCR 1",
        "PCR 2"
      ) ~ "PCR",
      
      Component %in% c(
        "Cleanup",
        "Cleanup 1",
        "Cleanup 2"
      ) ~ "Purification"
    )
  )

# -------------------------
# 3. SET ORDER
# -------------------------
df_time$Workflow_Step <- factor(
  df_time$Workflow_Step,
  levels = c("Library", "PCR", "Purification")
)

# IMPORTANT:
# ensure proper stacking order
df_time <- df_time %>%
  arrange(Method, Workflow_Step)

# -------------------------
# 4. TOTAL TIME PER METHOD
# -------------------------
totals_time <- df_time %>%
  group_by(Method) %>%
  summarise(total_time = sum(Time, na.rm = TRUE))

# -------------------------
# 5. PLOT (TIME)
# -------------------------
time <- ggplot(
  df_time,
  aes(
    x = Method,
    y = Time,
    fill = Workflow_Step
  )
) +
  
  geom_bar(
    stat = "identity",
    width = 0.7,
    position = position_stack(reverse = FALSE)
  ) +
  
  # total labels
  geom_text(
    data = totals_time,
    aes(
      x = Method,
      y = total_time,
      label = round(total_time, 2)
    ),
    inherit.aes = FALSE,
    vjust = -0.5,
    fontface = "bold",
    size = 4
  ) +
  
  # SAME colours as cost plot
  scale_fill_manual(
    values = custom_colors,
    breaks = c("Library", "PCR", "Purification"),
    guide = "none"
  ) +
  
  labs(
    title = "Time per Library by Method",
    x = "Library Prep Method",
    y = "Time per Library (Hour)"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  ) +
  
  expand_limits(
    y = max(totals_time$total_time) * 1.1
  )


# -------------------------
# COMBINED FIGURE
# -------------------------
combined_plot <- (cost / time) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  
  theme(
    legend.position = "right",
    legend.justification = "center"
  )

combined_plot

ggsave(
  "Cost_Time_Comparison.png",
  plot = combined_plot,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
