# ============================================================
# MAMMAL COMMUNITY RELATIVE ABUNDANCE THROUGH TIME
#
# Workflow:
#   1. Import BIOM
#   2. Clean sample names
#   3. Agglomerate to Family
#   4. Convert to Relative Abundance
#   5. Order samples by SE number
#   6. Create RA bar plot
#
# NO rarefaction
# NO subsampling
# NO EBCs
# NO decontam
# NO mammal filtering
# ============================================================


# ============================================================
# 1. Load packages
# ============================================================

library(phyloseq)
library(ggplot2)
library(dplyr)
library(viridis)

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Cathedral")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_cathedral <- import_biom(
  "Cathedral-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_cathedral) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_cathedral)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_cathedral) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_cathedral)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_cathedral) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_cathedral)
)

sample_names(otu_raw_cathedral) <- sub(
  "\\.ENV.*",
  "",
  sample_names(otu_raw_cathedral)
)

# Remove leading/trailing spaces
sample_names(otu_raw_cathedral) <- trimws(
  sample_names(otu_raw_cathedral)
)

otu_raw_cathedral <- prune_samples(
  !grepl("^SE0115", sample_names(otu_raw_cathedral)),
  otu_raw_cathedral
)

# Check cleaned sample names
sample_names(otu_raw_cathedral)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format) - Cathedral
# -----------------------------

tax_df_cathedral <- as.data.frame(tax_table(otu_raw_cathedral))
taxa_ids_cathedral <- taxa_names(otu_raw_cathedral)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_cathedral <- data.frame(
  Domain  = extract_rank("d__", tax_df_cathedral),
  Kingdom = extract_rank("k__", tax_df_cathedral),
  Phylum  = extract_rank("p__", tax_df_cathedral),
  Class   = extract_rank("c__", tax_df_cathedral),
  Order   = extract_rank("o__", tax_df_cathedral),
  Family  = extract_rank("f__", tax_df_cathedral),
  Genus   = extract_rank("g__", tax_df_cathedral),
  Species = extract_rank("s__", tax_df_cathedral)
)

tax_fixed_cathedral[] <- lapply(
  tax_fixed_cathedral,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_cathedral) <- taxa_ids_cathedral

tax_table(otu_raw_cathedral) <- tax_table(
  as.matrix(tax_fixed_cathedral)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_cathedral <- prune_taxa(
  taxa_sums(otu_raw_cathedral) > 0,
  otu_raw_cathedral
)


# Remove samples with zero reads
otu_raw_cathedral <- prune_samples(
  sample_sums(otu_raw_cathedral) > 0,
  otu_raw_cathedral
)


# ============================================================
# 6. Check dataset
# ============================================================

cat(
  "\n============================\n"
)

cat(
  "DATASET\n"
)

cat(
  "============================\n"
)

cat(
  "Samples:",
  nsamples(otu_raw_cathedral),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_cathedral),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_cathedral <- tax_glom(
  otu_raw_cathedral,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_cathedral <- as.character(
  tax_table(ps_genus_cathedral)[, "Genus"]
)

valid_genus_cathedral <- !is.na(genus_names_cathedral) &
  trimws(genus_names_cathedral) != "" &
  trimws(genus_names_cathedral) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_cathedral <- prune_taxa(
  valid_genus_cathedral,
  ps_genus_cathedral
)

# Remove samples with zero reads remaining
ps_genus_cathedral <- prune_samples(
  sample_sums(ps_genus_cathedral) > 0,
  ps_genus_cathedral
)

# Remove any taxa that now have zero reads
ps_genus_cathedral <- prune_taxa(
  taxa_sums(ps_genus_cathedral) > 0,
  ps_genus_cathedral
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_cathedral), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_cathedral), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_cathedral)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_cathedral),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_cathedral)
  )
)
# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_cathedral <- 10

genus_totals_cathedral <- taxa_sums(ps_genus_cathedral)

top_genera_cathedral <- names(
  sort(genus_totals_cathedral, decreasing = TRUE)
)[
  seq_len(min(top_n_cathedral, length(genus_totals_cathedral)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_cathedral <- psmelt(ps_genus_cathedral)

df_genus_raw_cathedral <- df_genus_raw_cathedral %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_cathedral,
      as.character(Genus),
      "Other"
    ),
    # Handle missing genus names
    Genus_plot = ifelse(
      is.na(Genus_plot) | Genus_plot == "" | Genus_plot == "NA",
      "Unclassified",
      Genus_plot
    )
  )

# Convert each sample to relative abundance (%)
df_genus_RA_cathedral <- df_genus_raw_cathedral %>%
  group_by(Sample) %>%
  mutate(
    Abundance = Abundance / sum(Abundance, na.rm = TRUE) * 100
  ) %>%
  ungroup() %>%
  group_by(Sample, Genus_plot) %>%
  summarise(
    Abundance = sum(Abundance, na.rm = TRUE),
    .groups = "drop"
  )


# ============================================================
# 10. Define depth labels and preserve sample order
# ============================================================

depth_map <- c(
  "SE0116" = 624, "SE0117" = 629, "SE0118" = 634,
  "SE0119" = 639, "SE0120" = 644, "SE0121" = 649,
  "SE0122" = 654, "SE0123" = 659, "SE0124" = 664,
  "SE0125" = 635, "SE0126" = 635, "SE0127" = 650,
  "SE0128" = 665, "SE0129" = 644, "SE0130" = 636
)

wall_map <- c(
  "SE0116" = "North",
  "SE0117" = "North",
  "SE0118" = "North",
  "SE0119" = "North",
  "SE0120" = "North",
  "SE0121" = "North",
  "SE0122" = "North",
  "SE0123" = "North",
  "SE0124" = "North",
  "SE0125" = "North",
  "SE0126" = "East",
  "SE0127" = "South",
  "SE0128" = "East",
  "SE0129" = "South",
  "SE0130" = "South"
)

# Add sample ID, depth, wall and combined axis label
df_genus_RA_cathedral <- df_genus_RA_cathedral %>%
  mutate(
    Sample_original = as.character(Sample),
    
    Sample_ID = stringr::str_extract(
      Sample_original,
      "^SE\\d+"
    ),
    
    SE_number = as.numeric(
      stringr::str_extract(Sample_original, "(?<=^SE)\\d+")
    ),
    
    Depth_cm = unname(depth_map[Sample_ID]),
    
    Wall = unname(wall_map[Sample_ID]),
    
    Depth_Wall = ifelse(
      !is.na(Depth_cm) & !is.na(Wall),
      paste0(Wall, " – ", Depth_cm),
      Sample_original
    )
  )

sample_order_table_cathedral <- df_genus_RA_cathedral %>%
  distinct(
    Sample_original,
    Sample_ID,
    SE_number,
    Depth_cm,
    Wall,
    Depth_Wall
  ) %>%
  arrange(
    is.na(Depth_cm),
    Depth_cm,
    SE_number,
    Sample_original
  )

# Establish factor levels in depth order
depth_order_cathedral <- sample_order_table_cathedral %>%
  pull(Depth_Wall) %>%
  as.character() %>%
  unique()

# Reverse the levels so shallowest depth appears at the top
df_genus_RA_cathedral$Depth_Wall <- factor(
  df_genus_RA_cathedral$Depth_Wall,
  levels = rev(depth_order_cathedral)
)

# Check the final order
sample_order_table_cathedral %>%
  select(Sample_original, Wall, Depth_cm, Depth_Wall) %>%
  print(n = Inf)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_cathedral <- df_genus_RA_cathedral %>%
  filter(Genus_plot != "Other") %>%
  group_by(Genus_plot) %>%
  summarise(
    Total = sum(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Total)) %>%
  pull(Genus_plot) %>%
  as.character()

# Keep Other and Unclassified at the end of the legend
genus_levels_cathedral <- c(
  genus_order_cathedral,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_cathedral$Genus_plot))
)

df_genus_RA_cathedral$Genus_plot <- factor(
  df_genus_RA_cathedral$Genus_plot,
  levels = unique(genus_levels_cathedral)
)

# Distinct colours for the genera
palette_cathedral <- c(
  "#6A3D9A",
  "#E31A1C",
  "#1F78B4",
  "#33A02C",
  "#FF7F00",
  "#6A9FB5",
  "#B15928",
  "#984EA3",
  "#A6CEE3",
  "#B2DF8A"
)

# Assign colours by the actual genus names
genus_colours_cathedral <- setNames(
  rep(palette_cathedral, length.out = length(genus_order_cathedral)),
  genus_order_cathedral
)

genus_colours_cathedral["Other"] <- "grey80"
genus_colours_cathedral["Unclassified"] <- "grey50"


# ============================================================
# 12. Total raw read counts with wall + depth labels
# ============================================================

sample_reads_cathedral <- data.frame(
  Sample_original = sample_names(otu_raw_cathedral),
  Total_Reads = as.numeric(sample_sums(otu_raw_cathedral))
) %>%
  mutate(
    Sample_ID = stringr::str_extract(
      Sample_original,
      "^SE\\d+"
    ),
    
    Depth_cm = unname(depth_map[Sample_ID]),
    
    Wall = unname(wall_map[Sample_ID]),
    
    Depth_Wall = ifelse(
      !is.na(Depth_cm) & !is.na(Wall),
      paste0(Wall, " – ", Depth_cm),
      Sample_original
    ))

sample_reads_cathedral$Depth_Wall <- factor(
  sample_reads_cathedral$Depth_Wall,
  levels = rev(depth_order_cathedral)
)


# ============================================================
# 13. Genus Relative Abundance Bar Plot
# ============================================================

p_mammal_genus_RA_cathedral <- ggplot(
  df_genus_RA_cathedral,
  aes(
    x = Depth_Wall,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_cathedral,
    aes(
      x = Depth_Wall,
      y = 101,
      label = format(
        Total_Reads,
        big.mark = ",",
        scientific = FALSE
      )
    ),
    inherit.aes = FALSE,
    size = 3,
    hjust = 0
  ) +
  
  scale_fill_manual(
    values = genus_colours_cathedral,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Cathedral Cave",
    x = "Wall and Depth (cm)",
    y = "Relative Abundance (%)",
    fill = "Genus"
  ) +
  
  coord_flip() +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

print(p_mammal_genus_RA_cathedral)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_cathedral.png",
  p_mammal_genus_RA_cathedral,
  width = 16,
  height = 8,
  dpi = 300
)
