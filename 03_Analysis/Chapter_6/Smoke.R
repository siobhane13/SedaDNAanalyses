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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Smoke")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_smoke <- import_biom(
  "Smoke-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_smoke) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_smoke)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_smoke) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_smoke)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_smoke) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_smoke)
)

# Remove leading/trailing spaces
sample_names(otu_raw_smoke) <- trimws(
  sample_names(otu_raw_smoke)
)


# Check cleaned sample names
sample_names(otu_raw_smoke)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format)
# -----------------------------

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format) - Smoke
# -----------------------------

tax_df_smoke <- as.data.frame(tax_table(otu_raw_smoke))
taxa_ids_smoke <- taxa_names(otu_raw_smoke)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_smoke <- data.frame(
  Domain  = extract_rank("d__", tax_df_smoke),
  Kingdom = extract_rank("k__", tax_df_smoke),
  Phylum  = extract_rank("p__", tax_df_smoke),
  Class   = extract_rank("c__", tax_df_smoke),
  Order   = extract_rank("o__", tax_df_smoke),
  Family  = extract_rank("f__", tax_df_smoke),
  Genus   = extract_rank("g__", tax_df_smoke),
  Species = extract_rank("s__", tax_df_smoke)
)

tax_fixed_smoke[] <- lapply(
  tax_fixed_smoke,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_smoke) <- taxa_ids_smoke

tax_table(otu_raw_smoke) <- tax_table(
  as.matrix(tax_fixed_smoke)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_smoke <- prune_taxa(
  taxa_sums(otu_raw_smoke) > 0,
  otu_raw_smoke
)


# Remove samples with zero reads
otu_raw_smoke <- prune_samples(
  sample_sums(otu_raw_smoke) > 0,
  otu_raw_smoke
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
  nsamples(otu_raw_smoke),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_smoke),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_smoke <- tax_glom(
  otu_raw_smoke,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_smoke <- as.character(
  tax_table(ps_genus_smoke)[, "Genus"]
)

valid_genus_smoke <- !is.na(genus_names_smoke) &
  trimws(genus_names_smoke) != "" &
  trimws(genus_names_smoke) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_smoke <- prune_taxa(
  valid_genus_smoke,
  ps_genus_smoke
)

# Remove samples with zero reads remaining
ps_genus_smoke <- prune_samples(
  sample_sums(ps_genus_smoke) > 0,
  ps_genus_smoke
)

# Remove any taxa that now have zero reads
ps_genus_smoke <- prune_taxa(
  taxa_sums(ps_genus_smoke) > 0,
  ps_genus_smoke
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_smoke), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_smoke), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_smoke)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_smoke),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_smoke)
  )
)
# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_smoke <- 10

genus_totals_smoke <- taxa_sums(ps_genus_smoke)

top_genera_smoke <- names(
  sort(genus_totals_smoke, decreasing = TRUE)
)[
  seq_len(min(top_n_smoke, length(genus_totals_smoke)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_smoke <- psmelt(ps_genus_smoke)

df_genus_raw_smoke <- df_genus_raw_smoke %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_smoke,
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
df_genus_RA_smoke <- df_genus_raw_smoke %>%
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
  "SE0143" = 8.75,
  "SE0144" = 11.25,
  "SE0145" = 13.75,
  "SE0146" = 16.25,
  "SE0147" = 18.75,
  "SE0148" = 21.25,
  "SE0149" = 23.75
)

# Get original sample names and numeric SE numbers
df_genus_RA_smoke <- df_genus_RA_smoke %>%
  mutate(
    Sample_original = as.character(Sample),
    SE_number = as.numeric(
      stringr::str_extract(Sample_original, "(?<=^SE)\\d+")
    ),
    Depth = unname(
      depth_map[
        stringr::str_extract(Sample_original, "^SE\\d+")
      ]
    ),
    Depth = ifelse(
      is.na(Depth),
      Sample_original,
      Depth
    )
  )

# Establish sample order by SE number
sample_order_table_smoke <- df_genus_RA_smoke %>%
  distinct(Sample_original, SE_number, Depth) %>%
  arrange(SE_number, Sample_original)

# Set factor levels so the plot preserves that order
depth_order_smoke <- unique(sample_order_table_smoke$Depth)

df_genus_RA_smoke$Depth <- factor(
  df_genus_RA_smoke$Depth,
  levels = depth_order_smoke
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_smoke <- df_genus_RA_smoke %>%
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
genus_levels_smoke <- c(
  genus_order_smoke,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_smoke$Genus_plot))
)

df_genus_RA_smoke$Genus_plot <- factor(
  df_genus_RA_smoke$Genus_plot,
  levels = unique(genus_levels_smoke)
)

# Distinct colours for the genera
palette_smoke <- c(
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
genus_colours_smoke <- setNames(
  rep(palette_smoke, length.out = length(genus_order_smoke)),
  genus_order_smoke
)

genus_colours_smoke["Other"] <- "grey80"
genus_colours_smoke["Unclassified"] <- "grey50"


# ============================================================
# 12. Total genus-assigned read counts
# ============================================================

sample_reads_smoke <- data.frame(
  Sample_original = sample_names(ps_genus_smoke),
  Total_Reads = as.numeric(sample_sums(ps_genus_smoke))
) %>%
  mutate(
    Depth = unname(
      depth_map[
        stringr::str_extract(Sample_original, "^SE\\d+")
      ]
    ),
    Depth = ifelse(
      is.na(Depth),
      Sample_original,
      Depth
    )
  )

# Use the same depth factor order as the abundance plot
sample_reads_smoke$Depth <- factor(
  sample_reads_smoke$Depth,
  levels = depth_order_smoke
)

# ============================================================
# 13. Genus Relative Abundance Bar Plot (horizontal)
# ============================================================

p_mammal_genus_RA_smoke <- ggplot(
  df_genus_RA_smoke,
  aes(
    x = Depth,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_smoke,
    aes(
      x = Depth,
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
    values = genus_colours_smoke,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Smoke-Tortise Cave",
    x = "Depth (cm)",
    y = "Relative Abundance (%)",
    fill = "Genus"
  ) +
  
  coord_flip() +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )


# Display plot
print(p_mammal_genus_RA_smoke)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_smoke.png",
  p_mammal_genus_RA_smoke,
  width = 16,
  height = 8,
  dpi = 300
)
