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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Blanche")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_blanche <- import_biom(
  "Blanche-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_blanche) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_blanche)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_blanche) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_blanche)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_blanche) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_blanche)
)

# Remove leading/trailing spaces
sample_names(otu_raw_blanche) <- trimws(
  sample_names(otu_raw_blanche)
)


# Check cleaned sample names
sample_names(otu_raw_blanche)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format)
# -----------------------------

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format) - Blanche
# -----------------------------

tax_df_blanche <- as.data.frame(tax_table(otu_raw_blanche))
taxa_ids_blanche <- taxa_names(otu_raw_blanche)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_blanche <- data.frame(
  Domain  = extract_rank("d__", tax_df_blanche),
  Kingdom = extract_rank("k__", tax_df_blanche),
  Phylum  = extract_rank("p__", tax_df_blanche),
  Class   = extract_rank("c__", tax_df_blanche),
  Order   = extract_rank("o__", tax_df_blanche),
  Family  = extract_rank("f__", tax_df_blanche),
  Genus   = extract_rank("g__", tax_df_blanche),
  Species = extract_rank("s__", tax_df_blanche)
)

tax_fixed_blanche[] <- lapply(
  tax_fixed_blanche,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_blanche) <- taxa_ids_blanche

tax_table(otu_raw_blanche) <- tax_table(
  as.matrix(tax_fixed_blanche)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_blanche <- prune_taxa(
  taxa_sums(otu_raw_blanche) > 0,
  otu_raw_blanche
)


# Remove samples with zero reads
otu_raw_blanche <- prune_samples(
  sample_sums(otu_raw_blanche) > 0,
  otu_raw_blanche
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
  nsamples(otu_raw_blanche),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_blanche),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_blanche <- tax_glom(
  otu_raw_blanche,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_blanche <- as.character(
  tax_table(ps_genus_blanche)[, "Genus"]
)

valid_genus_blanche <- !is.na(genus_names_blanche) &
  trimws(genus_names_blanche) != "" &
  trimws(genus_names_blanche) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_blanche <- prune_taxa(
  valid_genus_blanche,
  ps_genus_blanche
)

# Remove samples with zero reads remaining
ps_genus_blanche <- prune_samples(
  sample_sums(ps_genus_blanche) > 0,
  ps_genus_blanche
)

# Remove any taxa that now have zero reads
ps_genus_blanche <- prune_taxa(
  taxa_sums(ps_genus_blanche) > 0,
  ps_genus_blanche
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_blanche), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_blanche), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_blanche)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_blanche),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_blanche)
  )
)
# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_blanche <- 10

genus_totals_blanche <- taxa_sums(ps_genus_blanche)

top_genera_blanche <- names(
  sort(genus_totals_blanche, decreasing = TRUE)
)[
  seq_len(min(top_n_blanche, length(genus_totals_blanche)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_blanche <- psmelt(ps_genus_blanche)

df_genus_raw_blanche <- df_genus_raw_blanche %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_blanche,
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
df_genus_RA_blanche <- df_genus_raw_blanche %>%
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
  "SE0047" = 189, "SE0048" = 183.5, "SE0049" = 175,
  "SE0050" = 167, "SE0051" = 160, "SE0052" = 153,
  "SE0053" = 147.5, "SE0054" = 138, "SE0055" = 132,
  "SE0056" = 124.5, "SE0057" = 119, "SE0058" = 112,
  "SE0060" = 103.5, "SE0061" = 100,
  "SE0062" = 96, "SE0063" = 93.5, "SE0064" = 90.5,
  "SE0066" = 83, "SE0067" = 79,
  "SE0068" = 76, "SE0069" = 72, 
  "SE0075" = 47.5, "SE0076" = 44.5,
  "SE0078" = 32.5, "SE0079" = 28.9,
  "SE0080" = 23.5, "SE0081" = 19.5, "SE0082" = 14.5,
  "SE0083" = 9, "SE0084" = 6, "SE0085" = 2
)

# Get original sample names and numeric SE numbers
df_genus_RA_blanche <- df_genus_RA_blanche %>%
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
sample_order_table_blanche <- df_genus_RA_blanche %>%
  distinct(Sample_original, SE_number, Depth) %>%
  arrange(SE_number, Sample_original)

# Set factor levels so the plot preserves that order
depth_order_blanche <- unique(sample_order_table_blanche$Depth)

df_genus_RA_blanche$Depth <- factor(
  df_genus_RA_blanche$Depth,
  levels = depth_order_blanche
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_blanche <- df_genus_RA_blanche %>%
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
genus_levels_blanche <- c(
  genus_order_blanche,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_blanche$Genus_plot))
)

df_genus_RA_blanche$Genus_plot <- factor(
  df_genus_RA_blanche$Genus_plot,
  levels = unique(genus_levels_blanche)
)

# Distinct colours for the genera
palette_blanche <- c(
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
genus_colours_blanche <- setNames(
  rep(palette_blanche, length.out = length(genus_order_blanche)),
  genus_order_blanche
)

genus_colours_blanche["Other"] <- "grey80"
genus_colours_blanche["Unclassified"] <- "grey50"


# ============================================================
# 12. Total genus-assigned read counts
# ============================================================

sample_reads_blanche <- data.frame(
  Sample_original = sample_names(ps_genus_blanche),
  Total_Reads = as.numeric(sample_sums(ps_genus_blanche))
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
sample_reads_blanche$Depth <- factor(
  sample_reads_blanche$Depth,
  levels = depth_order_blanche
)

# ============================================================
# 13. Genus Relative Abundance Bar Plot (horizontal)
# ============================================================

p_mammal_genus_RA_blanche <- ggplot(
  df_genus_RA_blanche,
  aes(
    x = Depth,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_blanche,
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
    values = genus_colours_blanche,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Blanche Cave",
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
print(p_mammal_genus_RA_blanche)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_blanche.png",
  p_mammal_genus_RA_blanche,
  width = 16,
  height = 8,
  dpi = 300
)
