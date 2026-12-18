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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Grant")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_grant <- import_biom(
  "Grant-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_grant) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_grant)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_grant) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_grant)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_grant) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_grant)
)

# Remove leading/trailing spaces
sample_names(otu_raw_grant) <- trimws(
  sample_names(otu_raw_grant)
)


# Check cleaned sample names
sample_names(otu_raw_grant)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format)
# -----------------------------

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format) - Grant
# -----------------------------

tax_df_grant <- as.data.frame(tax_table(otu_raw_grant))
taxa_ids_grant <- taxa_names(otu_raw_grant)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_grant <- data.frame(
  Domain  = extract_rank("d__", tax_df_grant),
  Kingdom = extract_rank("k__", tax_df_grant),
  Phylum  = extract_rank("p__", tax_df_grant),
  Class   = extract_rank("c__", tax_df_grant),
  Order   = extract_rank("o__", tax_df_grant),
  Family  = extract_rank("f__", tax_df_grant),
  Genus   = extract_rank("g__", tax_df_grant),
  Species = extract_rank("s__", tax_df_grant)
)

tax_fixed_grant[] <- lapply(
  tax_fixed_grant,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_grant) <- taxa_ids_grant

tax_table(otu_raw_grant) <- tax_table(
  as.matrix(tax_fixed_grant)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_grant <- prune_taxa(
  taxa_sums(otu_raw_grant) > 0,
  otu_raw_grant
)


# Remove samples with zero reads
otu_raw_grant <- prune_samples(
  sample_sums(otu_raw_grant) > 0,
  otu_raw_grant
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
  nsamples(otu_raw_grant),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_grant),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_grant <- tax_glom(
  otu_raw_grant,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_grant <- as.character(
  tax_table(ps_genus_grant)[, "Genus"]
)

valid_genus_grant <- !is.na(genus_names_grant) &
  trimws(genus_names_grant) != "" &
  trimws(genus_names_grant) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_grant <- prune_taxa(
  valid_genus_grant,
  ps_genus_grant
)

# Remove samples with zero reads remaining
ps_genus_grant <- prune_samples(
  sample_sums(ps_genus_grant) > 0,
  ps_genus_grant
)

# Remove any taxa that now have zero reads
ps_genus_grant <- prune_taxa(
  taxa_sums(ps_genus_grant) > 0,
  ps_genus_grant
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_grant), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_grant), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_grant)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_grant),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_grant)
  )
)
# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_grant <- 10

genus_totals_grant <- taxa_sums(ps_genus_grant)

top_genera_grant <- names(
  sort(genus_totals_grant, decreasing = TRUE)
)[
  seq_len(min(top_n_grant, length(genus_totals_grant)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_grant <- psmelt(ps_genus_grant)

df_genus_raw_grant <- df_genus_raw_grant %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_grant,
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
df_genus_RA_grant <- df_genus_raw_grant %>%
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
  "SE0087" = 138.5, "SE0088" = 133.5, "SE0089" = 125.5,
  "SE0090" = 115.5, "SE0091" = 106.5, "SE0092" = 96.5,
  "SE0093" = 89,    "SE0094" = 86,    "SE0095" = 76.5,
  "SE0096" = 68,    "SE0097" = 59.5,  "SE0098" = 55
)

# Get original sample names and numeric SE numbers
df_genus_RA_grant <- df_genus_RA_grant %>%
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
sample_order_table_grant <- df_genus_RA_grant %>%
  distinct(Sample_original, SE_number, Depth) %>%
  arrange(SE_number, Sample_original)

# Set factor levels so the plot preserves that order
depth_order_grant <- unique(sample_order_table_grant$Depth)

df_genus_RA_grant$Depth <- factor(
  df_genus_RA_grant$Depth,
  levels = depth_order_grant
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_grant <- df_genus_RA_grant %>%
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
genus_levels_grant <- c(
  genus_order_grant,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_grant$Genus_plot))
)

df_genus_RA_grant$Genus_plot <- factor(
  df_genus_RA_grant$Genus_plot,
  levels = unique(genus_levels_grant)
)

# Distinct colours for the genera
palette_grant <- c(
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
genus_colours_grant <- setNames(
  rep(palette_grant, length.out = length(genus_order_grant)),
  genus_order_grant
)

genus_colours_grant["Other"] <- "grey80"
genus_colours_grant["Unclassified"] <- "grey50"


# ============================================================
# 12. Total genus-assigned read counts
# ============================================================

sample_reads_grant <- data.frame(
  Sample_original = sample_names(ps_genus_grant),
  Total_Reads = as.numeric(sample_sums(ps_genus_grant))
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
sample_reads_grant$Depth <- factor(
  sample_reads_grant$Depth,
  levels = depth_order_grant
)

# ============================================================
# 13. Genus Relative Abundance Bar Plot (horizontal)
# ============================================================

p_mammal_genus_RA_grant <- ggplot(
  df_genus_RA_grant,
  aes(
    x = Depth,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_grant,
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
    values = genus_colours_grant,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Grant Hall",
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
print(p_mammal_genus_RA_grant)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_grant.png",
  p_mammal_genus_RA_grant,
  width = 16,
  height = 8,
  dpi = 300
)
