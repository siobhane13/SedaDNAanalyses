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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Douglas")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_douglas <- import_biom(
  "Douglas-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_douglas) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_douglas)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_douglas) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_douglas)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_douglas) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_douglas)
)

# Remove leading/trailing spaces
sample_names(otu_raw_douglas) <- trimws(
  sample_names(otu_raw_douglas)
)


# Check cleaned sample names
sample_names(otu_raw_douglas)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format)
# -----------------------------

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format) - Douglas
# -----------------------------

tax_df_douglas <- as.data.frame(tax_table(otu_raw_douglas))
taxa_ids_douglas <- taxa_names(otu_raw_douglas)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_douglas <- data.frame(
  Domain  = extract_rank("d__", tax_df_douglas),
  Kingdom = extract_rank("k__", tax_df_douglas),
  Phylum  = extract_rank("p__", tax_df_douglas),
  Class   = extract_rank("c__", tax_df_douglas),
  Order   = extract_rank("o__", tax_df_douglas),
  Family  = extract_rank("f__", tax_df_douglas),
  Genus   = extract_rank("g__", tax_df_douglas),
  Species = extract_rank("s__", tax_df_douglas)
)

tax_fixed_douglas[] <- lapply(
  tax_fixed_douglas,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_douglas) <- taxa_ids_douglas

tax_table(otu_raw_douglas) <- tax_table(
  as.matrix(tax_fixed_douglas)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_douglas <- prune_taxa(
  taxa_sums(otu_raw_douglas) > 0,
  otu_raw_douglas
)


# Remove samples with zero reads
otu_raw_douglas <- prune_samples(
  sample_sums(otu_raw_douglas) > 0,
  otu_raw_douglas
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
  nsamples(otu_raw_douglas),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_douglas),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_douglas <- tax_glom(
  otu_raw_douglas,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_douglas <- as.character(
  tax_table(ps_genus_douglas)[, "Genus"]
)

valid_genus_douglas <- !is.na(genus_names_douglas) &
  trimws(genus_names_douglas) != "" &
  trimws(genus_names_douglas) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_douglas <- prune_taxa(
  valid_genus_douglas,
  ps_genus_douglas
)

# Remove samples with zero reads remaining
ps_genus_douglas <- prune_samples(
  sample_sums(ps_genus_douglas) > 0,
  ps_genus_douglas
)

# Remove any taxa that now have zero reads
ps_genus_douglas <- prune_taxa(
  taxa_sums(ps_genus_douglas) > 0,
  ps_genus_douglas
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_douglas), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_douglas), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_douglas)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_douglas),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_douglas)
  )
)

# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_douglas <- 10

genus_totals_douglas <- taxa_sums(ps_genus_douglas)

top_genera_douglas <- names(
  sort(genus_totals_douglas, decreasing = TRUE)
)[
  seq_len(min(top_n_douglas, length(genus_totals_douglas)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_douglas <- psmelt(ps_genus_douglas)

df_genus_raw_douglas <- df_genus_raw_douglas %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_douglas,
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
df_genus_RA_douglas <- df_genus_raw_douglas %>%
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
  "SE0099" = 161, "SE0100" = 95.5, "SE0101" = 77.5,
  "SE0102" = 55.5, "SE0103" = 38, "SE0104" = 16,
  "SE0105" = 86, "SE0106" = 71, "SE0107" = 61,
  "SE0108" = 57, "SE0109" = 47, "SE0110" = 34,
  "SE0111" = 26, "SE0112" = 22, "SE0113" = 11,
  "SE0114" = 4.5, "SE0115" = 1
)

pit_map <- c(
  "SE0099" = "Pit 1",
  "SE0100" = "Pit 1",
  "SE0101" = "Pit 1",
  "SE0102" = "Pit 1",
  "SE0103" = "Pit 1",
  "SE0104" = "Pit 1",
  "SE0105" = "Pit 2",
  "SE0106" = "Pit 2",
  "SE0107" = "Pit 2",
  "SE0108" = "Pit 2",
  "SE0109" = "Pit 2",
  "SE0110" = "Pit 2",
  "SE0111" = "Pit 2",
  "SE0112" = "Pit 2",
  "SE0113" = "Pit 2",
  "SE0114" = "Pit 2",
  "SE0115" = "Pit 2"
)

df_genus_RA_douglas <- df_genus_RA_douglas %>%
  mutate(
    Pit = pit_map[
      stringr::str_extract(
        Sample_original,
        "^SE\\d+"
      )
    ]
  )

# Get original sample names and numeric SE numbers
df_genus_RA_douglas <- df_genus_RA_douglas %>%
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
sample_order_table_douglas <- df_genus_RA_douglas %>%
  distinct(Sample_original, SE_number, Depth) %>%
  arrange(SE_number, Sample_original)

# Set factor levels so the plot preserves that order
depth_order_douglas <- unique(sample_order_table_douglas$Depth)

df_genus_RA_douglas$Depth <- factor(
  df_genus_RA_douglas$Depth,
  levels = depth_order_douglas
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_douglas <- df_genus_RA_douglas %>%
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
genus_levels_douglas <- c(
  genus_order_douglas,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_douglas$Genus_plot))
)

df_genus_RA_douglas$Genus_plot <- factor(
  df_genus_RA_douglas$Genus_plot,
  levels = unique(genus_levels_douglas)
)

# Distinct colours for the genera
palette_douglas <- c(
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
genus_colours_douglas <- setNames(
  rep(palette_douglas, length.out = length(genus_order_douglas)),
  genus_order_douglas
)

genus_colours_douglas["Other"] <- "grey80"
genus_colours_douglas["Unclassified"] <- "grey50"


# ============================================================
# 12. Total genus-assigned read counts
# ============================================================

sample_reads_douglas <- data.frame(
  Sample_original = sample_names(ps_genus_douglas),
  Total_Reads = as.numeric(sample_sums(ps_genus_douglas))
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

sample_reads_douglas <- sample_reads_douglas %>%
  mutate(
    Pit = pit_map[
      stringr::str_extract(
        Sample_original,
        "^SE\\d+"
      )
    ]
  )

# Use the same depth factor order as the abundance plot
sample_reads_douglas$Depth <- factor(
  sample_reads_douglas$Depth,
  levels = depth_order_douglas
)

# ============================================================
# 13. Genus Relative Abundance Bar Plot (horizontal)
# ============================================================

p_mammal_genus_RA_douglas <- ggplot(
  df_genus_RA_douglas,
  aes(
    x = Depth,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  geom_text(
    data = sample_reads_douglas,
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
  
  facet_wrap(
    ~ Pit,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_fill_manual(
    values = genus_colours_douglas,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Douglas Cave",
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
print(p_mammal_genus_RA_douglas)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_douglas.png",
  p_mammal_genus_RA_douglas,
  width = 16,
  height = 8,
  dpi = 300
)
