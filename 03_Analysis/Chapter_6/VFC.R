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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/VFC")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_vfc <- import_biom(
  "VFC-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_vfc) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_vfc)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_vfc) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_vfc)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_vfc) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_vfc)
)

# Remove leading/trailing spaces
sample_names(otu_raw_vfc) <- trimws(
  sample_names(otu_raw_vfc)
)


# Check cleaned sample names
sample_names(otu_raw_vfc)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format)
# -----------------------------

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format) - VFC
# -----------------------------

tax_df_vfc <- as.data.frame(tax_table(otu_raw_vfc))
taxa_ids_vfc <- taxa_names(otu_raw_vfc)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_vfc <- data.frame(
  Domain  = extract_rank("d__", tax_df_vfc),
  Kingdom = extract_rank("k__", tax_df_vfc),
  Phylum  = extract_rank("p__", tax_df_vfc),
  Class   = extract_rank("c__", tax_df_vfc),
  Order   = extract_rank("o__", tax_df_vfc),
  Family  = extract_rank("f__", tax_df_vfc),
  Genus   = extract_rank("g__", tax_df_vfc),
  Species = extract_rank("s__", tax_df_vfc)
)

tax_fixed_vfc[] <- lapply(
  tax_fixed_vfc,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_vfc) <- taxa_ids_vfc

tax_table(otu_raw_vfc) <- tax_table(
  as.matrix(tax_fixed_vfc)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_vfc <- prune_taxa(
  taxa_sums(otu_raw_vfc) > 0,
  otu_raw_vfc
)


# Remove samples with zero reads
otu_raw_vfc <- prune_samples(
  sample_sums(otu_raw_vfc) > 0,
  otu_raw_vfc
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
  nsamples(otu_raw_vfc),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_vfc),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_vfc <- tax_glom(
  otu_raw_vfc,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_vfc <- as.character(
  tax_table(ps_genus_vfc)[, "Genus"]
)

valid_genus_vfc <- !is.na(genus_names_vfc) &
  trimws(genus_names_vfc) != "" &
  trimws(genus_names_vfc) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_vfc <- prune_taxa(
  valid_genus_vfc,
  ps_genus_vfc
)

# Remove samples with zero reads remaining
ps_genus_vfc <- prune_samples(
  sample_sums(ps_genus_vfc) > 0,
  ps_genus_vfc
)

# Remove any taxa that now have zero reads
ps_genus_vfc <- prune_taxa(
  taxa_sums(ps_genus_vfc) > 0,
  ps_genus_vfc
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_vfc), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_vfc), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_vfc)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_vfc),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_vfc)
  )
)

# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_vfc <- 10

genus_totals_vfc <- taxa_sums(ps_genus_vfc)

top_genera_vfc <- names(
  sort(genus_totals_vfc, decreasing = TRUE)
)[
  seq_len(min(top_n_vfc, length(genus_totals_vfc)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_vfc <- psmelt(ps_genus_vfc)

df_genus_raw_vfc <- df_genus_raw_vfc %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_vfc,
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
df_genus_RA_vfc <- df_genus_raw_vfc %>%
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

############################################################
# 10. Define pit and depth labels
############################################################

depth_map <- c(
  "SE0041" = 10,
  "SE0042" = 30,
  "SE0043" = 250,
  "SE0044" = 220,
  "SE0045" = 163.5,
  "SE0046" = 70
)

pit_map <- c(
  "SE0041" = "Pit 1",
  "SE0042" = "Pit 1",
  "SE0043" = "Pit 2",
  "SE0044" = "Pit 2",
  "SE0045" = "Pit 2",
  "SE0046" = "Pit 2"
)

df_genus_RA_vfc <- df_genus_RA_vfc %>%
  mutate(
    Sample_original = as.character(Sample),
    
    Sample_ID = stringr::str_extract(
      Sample_original,
      "^SE\\d+"
    ),
    
    SE_number = as.numeric(
      stringr::str_extract(
        Sample_original,
        "(?<=^SE)\\d+"
      )
    ),
    
    Depth_cm = unname(
      depth_map[Sample_ID]
    ),
    
    Pit = unname(
      pit_map[Sample_ID]
    )
  )

sample_order_table_vfc <- df_genus_RA_vfc %>%
  distinct(
    Sample_original,
    Sample_ID,
    SE_number,
    Depth_cm,
    Pit
  ) %>%
  arrange(
    Pit,
    desc(Depth_cm)
  )

############################################################
# Create depth factor within pits
############################################################

pit1_levels <- c(
  "30",
  "10"
)

pit2_levels <- c(
  "250",
  "220",
  "163.5",
  "70"
)

df_genus_RA_vfc <- df_genus_RA_vfc %>%
  mutate(
    Depth_label = as.character(Depth_cm)
  )

df_genus_RA_vfc$Depth_label <- factor(
  df_genus_RA_vfc$Depth_label,
  levels = unique(
    c(pit2_levels, pit1_levels)
  )
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_vfc <- df_genus_RA_vfc %>%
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
genus_levels_vfc <- c(
  genus_order_vfc,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_vfc$Genus_plot))
)

df_genus_RA_vfc$Genus_plot <- factor(
  df_genus_RA_vfc$Genus_plot,
  levels = unique(genus_levels_vfc)
)

# Distinct colours for the genera
palette_vfc <- c(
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
genus_colours_vfc <- setNames(
  rep(palette_vfc, length.out = length(genus_order_vfc)),
  genus_order_vfc
)

genus_colours_vfc["Other"] <- "grey80"
genus_colours_vfc["Unclassified"] <- "grey50"


############################################################
# 12. Total raw read counts
############################################################

sample_reads_vfc <- data.frame(
  Sample_original = sample_names(otu_raw_vfc),
  Total_Reads = as.numeric(
    sample_sums(otu_raw_vfc)
  )
) %>%
  mutate(
    Sample_ID = stringr::str_extract(
      Sample_original,
      "^SE\\d+"
    ),
    
    Depth_cm = unname(
      depth_map[Sample_ID]
    ),
    
    Pit = unname(
      pit_map[Sample_ID]
    ),
    
    Depth_label = as.character(
      Depth_cm
    )
  )

sample_reads_vfc$Depth_label <- factor(
  sample_reads_vfc$Depth_label,
  levels = levels(
    df_genus_RA_vfc$Depth_label
  )
)

# ============================================================
# 13. Genus Relative Abundance Bar Plot
# ============================================================

p_mammal_genus_RA_vfc <- ggplot(
  df_genus_RA_vfc,
  aes(
    x = Depth_label,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_vfc,
    aes(
      x = Depth_label,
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
    values = genus_colours_vfc,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
      title = "Mammal Community Relative Abundance Through Time, VFC",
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

print(p_mammal_genus_RA_vfc)

# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_vfc.png",
  p_mammal_genus_RA_vfc,
  width = 16,
  height = 8,
  dpi = 300
)
