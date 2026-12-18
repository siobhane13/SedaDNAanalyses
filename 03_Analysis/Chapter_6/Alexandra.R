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

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Alexandra")

# ============================================================
# 2. Import BIOM
# ============================================================

otu_raw_alex <- import_biom(
  "Alex-Comparison-Taxonomy.biom"
)


# ============================================================
# 3. Clean sample names
# ============================================================

# Remove "dedup_" from the beginning
sample_names(otu_raw_alex) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_alex)
)

# Remove ".aus_mammal_0" from the end
sample_names(otu_raw_alex) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_alex)
)

# Remove anything after ".unmapped", if present
sample_names(otu_raw_alex) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_alex)
)

# Remove leading/trailing spaces
sample_names(otu_raw_alex) <- trimws(
  sample_names(otu_raw_alex)
)


# Check cleaned sample names
sample_names(otu_raw_alex)

# -----------------------------
# 4. Fix taxonomy headers (MEGAN format) - Alexandra
# -----------------------------

tax_df_alex <- as.data.frame(tax_table(otu_raw_alex))
taxa_ids_alex <- taxa_names(otu_raw_alex)

extract_rank <- function(prefix, df){
  apply(df, 1, function(x){
    val <- x[grep(paste0("^", prefix), x)]
    if(length(val) == 0) NA else val[1]
  })
}

tax_fixed_alex <- data.frame(
  Domain  = extract_rank("d__", tax_df_alex),
  Kingdom = extract_rank("k__", tax_df_alex),
  Phylum  = extract_rank("p__", tax_df_alex),
  Class   = extract_rank("c__", tax_df_alex),
  Order   = extract_rank("o__", tax_df_alex),
  Family  = extract_rank("f__", tax_df_alex),
  Genus   = extract_rank("g__", tax_df_alex),
  Species = extract_rank("s__", tax_df_alex)
)

tax_fixed_alex[] <- lapply(
  tax_fixed_alex,
  function(x) gsub("^[a-z]__", "", x)
)

rownames(tax_fixed_alex) <- taxa_ids_alex

tax_table(otu_raw_alex) <- tax_table(
  as.matrix(tax_fixed_alex)
)

# ============================================================
# 5. Remove taxa with zero reads
# ============================================================

otu_raw_alex <- prune_taxa(
  taxa_sums(otu_raw_alex) > 0,
  otu_raw_alex
)


# Remove samples with zero reads
otu_raw_alex <- prune_samples(
  sample_sums(otu_raw_alex) > 0,
  otu_raw_alex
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
  nsamples(otu_raw_alex),
  "\n"
)

cat(
  "Taxa:",
  ntaxa(otu_raw_alex),
  "\n"
)


# ============================================================
# 7. Agglomerate to Genus and filter unassigned reads
# ============================================================

ps_genus_alex <- tax_glom(
  otu_raw_alex,
  taxrank = "Genus",
  NArm = FALSE
)

# Identify taxa with a valid genus assignment
genus_names_alex <- as.character(
  tax_table(ps_genus_alex)[, "Genus"]
)

valid_genus_alex <- !is.na(genus_names_alex) &
  trimws(genus_names_alex) != "" &
  trimws(genus_names_alex) != "NA"

# Remove taxa that cannot contribute to genus-level analysis
ps_genus_alex <- prune_taxa(
  valid_genus_alex,
  ps_genus_alex
)

# Remove samples with zero reads remaining
ps_genus_alex <- prune_samples(
  sample_sums(ps_genus_alex) > 0,
  ps_genus_alex
)

# Remove any taxa that now have zero reads
ps_genus_alex <- prune_taxa(
  taxa_sums(ps_genus_alex) > 0,
  ps_genus_alex
)

# Check filtered dataset
cat(
  "Samples remaining:",
  nsamples(ps_genus_alex), "\n"
)

cat(
  "Genera remaining:",
  ntaxa(ps_genus_alex), "\n"
)

cat(
  "Total genus-assigned reads:",
  sum(sample_sums(ps_genus_alex)), "\n"
)

# Check retained read counts for each sample
data.frame(
  Sample = sample_names(ps_genus_alex),
  Genus_Assigned_Reads = as.numeric(
    sample_sums(ps_genus_alex)
  )
)

# ============================================================
# 8. Identify TOP 10 GENERA using RAW READ COUNTS
# ============================================================

top_n_alex <- 10

genus_totals_alex <- taxa_sums(ps_genus_alex)

top_genera_alex <- names(
  sort(genus_totals_alex, decreasing = TRUE)
)[
  seq_len(min(top_n_alex, length(genus_totals_alex)))
]


# ============================================================
# 9. Convert to dataframe and group remaining genera as Other
# ============================================================

df_genus_raw_alex <- psmelt(ps_genus_alex)

df_genus_raw_alex <- df_genus_raw_alex %>%
  mutate(
    Genus_plot = ifelse(
      as.character(OTU) %in% top_genera_alex,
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
df_genus_RA_alex <- df_genus_raw_alex %>%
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
  "SE0001" = 545, "SE0002" = 535, "SE0003" = 520,
  "SE0004" = 510, "SE0005" = 495, "SE0006" = 490,
  "SE0007" = 485, "SE0008" = 475, "SE0009" = 470,
  "SE0010" = 465,    "SE0011" = 460,  "SE0012" = 455,
  "SE0013" = 425, "SE0014" = 385, "SE0015" = 280,
  "SE0016" = 275, "SE0017" = 260, "SE0018" = 250,
  "SE0019" = 245,    "SE0020" = 235,    "SE0021" = 230,
  "SE0022" = 225,    "SE0023" = 212,  "SE0024" = 206,
  "SE0025" = 190, "SE0026" = 185, "SE0027" = 180,
  "SE0028" = 170, "SE0029" = 160, "SE0030" = 140,
  "SE0031" = 75,    "SE0032" = 65,    "SE0033" = 64,
  "SE0034" = 59,    "SE0035" = 55,  "SE0036" = 45,
  "SE0037" = 40, "SE0038" = 35, "SE0039" = 25,
  "SE0040" = 15
)

# Get original sample names and numeric SE numbers
df_genus_RA_alex <- df_genus_RA_alex %>%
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
sample_order_table_alex <- df_genus_RA_alex %>%
  distinct(Sample_original, SE_number, Depth) %>%
  arrange(SE_number, Sample_original)

# Set factor levels so the plot preserves that order
depth_order_alex <- unique(sample_order_table_alex$Depth)

df_genus_RA_alex$Depth <- factor(
  df_genus_RA_alex$Depth,
  levels = depth_order_alex
)


# ============================================================
# 11. Order genera and create matching colours
# ============================================================

genus_order_alex <- df_genus_RA_alex %>%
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
genus_levels_alex <- c(
  genus_order_alex,
  intersect(c("Other", "Unclassified"),
            unique(df_genus_RA_alex$Genus_plot))
)

df_genus_RA_alex$Genus_plot <- factor(
  df_genus_RA_alex$Genus_plot,
  levels = unique(genus_levels_alex)
)

# Distinct colours for the genera
palette_alex <- c(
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
genus_colours_alex <- setNames(
  rep(palette_alex, length.out = length(genus_order_alex)),
  genus_order_alex
)

genus_colours_alex["Other"] <- "grey80"
genus_colours_alex["Unclassified"] <- "grey50"


# ============================================================
# 12. Total genus-assigned read counts
# ============================================================

sample_reads_alex <- data.frame(
  Sample_original = sample_names(ps_genus_alex),
  Total_Reads = as.numeric(sample_sums(ps_genus_alex))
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
sample_reads_alex$Depth <- factor(
  sample_reads_alex$Depth,
  levels = depth_order_alex
)
# ============================================================
# 13. Genus Relative Abundance Bar Plot (horizontal)
# ============================================================

p_mammal_genus_RA_alex <- ggplot(
  df_genus_RA_alex,
  aes(
    x = Depth,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.9) +
  
  # Total raw read count for each sample
  geom_text(
    data = sample_reads_alex,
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
    values = genus_colours_alex,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, 120),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Mammal Community Relative Abundance Through Time, Alexandra Cave",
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
print(p_mammal_genus_RA_alex)


# ============================================================
# 14. Save plot
# ============================================================

ggsave(
  "Mammal_Top10_Genera_RA_alex.png",
  p_mammal_genus_RA_alex,
  width = 16,
  height = 8,
  dpi = 300
)
