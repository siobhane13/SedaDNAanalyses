library(readxl)
library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Alexandra")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Blanche")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Cathedral")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Douglas")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Grant")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/VFC")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Smoke")

setwd("~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/Titans")
# ============================================================
# 1. Import BIOM
# ============================================================

otu_raw_alex <- import_biom(
  "Alex-Comparison-Taxonomy.biom"
)

otu_raw_blanche <- import_biom("Blanche-Comparison-Taxonomy.biom")

otu_raw_cathedral <- import_biom("Cathedral-Comparison-Taxonomy.biom")

otu_raw_douglas <- import_biom("Douglas-Comparison-Taxonomy.biom")

otu_raw_grant <- import_biom("Grant-Comparison-Taxonomy.biom")

otu_raw_VFC <- import_biom(
  "VFC-Comparison-Taxonomy.biom"
)

otu_raw_smoke <- import_biom("Smoke-Comparison-Taxonomy.biom")

otu_raw_titans <- import_biom("Titans-Comparison-Taxonomy.biom")

# ============================================================
# 2. Clean sample names
# ============================================================

sample_names(otu_raw_titans) <- sub(
  "^dedup_",
  "",
  sample_names(otu_raw_titans)
)

sample_names(otu_raw_titans) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(otu_raw_titans)
)

sample_names(otu_raw_titans) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(otu_raw_titans)
)

sample_names(otu_raw_titans) <- trimws(
  sample_names(otu_raw_titans)
)

# ============================================================
# 3. Fix MEGAN taxonomy
# ============================================================

tax_df_titans <- as.data.frame(
  tax_table(otu_raw_titans)
)

taxa_ids_titans <- taxa_names(
  otu_raw_titans
)

extract_rank <- function(prefix, df){
  
  apply(df, 1, function(x){
    
    val <- x[
      grep(
        paste0("^", prefix),
        x
      )
    ]
    
    if(length(val) == 0){
      NA
    } else {
      val[1]
    }
    
  })
  
}

tax_fixed_titans <- data.frame(
  Domain  = extract_rank("d__", tax_df_titans),
  Kingdom = extract_rank("k__", tax_df_titans),
  Phylum  = extract_rank("p__", tax_df_titans),
  Class   = extract_rank("c__", tax_df_titans),
  Order   = extract_rank("o__", tax_df_titans),
  Family  = extract_rank("f__", tax_df_titans),
  Genus   = extract_rank("g__", tax_df_titans),
  Species = extract_rank("s__", tax_df_titans)
)

tax_fixed_titans[] <- lapply(
  tax_fixed_titans,
  function(x) gsub(
    "^[a-z]__",
    "",
    x
  )
)

rownames(tax_fixed_titans) <- taxa_ids_titans

tax_table(otu_raw_titans) <- tax_table(
  as.matrix(tax_fixed_titans)
)

# ============================================================
# 4. Remove empty taxa and samples
# ============================================================

otu_raw_titans <- prune_taxa(
  taxa_sums(otu_raw_titans) > 0,
  otu_raw_titans
)

otu_raw_titans <- prune_samples(
  sample_sums(otu_raw_titans) > 0,
  otu_raw_titans
)

# ============================================================
# 5. Agglomerate to genus
# ============================================================

ps_genus_titans <- tax_glom(
  otu_raw_titans,
  taxrank = "Genus",
  NArm = FALSE
)

# Remove unassigned families

genus_names <- as.character(
  tax_table(ps_genus_titans)[, "Genus"]
)

valid_genus <- !is.na(genus_names) &
  genus_names != "" &
  genus_names != "NA"

ps_genus_titans <- prune_taxa(
  valid_genus,
  ps_genus_titans
)

# ============================================================
# 6. Convert to long-format table
# ============================================================

genus_df <- psmelt(
  ps_genus_titans
) %>%
  group_by(
    Sample,
    Genus
  ) %>%
  summarise(
    Reads = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(
    Sample,
    desc(Reads)
  )

############################################################
# 7a. Calculate proportion of total mammal reads
############################################################

sample_totals <- genus_df %>%
  group_by(Sample) %>%
  summarise(
    Total_Mammal_Reads = sum(Reads),
    .groups = "drop"
  )

genus_all <- genus_df %>%
  left_join(sample_totals, by = "Sample") %>%
  mutate(
    Proportion = Reads / Total_Mammal_Reads,
    Percent = Proportion * 100
  ) %>%
  arrange(
    Sample,
    desc(Reads)
  )

############################################################
# 8a. Export all genera
############################################################

write.csv(
  genus_all,
  "titans_Genus_All_Reads_Proportions.csv",
  row.names = FALSE
)
# ============================================================
# 7b. Identify TOP 10 families across all samples
# ============================================================

top_n <- 12

top_genus <- genus_df %>%
  group_by(Genus) %>%
  summarise(
    Total_Reads = sum(Reads),
    .groups = "drop"
  ) %>%
  arrange(desc(Total_Reads)) %>%
  slice_head(n = top_n) %>%
  pull(Genus)

# ============================================================
# 8b. Keep only TOP 10 families and ensure every sample
#    contains all 10 families
# ============================================================

genus_top12 <- genus_df %>%
  filter(Genus %in% top_genus) %>%
  tidyr::complete(
    Sample,
    Genus = top_genus,
    fill = list(Reads = 0)
  )

# ============================================================
# 8b. Calculate proportion of total mammal reads
# ============================================================

sample_totals <- genus_df %>%
  group_by(Sample) %>%
  summarise(
    Total_Mammal_Reads = sum(Reads),
    .groups = "drop"
  )

genus_top12 <- genus_top12 %>%
  left_join(sample_totals, by = "Sample") %>%
  mutate(
    Proportion = Reads / Total_Mammal_Reads,
    Percent = Proportion * 100
  )

# ============================================================
# 9. Order families by overall abundance
# ============================================================

genus_order <- genus_df %>%
  group_by(Genus) %>%
  summarise(
    Total_Reads = sum(Reads),
    .groups = "drop"
  ) %>%
  filter(Genus %in% top_genus) %>%
  arrange(desc(Total_Reads)) %>%
  pull(Genus)

genus_top12$Genus <- factor(
  genus_top12$Genus,
  levels = genus_order
)

write.csv(
  genus_top12,
  "VFC_Genus_Top12_Reads_Proportions.csv",
  row.names = FALSE
)

#### Most common across all caves
sample_data(otu_raw_alex) <- sample_data(
  data.frame(
    CAVE = rep("Alexandra", nsamples(otu_raw_alex)),
    row.names = sample_names(otu_raw_alex)
  )
)

sample_data(otu_raw_blanche) <- sample_data(
  data.frame(
    CAVE = rep("Blanche", nsamples(otu_raw_blanche)),
    row.names = sample_names(otu_raw_blanche)
  )
)

sample_data(otu_raw_cathedral) <- sample_data(
  data.frame(
    CAVE = rep("Cathedral", nsamples(otu_raw_cathedral)),
    row.names = sample_names(otu_raw_cathedral)
  )
)

sample_data(otu_raw_douglas) <- sample_data(
  data.frame(
    CAVE = rep("Douglas", nsamples(otu_raw_douglas)),
    row.names = sample_names(otu_raw_douglas)
  )
)

sample_data(otu_raw_grant) <- sample_data(
  data.frame(
    CAVE = rep("Grant", nsamples(otu_raw_grant)),
    row.names = sample_names(otu_raw_grant)
  )
)

sample_data(otu_raw_VFC) <- sample_data(
  data.frame(
    CAVE = rep("VFC", nsamples(otu_raw_VFC)),
    row.names = sample_names(otu_raw_VFC)
  )
)

sample_data(otu_raw_smoke) <- sample_data(
  data.frame(
    CAVE = rep("Smoke", nsamples(otu_raw_smoke)),
    row.names = sample_names(otu_raw_smoke)
  )
)

sample_data(otu_raw_titans) <- sample_data(
  data.frame(
    CAVE = rep("Titans", nsamples(otu_raw_titans)),
    row.names = sample_names(otu_raw_titans)
  )
)

# Combine all caves
ps_all <- merge_phyloseq(
  otu_raw_alex,
  otu_raw_blanche,
  otu_raw_cathedral,
  otu_raw_douglas,
  otu_raw_grant,
  otu_raw_VFC,
  otu_raw_smoke,
  otu_raw_titans
)

# ============================================================
# 2. Clean sample names
# ============================================================

sample_names(ps_all) <- sub(
  "^dedup_",
  "",
  sample_names(ps_all)
)

sample_names(ps_all) <- sub(
  "\\.aus_mammal_0$",
  "",
  sample_names(ps_all)
)

sample_names(ps_all) <- sub(
  "\\.unmapped.*",
  "",
  sample_names(ps_all)
)

sample_names(ps_all) <- trimws(
  sample_names(ps_all)
)

# ============================================================
# 3. Fix MEGAN taxonomy
# ============================================================

tax_df_ps_all <- as.data.frame(
  tax_table(ps_all)
)

taxa_ids_ps_all <- taxa_names(
  ps_all
)

extract_rank <- function(prefix, df){
  
  apply(df, 1, function(x){
    
    val <- x[
      grep(
        paste0("^", prefix),
        x
      )
    ]
    
    if(length(val) == 0){
      NA
    } else {
      val[1]
    }
    
  })
  
}

tax_fixed_ps_all <- data.frame(
  Domain  = extract_rank("d__", tax_df_ps_all),
  Kingdom = extract_rank("k__", tax_df_ps_all),
  Phylum  = extract_rank("p__", tax_df_ps_all),
  Class   = extract_rank("c__", tax_df_ps_all),
  Order   = extract_rank("o__", tax_df_ps_all),
  Family  = extract_rank("f__", tax_df_ps_all),
  Genus   = extract_rank("g__", tax_df_ps_all),
  Species = extract_rank("s__", tax_df_ps_all)
)

tax_fixed_ps_all[] <- lapply(
  tax_fixed_ps_all,
  function(x) gsub(
    "^[a-z]__",
    "",
    x
  )
)

rownames(tax_fixed_ps_all) <- taxa_ids_ps_all

tax_table(ps_all) <- tax_table(
  as.matrix(tax_fixed_ps_all)
)

ps_all <- prune_taxa(
  taxa_sums(ps_all) > 0,
  ps_all
)

ps_genus_all <- tax_glom(
  ps_all,
  taxrank = "Genus",
  NArm = FALSE
)

genus_names <- as.character(
  tax_table(ps_genus_all)[, "Genus"]
)

valid_genus <- !is.na(genus_names) &
  genus_names != "" &
  genus_names != "NA"

ps_genus_all <- prune_taxa(
  valid_genus,
  ps_genus_all
)

genus_totals <- psmelt(ps_genus_all) %>%
  group_by(Genus) %>%
  summarise(
    Total_Reads = sum(Abundance),
    .groups = "drop"
  ) %>%
  arrange(desc(Total_Reads))

top10_genus <- genus_totals %>%
  slice_head(n = 10)

top10_genus
