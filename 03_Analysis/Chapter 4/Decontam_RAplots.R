library(phyloseq)
library(readxl)
library(readr)
library(dplyr)
library(ggplot2)
library(vegan)
library(decontam)
library(microbiome)
library(scales)
library(patchwork)
library(tibble)
library(ggrepel)
library(viridis)

setwd("~/Library/CloudStorage/Box-Box/Data/Method_comparison")

set.seed(123)

# -----------------------------
# 1. Import BIOM and clean sample names
# -----------------------------

otu_raw <- import_biom("AllComparison-Taxonomy.biom")

sample_names(otu_raw) <- sub("\\.unmapped.*", "", sample_names(otu_raw))
sample_names(otu_raw) <- trimws(sample_names(otu_raw))

# -----------------------------
# 2. Fix taxonomy headers (MEGAN format)
# -----------------------------

tax_df <- as.data.frame(tax_table(otu_raw))
taxa_ids <- taxa_names(otu_raw)

extract_rank <- function(prefix, df){
  apply(df,1,function(x){
    val <- x[grep(paste0("^",prefix),x)]
    if(length(val)==0) NA else val[1]
  })
}

tax_fixed <- data.frame(
  Domain  = extract_rank("d__",tax_df),
  Kingdom = extract_rank("k__",tax_df),
  Phylum  = extract_rank("p__",tax_df),
  Class   = extract_rank("c__",tax_df),
  Order   = extract_rank("o__",tax_df),
  Family  = extract_rank("f__",tax_df),
  Genus   = extract_rank("g__",tax_df),
  Species = extract_rank("s__",tax_df)
)

tax_fixed[] <- lapply(tax_fixed,function(x) gsub("^[a-z]__","",x))

rownames(tax_fixed) <- taxa_ids
tax_table(otu_raw) <- tax_table(as.matrix(tax_fixed))

# -----------------------------
# 3. Import Book2 metadata (for prevalence / decontam)
# -----------------------------

metadata2 <- read_xlsx("Book2.xlsx")

metadata2_df <- as.data.frame(metadata2)

rownames(metadata2_df) <- metadata2_df$Sam_Lib
metadata2_df$Sam_Lib <- NULL

sampledata2 <- sample_data(metadata2_df)

otu_raw <- merge_phyloseq(otu_raw,sampledata2)

# -----------------------------
# 4. Library size plot
# -----------------------------

df <- as.data.frame(sample_data(otu_raw))
df$LibrarySize <- sample_sums(otu_raw)
df <- df[order(df$LibrarySize),]
df$Index <- seq(nrow(df))

ggplot(df,aes(Index,LibrarySize,color=Sample_or_Control))+
  geom_point()

# -----------------------------
# 5. Convert to relative abundance for decontam
# -----------------------------

data_RA <- transform_sample_counts(
  otu_raw,
  function(x)(x/sum(x)*100)
)

mat <- as(otu_table(data_RA),"matrix")
mat[!is.finite(mat)] <- 0

otu_table(data_RA) <- otu_table(mat,taxa_are_rows=taxa_are_rows(data_RA))

# -----------------------------
# 6. Run decontam (prevalence)
# -----------------------------

sample_data(data_RA)$is.neg <-
  sample_data(data_RA)$Sample_or_Control=="Control"

contamdf.prev05 <- isContaminant(
  data_RA,
  method="prevalence",
  neg="is.neg",
  threshold=0.5
)

write.table(
  contamdf.prev05,
  "contam_Pilot_05.txt",
  sep="\t",
  quote=FALSE
)

# -----------------------------
# 7. Prevalence comparison (samples vs controls)
# -----------------------------

data_samples <- prune_samples(
  sample_data(data_RA)$Sample_or_Control=="Sample",
  data_RA
)

data_controls <- prune_samples(
  sample_data(data_RA)$Sample_or_Control=="Control",
  data_RA
)

df.prev <- data.frame(
  RA.samples = taxa_sums(data_samples),
  RA.control = taxa_sums(data_controls),
  contaminant = contamdf.prev05$contaminant
)

ggplot(df.prev,
       aes(RA.control,RA.samples,color=contaminant))+
  geom_point()+
  xlab("Prevalence (Controls)")+
  ylab("Prevalence (Samples)")

ggplot(contamdf.prev05,aes(p))+
  geom_histogram(binwidth=0.01)+
  labs(x="Decontam score")

# -----------------------------
# 8. Import Book1 metadata (full sample information)
# -----------------------------

metadata1 <- read_xlsx("Book1.xlsx")

metadata1$Sam_Lib <- sub("\\.unmapped.*","",metadata1$Sam_Lib)
# Rename ACAD to BEMC
metadata1$Method <- as.character(metadata1$Method)
metadata1$Method[metadata1$Method == "ACAD"] <- "BEMC"

metadata1_df <- as.data.frame(metadata1)

rownames(metadata1_df) <- metadata1_df$Sam_Lib
metadata1_df$Sam_Lib <- NULL

sampledata1 <- sample_data(metadata1_df)

sample_names(otu_raw) <- trimws(sample_names(otu_raw))
rownames(sampledata1) <- trimws(rownames(sampledata1))



data_metadata <- merge_phyloseq(otu_raw,sampledata1)

# -----------------------------
# 9. Remove taxa present in EBCs
# -----------------------------

EBCs <- import_biom("EBC_Comparison-Taxonomy.biom")

sample_names(EBCs) <- sub("\\.unmapped.*","",sample_names(EBCs))

EBC_df <- as.data.frame(tax_table(EBCs))
EBC_ids <- taxa_names(EBCs)

extract_rank <- function(prefix, df){
  apply(df,1,function(x){
    val <- x[grep(paste0("^",prefix),x)]
    if(length(val)==0) NA else val[1]
  })
}

EBC_fixed <- data.frame(
  Domain  = extract_rank("d__",EBC_df),
  Kingdom = extract_rank("k__",EBC_df),
  Phylum  = extract_rank("p__",EBC_df),
  Class   = extract_rank("c__",EBC_df),
  Order   = extract_rank("o__",EBC_df),
  Family  = extract_rank("f__",EBC_df),
  Genus   = extract_rank("g__",EBC_df),
  Species = extract_rank("s__",EBC_df)
)

EBC_fixed[] <- lapply(EBC_fixed,function(x) gsub("^[a-z]__","",x))

rownames(EBC_fixed) <- EBC_ids
tax_table(EBCs) <- tax_table(as.matrix(EBC_fixed))

metadata_combined <- merge(metadata1, metadata2, by = "Sam_Lib", all = TRUE)
rownames(metadata_combined) <- metadata_combined$Sam_Lib
metadata_combined <- metadata_combined[sample_names(EBCs), ]
sample_data(EBCs) <- sample_data(metadata_combined)

#

if(!taxa_are_rows(EBCs)) EBCs <- t(EBCs)

ebc_taxa <- taxa_names(EBCs)

data_noEBC <- prune_taxa(
  !(taxa_names(data_metadata) %in% ebc_taxa),
  data_metadata
)

# -----------------------------
# 10. Remove taxa flagged as contaminants
# -----------------------------

decontam <- read_tsv("contam_Pilot_05.txt",show_col_types=FALSE)

colnames(decontam)[1] <- "TaxaID"

decontam$contaminant <- as.logical(decontam$contaminant)

contam_ids <- decontam %>%
  filter(contaminant) %>%
  pull(TaxaID)

data_clean <- prune_taxa(
  !(taxa_names(data_noEBC) %in% contam_ids),
  data_noEBC
)

# -----------------------------
# 11. Remove zero taxa/samples
# -----------------------------

data_clean <- prune_taxa(taxa_sums(data_clean)>0,data_clean)
data_clean <- prune_samples(sample_sums(data_clean)>0,data_clean)

cat(
  "Before:",
  nsamples(data_metadata),
  "samples",
  ntaxa(data_metadata),
  "taxa\n"
)

cat(
  "After:",
  nsamples(data_clean),
  "samples",
  ntaxa(data_clean),
  "taxa\n"
)

# -----------------------------
# 12. Rarefaction curves
# -----------------------------

mat <- as(otu_table(data_clean),"matrix")

if(taxa_are_rows(data_clean)){
  mat <- t(mat)
}

depths <- unique(
  pmin(rowSums(mat),
       round(seq(1,max(rowSums(mat)),length.out=50)))
)

df_list <- lapply(depths,function(d){
  
  rd <- rarefy(mat,sample=d,se=FALSE)
  
  data.frame(
    Sample=rownames(mat),
    Depth=d,
    Richness=as.numeric(rd)
  )
})

df <- bind_rows(df_list)

ggplot(df,aes(Depth,Richness,color=Sample))+
  geom_line(alpha=0.7)+
  theme_minimal()

# -----------------------------
# 13. Sample retention vs depth
# -----------------------------

sample_depths <- rowSums(mat)

depths <- seq(1000,max(sample_depths),by=1000)

samples_retained <- sapply(
  depths,
  function(d) sum(sample_depths>=d)
)

retention_df <- data.frame(
  Depth=depths,
  SamplesRetained=samples_retained
)

candidate_depths <- c(1000, 10000, 25000, 50000, 75000, 100000, 250000, 1000000)
candidate_retention <- sapply(candidate_depths, function(d) sum(sample_depths >= d))
candidate_df <- data.frame(Depth = candidate_depths, SamplesRetained = candidate_retention)

ggplot(retention_df, aes(x = Depth, y = SamplesRetained)) +
  geom_line(color = "steelblue") +
  geom_point(color = "steelblue") +
  geom_point(data = candidate_df, aes(x = Depth, y = SamplesRetained), color = "red", size = 3) +
  geom_text(data = candidate_df, aes(x = Depth, y = SamplesRetained, label = SamplesRetained),
            color = "red", vjust = -1, size = 4) +
  scale_x_log10(breaks = candidate_depths, labels = scales::comma_format()) +
  labs(title = "Sample Retention vs Rarefaction Depth",
       x = "Rarefaction Depth (reads, log scale)",
       y = "Number of Samples Retained") +
  theme_minimal()

# -----------------------------
# 14. Rarefy dataset
# -----------------------------

#target <- median(sample_sums(data_clean))
target <- 100000

data_clean_rare <- rarefy_even_depth(
  data_clean,
  sample.size=target,
  replace=FALSE,
  trimOTUs=TRUE,
  verbose=TRUE
)

summary(sample_sums(data_clean_rare))
#





#### Taxa Bar Plots ####

# ============================================
# 1. Convert raw counts to relative abundance (%)
# ============================================
ps.raw <- data_clean_rare

sample_data(ps.raw)$Method <- as.character(
  sample_data(ps.raw)$Method
)

sample_data(ps.raw)$Method[
  sample_data(ps.raw)$Method == "ACAD"
] <- "BEMC"

ps_combined <- merge_phyloseq(ps.raw, EBCs)
ps_combined <- subset_samples(ps_combined, !Dilution | is.na(Dilution))


#ps.RA <- transform_sample_counts(ps.raw, function(OTU) (OTU / sum(OTU) * 100))
ps.RA <- transform_sample_counts(ps_combined, function(OTU) (OTU / sum(OTU) * 100))

# ============================================
# 2. Agglomerate to Family level
# ============================================
#ps.family.raw <- tax_glom(ps.raw, taxrank = "Family")
ps.family.RA  <- tax_glom(ps.RA,  taxrank = "Family")

ps.family.raw <- tax_glom(ps_combined, taxrank = "Family")

# ============================================
# 3. Function to get top N families
# ============================================
get_top_families <- function(ps_object, top_n = 40, include_non_specific = c("Bacteria", "Archaea")) {
  
  tax_sums_vec <- taxa_sums(ps_object)
  
  top_taxa <- names(sort(tax_sums_vec, decreasing = TRUE)[1:top_n])
  
  top_families <- tax_table(ps_object)[top_taxa, "Family"] %>%
    as.character() %>%
    na.omit()
  
  families_to_keep <- unique(c(top_families, include_non_specific))
  
  keep_taxa <- rownames(tax_table(ps_object))[tax_table(ps_object)[, "Family"] %in% families_to_keep]
  
  return(keep_taxa)
}

# ============================================
# 4. Identify top 40 families (based on RAW counts)
# ============================================
keep_taxa_total <- get_top_families(ps.family.raw, top_n = 40)

ps.family.40.raw <- prune_taxa(keep_taxa_total, ps.family.raw)
ps.family.40.RA  <- prune_taxa(keep_taxa_total, ps.family.RA)

# ============================================
# 5. % reads captured by top 40 families
# ============================================
prop_top40 <- sample_sums(ps.family.40.raw) / sample_sums(ps.family.raw)

cat("Total Community - Top 40 Families:\n")
cat("Mean % reads:", mean(prop_top40), "\n")
cat("SD:", sd(prop_top40), "\n")

# ============================================
# 6. RAW READ COUNTS (for labels)
# ============================================
df_total_counts <- psmelt(ps.family.40.raw)

reads_per_sample <- df_total_counts %>%
  group_by(Sample, Sam, Method) %>%
  summarise(TotalReads = sum(Abundance, na.rm = TRUE), .groups = "drop")

# ============================================
# 7. Relative abundance dataframe for plotting
# ============================================
df_total_RA40 <- psmelt(ps.family.40.RA)

df_total_rel <- df_total_RA40 %>%
  group_by(Sample) %>%
  mutate(RelAbundance = Abundance / sum(Abundance, na.rm = TRUE)) %>%
  ungroup()

# ============================================
# 8. Factor ordering (group by Sam but label Sample)
# ============================================
df_total_rel <- df_total_rel %>%
  filter(Sample_or_Control != "Control") %>%
  mutate(
    Sam_num = as.numeric(gsub("[^0-9]", "", as.character(Sam))),
    Sample_num = as.numeric(sub("_.*", "", as.character(Sample))),
    Sample_Method = paste(Sample, Method, sep = "\n")
  ) %>%
  arrange(Sam_num, Sample_num) %>%
  mutate(
    Sam = factor(Sam, levels = unique(Sam)),
    Sample = factor(Sample, levels = unique(Sample)),
    Sample_Method = factor(
      Sample_Method,
      levels = unique(Sample_Method)
    )
  )

reads_per_sample <- reads_per_sample %>%
  filter(Sample != "NA") %>%
  mutate(
    Sam_num = as.numeric(gsub("[^0-9]", "", as.character(Sam))),
    Sample_num = as.numeric(sub("_.*", "", as.character(Sample))),
    Sample_Method = paste(Sample, Method, sep = "\n")
  ) %>%
  arrange(Sam_num, Sample_num) %>%
  mutate(
    Sam = factor(Sam, levels = levels(df_total_rel$Sam)),
    Sample = factor(Sample, levels = levels(df_total_rel$Sample)),
    Sample_Method = factor(
      Sample_Method,
      levels = levels(df_total_rel$Sample_Method)
    )
  )

# ============================================
# 9. Order families by abundance
# ============================================
fam_order <- df_total_rel %>%
  group_by(Family) %>%
  summarise(total = sum(RelAbundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Family)

palette_colors <- viridis(length(fam_order), option = "D")
names(palette_colors) <- fam_order

# ============================================
# 10. Plot
# ============================================
taxa_barplot_total <- ggplot(
  df_total_rel,
  aes(x = Sample_Method, y = RelAbundance, fill = Family)
) +
  geom_bar(stat = "identity") +
  geom_text(
    data = reads_per_sample,
    aes(
      x = Sample_Method,
      y = 1.02,
      label = TotalReads
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 3,
    fontface = "bold"
  ) +
  scale_fill_manual(values = palette_colors) +
  labs(
    title = "Total Community - Top 40 Families",
    x = "Sample / Method",
    y = "Relative Abundance"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  ) +
  facet_grid(~Sam, scales = "free_x", space = "free_x") +
  scale_y_continuous(
    labels = scales::percent_format(scale = 1)
  )

taxa_barplot_total

# ============================================================
#### Plot Top N Families ####
# ============================================================

plot_top_families <- function(
    ps_object,
    top_n,
    colour,
    plot_title = NULL
) {
  
  # ------------------------------------------------------------
  # Remove controls and samples with missing Sam
  # BEFORE selecting top taxa
  # ------------------------------------------------------------
  
  ps_object <- subset_samples(
    ps_object,
    Sample_or_Control != "Control" &
      !is.na(Sam) &
      Sam != "NA"
  )
  
  # ------------------------------------------------------------
  # Identify top taxa using raw counts
  # ------------------------------------------------------------
  
  tax_sums_vec <- taxa_sums(ps_object)
  
  top_taxa <- names(
    sort(
      tax_sums_vec,
      decreasing = TRUE
    )[1:top_n]
  )
  
  # ------------------------------------------------------------
  # Keep ONLY the top taxa
  # ------------------------------------------------------------
  
  ps_top_raw <- prune_taxa(
    top_taxa,
    ps_object
  )
  
  # ------------------------------------------------------------
  # % reads captured
  # ------------------------------------------------------------
  
  prop_reads <- sample_sums(ps_top_raw) /
    sample_sums(ps_object)
  
  mean_prop <- mean(
    prop_reads,
    na.rm = TRUE
  )
  
  sd_prop <- sd(
    prop_reads,
    na.rm = TRUE
  )
  
  cat("\n")
  cat("========================================\n")
  cat(
    ifelse(
      is.null(plot_title),
      paste0(
        "Top ",
        top_n,
        " Families"
      ),
      plot_title
    ),
    "\n"
  )
  cat("========================================\n")
  
  cat(
    "Mean % of reads captured: ",
    round(
      mean_prop * 100,
      2
    ),
    "%\n",
    sep = ""
  )
  
  cat(
    "SD:                    ",
    round(
      sd_prop * 100,
      2
    ),
    "%\n",
    sep = ""
  )
  
  cat("========================================\n\n")
  
  # ------------------------------------------------------------
  # % of total reads captured overall
  # ------------------------------------------------------------
  
  total_prop <- sum(
    sample_sums(ps_top_raw)
  ) /
    sum(
      sample_sums(ps_object)
    )
  
  cat(
    "Overall % of reads captured: ",
    round(
      total_prop * 100,
      2
    ),
    "%\n",
    sep = ""
  )
  
  # ------------------------------------------------------------
  # RAW counts for labels
  # ------------------------------------------------------------
  
  df_counts <- psmelt(
    ps_top_raw
  )
  
  reads_per_sample <- df_counts %>%
    group_by(
      Sample,
      Sam,
      Method
    ) %>%
    summarise(
      TotalReads = sum(
        Abundance,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  # ------------------------------------------------------------
  # Relative abundance of the TOP N ONLY
  # ------------------------------------------------------------
  
  ps_top_RA <- microbiome::transform(
    ps_top_raw,
    "compositional"
  )
  
  df <- psmelt(
    ps_top_RA
  )
  
  df_rel <- df %>%
    group_by(
      Sample
    ) %>%
    mutate(
      RelAbundance =
        Abundance /
        sum(
          Abundance,
          na.rm = TRUE
        )
    ) %>%
    ungroup()
  
  # ------------------------------------------------------------
  # Remove invalid samples and create plotting variables
  # ------------------------------------------------------------
  
  df_rel <- df_rel %>%
    filter(
      !is.na(Sample),
      Sample != "NA",
      !is.na(Sam),
      Sam != "NA",
      !is.na(Method),
      Method != "NA"
    ) %>%
    mutate(
      
      Sam_num = as.numeric(
        gsub(
          "[^0-9]",
          "",
          as.character(Sam)
        )
      ),
      
      Sample_num = as.numeric(
        sub(
          "_.*",
          "",
          as.character(Sample)
        )
      ),
      
      Sample_Label = sub(
        "_SE.*_ENV.*",
        "",
        as.character(Sample)
      ),
      
      Sample_Method = Sample_Label
    ) %>%
    
    arrange(
      Sam_num,
      Sample_num
    ) %>%
    
    mutate(
      
      Sam = factor(
        Sam,
        levels = unique(Sam)
      ),
      
      Sample = factor(
        Sample,
        levels = unique(Sample)
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = unique(Sample_Method)
      )
    )
  
  # ------------------------------------------------------------
  # Format read-count labels
  # ------------------------------------------------------------
  
  reads_per_sample <- reads_per_sample %>%
    filter(
      !is.na(Sample),
      Sample != "NA",
      !is.na(Sam),
      Sam != "NA",
      !is.na(Method),
      Method != "NA"
    ) %>%
    
    mutate(
      
      Sam_num = as.numeric(
        gsub(
          "[^0-9]",
          "",
          as.character(Sam)
        )
      ),
      
      Sample_num = as.numeric(
        sub(
          "_.*",
          "",
          as.character(Sample)
        )
      ),
      
      Sample_Label = sub(
        "_SE.*_ENV.*",
        "",
        as.character(Sample)
      ),
      
      Sample_Method = Sample_Label
    ) %>%
    
    arrange(
      Sam_num,
      Sample_num
    ) %>%
    
    mutate(
      
      Sam = factor(
        Sam,
        levels = levels(df_rel$Sam)
      ),
      
      Sample = factor(
        Sample,
        levels = levels(df_rel$Sample)
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = levels(
          df_rel$Sample_Method
        )
      )
    ) %>%
    
    filter(
      !is.na(Sam),
      !is.na(Sample),
      !is.na(Sample_Method)
    )
  
  # ------------------------------------------------------------
  # Order families by abundance
  # ------------------------------------------------------------
  
  fam_order <- df_rel %>%
    group_by(
      Family
    ) %>%
    summarise(
      total = sum(
        RelAbundance,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(
      desc(total)
    ) %>%
    pull(Family)
  
  # ------------------------------------------------------------
  # Colour palette
  #
  # Each domain has its own colour range, but individual
  # families have clearly different hues.
  # ------------------------------------------------------------
  
  if (tolower(colour) == "bacteria") {
    
    # Purple / violet / magenta range
    hues <- seq(
      245,
      330,
      length.out = length(fam_order)
    )
    
    palette_colors <- grDevices::hcl(
      h = hues,
      c = 65,
      l = rep(
        c(45, 55, 65),
        length.out = length(fam_order)
      )
    )
    
  } else if (tolower(colour) == "eukaryota") {
    
    # Green / teal-green range
    hues <- seq(
      85,
      165,
      length.out = length(fam_order)
    )
    
    palette_colors <- grDevices::hcl(
      h = hues,
      c = 65,
      l = rep(
        c(45, 55, 65),
        length.out = length(fam_order)
      )
    )
    
  } else if (tolower(colour) == "archaea") {
    
    # Orange / amber / yellow-orange range
    hues <- seq(
      20,
      80,
      length.out = length(fam_order)
    )
    
    palette_colors <- grDevices::hcl(
      h = hues,
      c = 65,
      l = rep(
        c(45, 55, 65),
        length.out = length(fam_order)
      )
    )
    
  } else {
    
    stop(
      "colour must be one of: 'bacteria', 'eukaryota', or 'archaea'"
    )
  }
  
  names(palette_colors) <- fam_order
  
  # ------------------------------------------------------------
  # Plot
  # ------------------------------------------------------------
  
  p <- ggplot(
    df_rel,
    aes(
      x = Sample_Method,
      y = RelAbundance,
      fill = Family
    )
  ) +
    
    geom_bar(
      stat = "identity"
    ) +
    
  # ----------------------------------------------------------
  # Total read count
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample,
    aes(
      x = Sample_Method,
      y = 1.02,
      label = TotalReads
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 3,
    fontface = "bold"
  ) +
    
    # ----------------------------------------------------------
  # BEMC
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample %>%
      filter(Method == "BEMC"),
    aes(
      x = Sample_Method,
      y = 1.075,
      label = "BEMC"
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 2.7,
    fontface = "bold",
    colour = "#0072B2"
  ) +
    
    # ----------------------------------------------------------
  # BEST
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample %>%
      filter(Method == "BEST"),
    aes(
      x = Sample_Method,
      y = 1.075,
      label = "BEST"
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 2.7,
    fontface = "bold",
    colour = "#CC79A7"
  ) +
    
    scale_fill_manual(
      values = palette_colors
    ) +
    
    labs(
      title = plot_title,
      x = "Sample",
      y = "Relative Abundance",
      fill = NULL
    ) +
    
    theme_minimal() +
    
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "right"
    ) +
    
    facet_grid(
      ~Sam,
      scales = "free_x",
      space = "free_x"
    ) +
    
    scale_y_continuous(
      labels = scales::percent_format(
        accuracy = 1
      ),
      breaks = seq(
        0,
        1,
        0.2
      ),
      expand = expansion(
        mult = c(
          0,
          0.12
        )
      )
    )
  
  return(p)
}

# ============================================================
#### Plot contribution of Top N Families to the entire Domain ####
# ============================================================

plot_top_families_domain <- function(
    ps_object,
    top_n = 30,
    colour = viridis::viridis(2, option = "D")[1],
    plot_title = NULL
) {
  
  # ------------------------------------------------------------
  # Dynamic label for Top N Families
  # ------------------------------------------------------------
  
  top_label <- paste0(
    "Top ",
    top_n,
    " Families"
  )
  
  # ------------------------------------------------------------
  # Remove controls and samples with missing Sam
  # BEFORE selecting top taxa
  # ------------------------------------------------------------
  
  ps_object <- subset_samples(
    ps_object,
    Sample_or_Control != "Control" &
      !is.na(Sam) &
      Sam != "NA"
  )
  
  # ------------------------------------------------------------
  # IDENTIFY TOP TAXA
  #
  # This is EXACTLY the same calculation as in
  # plot_top_families()
  # ------------------------------------------------------------
  
  tax_sums_vec <- taxa_sums(
    ps_object
  )
  
  top_taxa <- names(
    sort(
      tax_sums_vec,
      decreasing = TRUE
    )[1:top_n]
  )
  
  # ------------------------------------------------------------
  # RAW COUNTS
  #
  # Do NOT convert to compositional abundance here.
  # ------------------------------------------------------------
  
  df <- psmelt(
    ps_object
  )
  
  # ------------------------------------------------------------
  # Identify the SAME top taxa
  # ------------------------------------------------------------
  
  df <- df %>%
    mutate(
      Family_plot = ifelse(
        as.character(OTU) %in% top_taxa,
        top_label,
        "Other"
      )
    )
  
  # ------------------------------------------------------------
  # Calculate total domain reads and Top-N reads
  # ------------------------------------------------------------
  
  df_plot <- df %>%
    group_by(
      Sample,
      Sam,
      Method
    ) %>%
    summarise(
      
      # ALL reads belonging to the domain
      TotalDomainReads = sum(
        Abundance,
        na.rm = TRUE
      ),
      
      # Reads belonging to the EXACT SAME
      # top taxa used in the first plot
      Top30Reads = sum(
        Abundance[
          Family_plot == top_label
        ],
        na.rm = TRUE
      ),
      
      .groups = "drop"
    ) %>%
    
    # ----------------------------------------------------------
  # Calculate proportions
  # ----------------------------------------------------------
  
  mutate(
    
    Top30 =
      Top30Reads /
      TotalDomainReads,
    
    Other =
      (
        TotalDomainReads -
          Top30Reads
      ) /
      TotalDomainReads
  ) %>%
    
  # ----------------------------------------------------------
  # Remove invalid samples
  # ----------------------------------------------------------
  
  filter(
    !is.na(Sample),
    Sample != "NA",
    !is.na(Sam),
    Sam != "NA",
    !is.na(Method),
    Method != "NA"
  ) %>%
    
    mutate(
      
      Sam_num = as.numeric(
        gsub(
          "[^0-9]",
          "",
          as.character(Sam)
        )
      ),
      
      Sample_num = as.numeric(
        sub(
          "_.*",
          "",
          as.character(Sample)
        )
      ),
      
      Sample_Label = sub(
        "_SE.*_ENV.*",
        "",
        as.character(Sample)
      ),
      
      Sample_Method = Sample_Label
    ) %>%
    
    arrange(
      Sam_num,
      Sample_num
    )
  
  # ------------------------------------------------------------
  # Convert Top-N / Other to long format
  # ------------------------------------------------------------
  
  df_plot <- df_plot %>%
    tidyr::pivot_longer(
      cols = c(
        Top30,
        Other
      ),
      names_to = "Family_plot",
      values_to = "RelAbundance"
    ) %>%
    
    mutate(
      Family_plot = recode(
        Family_plot,
        Top30 = top_label
      )
    )
  
  # ------------------------------------------------------------
  # Order plotting variables
  # ------------------------------------------------------------
  
  df_plot <- df_plot %>%
    mutate(
      
      Family_plot = factor(
        Family_plot,
        levels = c(
          top_label,
          "Other"
        )
      ),
      
      Sam = factor(
        Sam,
        levels = unique(
          Sam[
            order(
              Sam_num,
              Sample_num
            )
          ]
        )
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = unique(
          Sample_Method[
            order(
              Sam_num,
              Sample_num
            )
          ]
        )
      )
    )
  
  
  
  # ------------------------------------------------------------
  # READ COUNTS FOR LABELS
  #
  # These are TOTAL DOMAIN reads, not Top-N reads.
  # ------------------------------------------------------------
  
  reads_per_sample <- df_plot %>%
    select(
      Sample,
      Sam,
      Method,
      TotalDomainReads,
      Sam_num,
      Sample_num,
      Sample_Method
    ) %>%
    distinct()
  
  reads_per_sample <- reads_per_sample %>%
    mutate(
      
      TotalReads = TotalDomainReads,
      
      Sam = factor(
        Sam,
        levels = levels(df_plot$Sam)
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = levels(
          df_plot$Sample_Method
        )
      )
    ) %>%
    
    filter(
      !is.na(Sam),
      !is.na(Sample_Method)
    )
  
  # ------------------------------------------------------------
  # Colours
  # ------------------------------------------------------------
  
  palette_colors <- c(
    
    top_label = colour,
    
    "Other" = "grey70"
  )
  
  names(palette_colors)[1] <- top_label
  
  # ------------------------------------------------------------
  # Plot
  # ------------------------------------------------------------
  
  p <- ggplot(
    df_plot,
    aes(
      x = Sample_Method,
      y = RelAbundance,
      fill = Family_plot
    )
  ) +
    
    geom_bar(
      stat = "identity"
    ) +
    
    scale_fill_manual(
      values = palette_colors
    ) +
    
  # ----------------------------------------------------------
  # Total domain read count above each bar
  # ----------------------------------------------------------
  
  # Read count
  geom_text(
    data = reads_per_sample,
    aes(
      x = Sample_Method,
      y = 1.015,
      label = TotalReads
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 3,
    fontface = "bold"
  ) +
    
    # BEMC
    geom_text(
      data = reads_per_sample %>%
        filter(Method == "BEMC"),
      aes(
        x = Sample_Method,
        y = 1.075,
        label = "BEMC"
      ),
      inherit.aes = FALSE,
      vjust = 0,
      size = 2.7,
      fontface = "bold",
      colour = "#0072B2"
    ) +
    
    # BEST
    geom_text(
      data = reads_per_sample %>%
        filter(Method == "BEST"),
      aes(
        x = Sample_Method,
        y = 1.075,
        label = "BEST"
      ),
      inherit.aes = FALSE,
      vjust = 0,
      size = 2.7,
      fontface = "bold",
      colour = "#CC79A7"
    ) +
    
    labs(
      title = plot_title,
      x = "Sample",
      y = "Relative Abundance within Domain",
      fill = NULL
    ) +
    
    theme_minimal() +
    
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "right"
    ) +
    
    facet_grid(
      ~Sam,
      scales = "free_x",
      space = "free_x"
    ) +
    
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0, 0.10))
    )
  
  return(p)
}

####Bacteria plots####
ps_bacteria <- subset_taxa(ps.family.raw, Domain == "Bacteria")
plot_bacteria <- plot_top_families(
  ps_bacteria,
  top_n = 10,
  colour = "bacteria",
  plot_title = "Bacteria - Top 10 Families"
)
plot_bacteria_domain <- plot_top_families_domain(
  ps_bacteria,
  top_n = 10,
  colour = "#7B2CBF",
  plot_title = "Bacteria"
)
plot_bacteria
plot_bacteria_domain

combined_bacteria <- 
  plot_bacteria_domain /
  plot_bacteria +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

combined_bacteria <- combined_bacteria &
  labs(
    x = "LibraryID",
    title = NULL
  )

combined_bacteria

ggsave(
  "Bacteria_Top30_Families.png",
  plot = plot_bacteria,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Bacteria_Top30.png",
  plot = plot_bacteria_domain,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Bacteria_panel.png",
  plot = combined_bacteria,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

####Archaea plots####
ps_archaea <- subset_taxa(ps.family.raw, Domain == "Archaea")
plot_archaea <- plot_top_families(
  ps_archaea,
  top_n = 10,
  colour = "archaea",
  plot_title = "Archaea - Top 10 Families"
)
plot_archaea_domain <- plot_top_families_domain(
  ps_archaea,
  top_n = 10,
  colour = "#E69F09",
  plot_title = "Archaea"
)
plot_archaea
plot_archaea_domain

combined_archaea <- 
  plot_archaea_domain /
  plot_archaea +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

combined_archaea <- combined_archaea &
  labs(
    x = "LibraryID",
    title = NULL
  )

combined_archaea

ggsave(
  "Archaea_Top30_Families.png",
  plot = plot_archaea,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Archaea_Top30.png",
  plot = plot_archaea_domain,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Archaea_panel.png",
  plot = combined_archaea,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

#####Eukaryote plots####
ps_eukaryota <- subset_taxa(ps.family.raw, Domain == "Eukaryota")
plot_eukaryota <- plot_top_families(
  ps_eukaryota,
  top_n = 10,
  colour = "eukaryota"
)
plot_eukaryota_domain <- plot_top_families_domain(
  ps_eukaryota,
  top_n = 10,
  colour = "#228B22"
)
plot_eukaryota
plot_eukaryota_domain

combined_eukaryota <- 
  plot_eukaryota_domain /
  plot_eukaryota +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

combined_eukaryota <- combined_eukaryota &
  labs(
    x = "LibraryID",
    title = NULL
  )

combined_eukaryota

ggsave(
  "Eukaryota_Top30_Families.png",
  plot = plot_eukaryota,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Eukaryota_Top30.png",
  plot = plot_eukaryota_domain,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
ggsave(
  "Eukaryota_panel.png",
  plot = combined_eukaryota,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)



# ============================================================
# Plot contribution of reads from each Domain
# ============================================================

plot_domain_contribution <- function(
    ps_object,
    plot_title = NULL
) {
  
  # ------------------------------------------------------------
  # Remove controls and samples with missing Sam
  # ------------------------------------------------------------
  
  ps_object <- subset_samples(
    ps_object,
    Sample_or_Control != "Control" &
      !is.na(Sam) &
      Sam != "NA"
  )
  
  # ------------------------------------------------------------
  # Convert phyloseq object to data frame
  # ------------------------------------------------------------
  
  df <- psmelt(
    ps_object
  )
  
  # ------------------------------------------------------------
  # Calculate total reads for each Domain
  # within each Sample / Method
  # ------------------------------------------------------------
  
  df_domain <- df %>%
    filter(
      !is.na(Domain),
      Domain != "NA",
      !is.na(Sample),
      Sample != "NA",
      !is.na(Sam),
      Sam != "NA",
      !is.na(Method),
      Method != "NA"
    ) %>%
    
    group_by(
      Sample,
      Sam,
      Method,
      Domain
    ) %>%
    
    summarise(
      DomainReads = sum(
        Abundance,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    
    # ----------------------------------------------------------
  # Calculate relative abundance within each sample
  # ----------------------------------------------------------
  
  group_by(
    Sample
  ) %>%
    
    mutate(
      RelAbundance =
        DomainReads /
        sum(
          DomainReads,
          na.rm = TRUE
        )
    ) %>%
    
    ungroup()
  
  # ------------------------------------------------------------
  # Create sample / method labels
  # ------------------------------------------------------------
  
  df_domain <- df_domain %>%
    mutate(
      
      Sam_num = as.numeric(
        gsub(
          "[^0-9]",
          "",
          as.character(Sam)
        )
      ),
      
      Sample_num = as.numeric(
        sub(
          "_.*",
          "",
          as.character(Sample)
        )
      ),
      
      # Sample number only
      Sample_Label = sub(
        "_ENV.*",
        "",
        as.character(Sample)
      ),
      
      Sample_Method = paste(
        Sample_Label,
        Method,
        sep = "\n"
      )
    ) %>%
    
    arrange(
      Sam_num,
      Sample_num
    )
  
  # ------------------------------------------------------------
  # Total reads for labels
  # ------------------------------------------------------------
  
  reads_per_sample <- df_domain %>%
    group_by(
      Sample,
      Sam,
      Method,
      Sam_num,
      Sample_num,
      Sample_Method
    ) %>%
    
    summarise(
      TotalReads = sum(
        DomainReads,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  # ------------------------------------------------------------
  # Set factor ordering
  # ------------------------------------------------------------
  
  df_domain <- df_domain %>%
    mutate(
      
      Domain = factor(
        Domain,
        levels = c(
          "Bacteria",
          "Eukaryota",
          "Archaea"
        )
      ),
      
      Sam = factor(
        Sam,
        levels = unique(
          Sam[
            order(
              Sam_num,
              Sample_num
            )
          ]
        )
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = unique(
          Sample_Method[
            order(
              Sam_num,
              Sample_num
            )
          ]
        )
      )
    )
  
  reads_per_sample <- reads_per_sample %>%
    mutate(
      
      Sam = factor(
        Sam,
        levels = levels(df_domain$Sam)
      ),
      
      Sample_Method = factor(
        Sample_Method,
        levels = levels(
          df_domain$Sample_Method
        )
      )
    )
  
  # ------------------------------------------------------------
  # Domain colours
  # ------------------------------------------------------------
  
  palette_colors <- c(
    "Bacteria" = "#7B2CBF",
    "Eukaryota" = "#228B22",
    "Archaea" = "#E69F00"
  )
  
  # ------------------------------------------------------------
  # Plot
  # ------------------------------------------------------------
  
  p <- ggplot(
    df_domain,
    aes(
      x = Sample_Method,
      y = RelAbundance,
      fill = Domain
    )
  ) +
    
    geom_bar(
      stat = "identity"
    ) +
    
    scale_fill_manual(
      values = palette_colors
    ) +
    
    # ----------------------------------------------------------
  # Total read count
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample,
    aes(
      x = Sample_Method,
      y = 1.02,
      label = TotalReads
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 3,
    fontface = "bold"
  ) +
    
    # ----------------------------------------------------------
  # BEMC
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample %>%
      filter(Method == "BEMC"),
    aes(
      x = Sample_Method,
      y = 1.075,
      label = "BEMC"
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 2.7,
    fontface = "bold",
    colour = "#0072B2"
  ) +
    
    # ----------------------------------------------------------
  # BEST
  # ----------------------------------------------------------
  
  geom_text(
    data = reads_per_sample %>%
      filter(Method == "BEST"),
    aes(
      x = Sample_Method,
      y = 1.075,
      label = "BEST"
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 2.7,
    fontface = "bold",
    colour = "#CC79A7"
  ) +
    
    labs(
      title = plot_title,
      x = "Sample",
      y = "Relative Abundance",
      fill = "Domain"
    ) +
    
    theme_minimal() +
    
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "right"
    ) +
    
    facet_grid(
      ~Sam,
      scales = "free_x",
      space = "free_x"
    ) +
    
    scale_y_continuous(
      labels = scales::percent_format(
        accuracy = 1
      ),
      breaks = seq(
        0,
        1,
        0.2
      ),
      expand = expansion(
        mult = c(
          0,
          0.12
        )
      )
    )
  
  return(p)
}

plot_domains <- plot_domain_contribution(
  ps.raw,
  plot_title = "Domain Contribution"
)

plot_domains

ggsave(
  "Domain_panel.png",
  plot = plot_domains,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)












# ============================================================
# TOP 10 FAMILY CONTRIBUTION PER LIBRARY
# ============================================================

calculate_top10 <- function(ps_object, domain_name) {
  
  # Remove controls and missing samples
  ps_object <- subset_samples(
    ps_object,
    Sample_or_Control != "Control" &
      !is.na(Sam) &
      Sam != "NA"
  )
  
  # Remove zero-abundance taxa
  ps_object <- prune_taxa(
    taxa_sums(ps_object) > 0,
    ps_object
  )
  
  # Identify the same top 10 families used in plots
  top_taxa <- names(
    sort(
      taxa_sums(ps_object),
      decreasing = TRUE
    )[seq_len(min(10, ntaxa(ps_object)))]
  )
  
  # Extract top 10 families
  ps_top10 <- prune_taxa(
    top_taxa,
    ps_object
  )
  
  # Calculate contribution per library
  result <- data.frame(
    Library = sample_names(ps_object),
    Domain = domain_name,
    Total_Domain_Reads = sample_sums(ps_object),
    Top10_Reads = sample_sums(ps_top10)
  ) %>%
    mutate(
      Percent_Top10 =
        Top10_Reads / Total_Domain_Reads * 100
    )
  
  return(result)
}

# ============================================================
# CALCULATE FOR EACH DOMAIN
# ============================================================

top10_results <- bind_rows(
  
  calculate_top10(
    ps_bacteria,
    "Bacteria"
  ),
  
  calculate_top10(
    ps_archaea,
    "Archaea"
  ),
  
  calculate_top10(
    ps_eukaryota,
    "Eukaryota"
  )
  
)

# View results
print(as_tibble(top10_results), n = Inf)

# Save results
write.csv(
  top10_results,
  "Top10_Family_Percentage_Per_Library.csv",
  row.names = FALSE
)
