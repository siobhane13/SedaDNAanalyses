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






#### Alpha Diversity ####

library(ggpubr)
library(tidyr)
library(RColorBrewer)
library(ggstatsplot)
# -----------------------------
# 1. Compute alpha diversity
# -----------------------------
# Calculate alpha diversity directly from phyloseq object
alpha_df <- estimate_richness(ps.raw, measures = c("Observed", "Shannon", "Simpson")) %>%
  tibble::rownames_to_column("Sample") %>%
  rename(Richness = Observed)

alpha_df$Sample <- sub("^X", "", alpha_df$Sample)
# Join alpha diversity with metadata
alpha_df <- left_join(alpha_df, metadata1, by = c("Sample" = "Sam_Lib"))

# Alter name from ACAD to BEMC
alpha_df <- alpha_df %>%
  mutate(
    Method = recode(Method, "ACAD" = "BEMC")
  )

# -----------------------------
# 2. Statistical comparisons
# -----------------------------
wilcox.test(Shannon ~ Method, data = alpha_df)
wilcox.test(Richness ~ Method, data = alpha_df)
wilcox.test(Simpson ~ Method, data = alpha_df)

aggregate(Shannon ~ Method, data = alpha_df, summary)

# -----------------------------
# 3. Shannon diversity boxplot
# -----------------------------
method_colors <- c(
  "BEMC" = "skyblue",
  "BEST" = "salmon"
)

q <- ggplot(alpha_df, aes(x = Method, y = Shannon, color = Method)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.8) +
  stat_compare_means(method = "wilcox.test", label.y = max(alpha_df$Shannon) + 0.2) +
  scale_colour_manual(values = method_colors) +
  labs(title = "Shannon Diversity by Method", y = "Shannon Index") +
  theme_minimal() +
  theme(legend.position = "none")

q
# -----------------------------
# 4. Paired comparison plot (ggwithinstats)
# -----------------------------
alpha_per_sample_method <- alpha_df %>%
  separate(Sample, sep="_", into=c("blah", "sample_id", "env_num")) %>%
  dplyr::select(sample_id, blah, Method, Shannon, Dilution) %>%
  filter(Dilution == FALSE) %>%
  group_by(sample_id, Method) %>%
  slice_max(order_by = Shannon, n = 1, with_ties = FALSE) %>%
  ungroup()

n_sample <- n_distinct(alpha_per_sample_method$sample_id)
type_type <- if (n_sample < 10) "nonparametric" else "parametric"

paired_samples <- alpha_per_sample_method %>%
  group_by(sample_id) %>%
  filter(n_distinct(Method) == 2) %>%
  ungroup() %>%
  mutate(Method = factor(Method, levels = unique(Method)),
         Method_num = as.numeric(Method))

label_df <- paired_samples %>%
  group_by(sample_id) %>%
  summarise(x = mean(Method_num), y = mean(Shannon), .groups = "drop")

n_samples <- n_distinct(paired_samples$sample_id)
line_colors <- brewer.pal(min(max(n_samples,3), 12), "Set3")
method_colors <- c(
  "BEMC" = "skyblue",
  "BEST" = "salmon"
)

set.seed(123)
p <- ggwithinstats(
  data = paired_samples,
  x = Method,
  y = Shannon,
  id = sample_id,
  type = type_type,
  results.subtitle = TRUE,
  bf.message = FALSE,
  centrality.plotting = FALSE,
  pairwise.display = "significant",
  point.args = list(alpha = 0.7, size = 3),
  ggtheme = theme_classic(),
  ggplot.component = list(
    guides(fill = "none", colour = "none")
  ),
  ylab = "Shannon",
  xlab = "Method"
) +
  geom_line(
    data = paired_samples,
    aes(group = sample_id),
    linetype = "dashed",
    linewidth = 0.8,
    alpha = 0.5,
    colour = "grey50",
    show.legend = FALSE
  ) +
  geom_point(
    aes(colour = Method),
    size = 3,
    alpha = 0.7
  ) +
  scale_colour_manual(
    values = method_colors,
    guide = "legend"
  ) +
  geom_text_repel(
    data = label_df,
    aes(
      x = x,
      y = y,
      label = sample_id
    ),
    inherit.aes = FALSE,
    size = 3,
    colour = "black",
    segment.alpha = 0.5,
    show.legend = FALSE
  ) +
  coord_cartesian(clip = "off") +
  theme(
    plot.margin = margin(5.5, 5.5, 5.5, 5.5),
    legend.position = "bottom"
  )

combine <- p + q
combine

ggsave(
  "Shannon_Diversity_byMethod.png",
  plot = combine,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)






#### Beta Diversity ####

# ---------------------------------------
# 1. Extract metadata once
# ---------------------------------------
ps.RA_undiluted <- subset_samples(ps.RA, Dilution == FALSE)
ps.RA_undiluted <- prune_taxa(taxa_sums(ps.RA_undiluted) > 0, ps.RA_undiluted)

metadata_df <- data.frame(sample_data(ps.RA_undiluted))
metadata_df$SampleID <- rownames(metadata_df)

metadata_df <- metadata_df %>%
  mutate(
    Method = recode(
      Method,
      "ACAD" = "BEMC"
    )
  )

# Make sure method order is consistent everywhere
metadata_df$Method <- factor(
  metadata_df$Method,
  levels = c("BEMC", "BEST")
)

# -----------------------------
# 2. Bray-Curtis distance
# -----------------------------
set.seed(123)
bray_dist <- phyloseq::distance(ps.RA_undiluted, method = "bray")

# -----------------------------
# 3. PCoA ordination
# -----------------------------
set.seed(123)
ord_pcoa <- ordinate(ps.RA_undiluted, method = "PCoA", distance = bray_dist)

# Extract variance explained for axis labels
var_exp <- ord_pcoa$values$Relative_eig * 100
x_lab <- paste0("PCoA1 (", round(var_exp[1], 1), "%)")
y_lab <- paste0("PCoA2 (", round(var_exp[2], 1), "%)")

# Extract ordination data for custom plotting
beta_plot_df <- data.frame(ord_pcoa$vectors)
beta_plot_df$SampleID <- rownames(beta_plot_df)
beta_plot_df <- merge(beta_plot_df, metadata_df, by = "SampleID")

# Calculate centroids per Method
centroids <- beta_plot_df %>%
  group_by(Method) %>%
  summarise(
    Axis.1 = mean(Axis.1),
    Axis.2 = mean(Axis.2),
    .groups = "drop"
  )

# ---------------------------------------
# 4. Plot PCoA
# ---------------------------------------
p_pcoa <- ggplot(beta_plot_df, aes(Axis.1, Axis.2, color = Method, shape = Method)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 1) +
  scale_color_brewer(palette = "Set1") +
  theme_classic(base_size = 14) +
  labs(
    title = "PCoA - Bray Curtis Beta Diversity",
    x = x_lab,
    y = y_lab,
    color = "Method",
    shape = "Method"
  )

print(p_pcoa)

ggsave(
  "BrayCurtis_BetaDiversity.png",
  plot = p_pcoa,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
# -----------------------------
# 5. Dispersion test (betadisper)
# -----------------------------

disp <- betadisper(bray_dist, metadata_df$Method)

dispersion_test <- anova(disp)

print(dispersion_test)

# PCoA of dispersion for visualization
disp_df <- as.data.frame(disp$vectors) %>%
  rownames_to_column("Sample") %>%         # sample names from betadisper
  rename(PC1 = 2, PC2 = 3) %>%            # rename axes
  left_join(metadata_df %>% rownames_to_column("Sample_row"),  # avoid duplicate SampleID
            by = c("Sample" = "Sample_row"))

disp_centroids <- disp_df %>%
  group_by(Method) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

avg_dist <- disp_df %>%
  group_by(Method) %>%
  summarise(
    mean_distance = mean(sqrt((PC1 - disp_centroids$PC1[match(Method, disp_centroids$Method)])^2 +
                                (PC2 - disp_centroids$PC2[match(Method, disp_centroids$Method)])^2)),
    .groups = "drop"
  )

p_disp <- ggplot(
  disp_df,
  aes(x = PC1, y = PC2)
) +
  geom_point(
    aes(
      color = Sam,
      shape = Method
    ),
    size = 3,
    alpha = 0.8
  ) +
  labs(
    title = "PCoA of Sample Dispersion by Method",
    x = "PCoA 1",
    y = "PCoA 2",
    color = "Sample",
    shape = "Method"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right"
  )

print(p_disp)

ggsave(
  "PCoA of Sample Dispersion by Method.png",
  plot = p_disp,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

# -----------------------------
# 6. NMDS ordination
# -----------------------------
set.seed(123)
ord_nmds <- ordinate(ps.RA_undiluted, method = "NMDS", distance = bray_dist)
stress_val <- round(ord_nmds$stress, 3)

# ---------------------------------------
# 7. Plot NMDS
# ---------------------------------------
p_nmds <- plot_ordination(ps.RA_undiluted, ord_nmds, color = "Method") +
  geom_point(size = 4) +
  stat_ellipse(level = 0.95, linewidth = 1, alpha = 0.6) +
  scale_color_manual(values = c("ACAD" = "#E69F00", "BEST" = "#56B4E9")) +
  labs(
    title = "NMDS of Bray–Curtis Dissimilarity",
    subtitle = paste("Stress =", stress_val),
    color = "Method"
  ) +
  theme_minimal() +
  theme(legend.position = "right")

print(p_nmds)

ggsave(
  "NMDS of Bray–Curtis Dissimilarity.png",
  plot = p_nmds,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)

# -----------------------------
# 8. PERMANOVA test
# -----------------------------
ps_for_permanova <- ps.RA_undiluted  # <--- can prune duplicates here if desired
metadata_for_permanova <- metadata_df
adonis_res <- adonis2(bray_dist ~ Method, data = metadata_for_permanova)
print(adonis_res)

# -----------------------------
# 9. Distance distribution plot
# -----------------------------

dist_mat <- as.matrix(bray_dist)

dist_df <- as.data.frame(as.table(dist_mat))

colnames(dist_df) <- c("Sample1", "Sample2", "Distance")

dist_df <- dist_df %>%
  left_join(metadata_df %>% rownames_to_column("Sample1ID"), by = c("Sample1" = "Sample1ID")) %>%
  rename(Method1 = Method) %>%
  left_join(metadata_df %>% rownames_to_column("Sample2ID"), by = c("Sample2" = "Sample2ID")) %>%
  rename(Method2 = Method)

dist_df$Comparison <- case_when(
  dist_df$Method1 == dist_df$Method2 & dist_df$Method1 == "BEMC" ~ "BEMC vs BEMC",
  dist_df$Method1 == dist_df$Method2 & dist_df$Method1 == "BEST" ~ "BEST vs BEST",
  dist_df$Method1 != dist_df$Method2 ~ "BEMC vs BEST"
)

# Remove duplicates and self-comparisons
dist_df_filtered <- dist_df %>%
  filter(as.character(Sample1) < as.character(Sample2))

p_dist <- ggplot(dist_df_filtered, aes(x = Comparison, y = Distance, fill = Comparison)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.15, fill = "white") +
  scale_fill_manual(values = c(
    "BEMC vs BEMC" = "#E69F00", 
    "BEST vs BEST" = "#56B4E9", 
    "BEMC vs BEST" = "#009E73"
  )) +
  labs(
    title = "Bray-Curtis Distance by Method Comparison",
    x = "Sample Comparison",
    y = "Bray-Curtis Distance"
  ) +
  theme_classic() +
  theme(legend.position = "none")

print(p_dist)

p_dist_col <- ggplot(dist_df_filtered, aes(x = Comparison, y = Distance)) +
  geom_violin(trim = FALSE, alpha = 0.5, fill = "gray") +
  geom_boxplot(width = 0.15, fill = "white") +
  geom_jitter(aes(color = Sam.x, shape = Method1), width = 0.1, size = 3) +
  scale_color_viridis_d(option = "turbo") +
  scale_shape_manual(values = c("BEMC" = 16, "BEST" = 17)) +
  labs(
    title = "Actual: Bray-Curtis Distance by Method Comparison",
    x = "Comparison",
    y = "Bray-Curtis Distance",
    color = "Sample (Sample1)",
    shape = "Method (Sample1)"
  ) +
  theme_classic()

print(p_dist_col)

# -----------------------------
# 10. Distance distribution + PERMANOVA + dispersion visualization
# -----------------------------
adonis_p <- adonis_res$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA p = ", signif(adonis_p, 3))

x_pos <- mean(as.numeric(as.factor(dist_df_filtered$Comparison)))
y_pos <- max(dist_df_filtered$Distance) * 1.05

p_dist_annot <- p_dist +
  annotate(
    "text",
    x = x_pos,
    y = y_pos,
    label = adonis_label,
    size = 5,
    fontface = "bold"
  )

# --- Combine with betadisper PCoA plot ---
combined_plot <- p_dist_annot + p_disp + plot_layout(ncol = 2)

print(combined_plot)

ggsave(
  "Distance distribution+PERMANOVA+dispersionvisualization.png",
  plot = combined_plot,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300
)
