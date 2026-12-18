library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(vegan)
library(ggplot2)
library(tibble)

############################################################
# 1. Find all cave CSV files
############################################################

base_dir <- "~/Library/CloudStorage/Box-Box/Data/DNA_Analysis"

files <- list.files(
  path = base_dir,
  pattern = "_Genus_All_Reads_Proportions\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

############################################################
# 2. Read all files and add cave name
############################################################

all_genus <- map_dfr(files, function(f) {
  
  cave_name <- basename(dirname(f))
  
  read_csv(
    f,
    show_col_types = FALSE
  ) %>%
    mutate(
      Cave = cave_name
    )
  
})

all_genus$Sample <- sub("_ENV.*", "", all_genus$Sample)

############################################################
# 3. Create sample × genus matrix
############################################################

community <- all_genus %>%
  select(
    Sample,
    Cave,
    Genus,
    Reads
  ) %>%
  group_by(
    Sample,
    Cave,
    Genus
  ) %>%
  summarise(
    Reads = sum(Reads),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Genus,
    values_from = Reads,
    values_fill = 0
  )

############################################################
# 4. Create metadata table
############################################################

metadata <- community %>%
  select(
    Sample,
    Cave
  )

############################################################
# 5. Create community matrix
############################################################

community_mat <- community %>%
  select(
    -Sample,
    -Cave
  ) %>%
  as.data.frame()

rownames(community_mat) <- metadata$Sample

############################################################
# 6. Remove samples with zero reads across all genera
############################################################

keep <- rowSums(community_mat) > 0

community_mat <- community_mat[keep, ]
metadata <- metadata[keep, ]

############################################################
# Optional: see which samples were removed
############################################################

removed_samples <- rownames(community_mat)[!keep]

############################################################
# 7. Hellinger transformation
############################################################

community_hel <- decostand(
  community_mat,
  method = "hellinger"
)

############################################################
# 8. PCA
############################################################

pca <- prcomp(
  community_hel,
  center = TRUE,
  scale. = FALSE
)

############################################################
# 9. PCA scores
############################################################

pca_df <- data.frame(
  Sample = metadata$Sample,
  Cave = metadata$Cave,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

############################################################
# 10. Variance explained
############################################################

var_exp <- 100 * (pca$sdev^2 / sum(pca$sdev^2))

############################################################
# 11. Plot
############################################################

ggplot(
  pca_df,
  aes(
    PC1,
    PC2,
    colour = Cave
  )
) +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    title = "PCA of Mammalian Genus Composition",
    x = paste0(
      "PC1 (",
      round(var_exp[1], 1),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      round(var_exp[2], 1),
      "%)"
    )
  )

############################################################
# 12. Save PCA coordinates
############################################################

write.csv(
  pca_df,
  "PCA_Sample_Scores.csv",
  row.names = FALSE
)










library(dplyr)
library(tidyr)
library(vegan)
library(ggplot2)
library(ggrepel)

ages <- read.csv(
  "~/Library/CloudStorage/Box-Box/Data/DNA_Analysis/metadata_with_Bacon_ages.csv"
)

ages <- ages %>%
  rename(
    Sample = SAMPLE
  )

plot_cave_pca <- function(cave_name){
  
  cave_data <- all_genus %>%
    filter(Cave == cave_name)
  
  community <- cave_data %>%
    select(Sample, Genus, Reads) %>%
    pivot_wider(
      names_from = Genus,
      values_from = Reads,
      values_fill = 0
    )
  
  metadata <- community %>%
    select(Sample)
  
  community_mat <- community %>%
    select(-Sample) %>%
    as.data.frame()
  
  rownames(community_mat) <- metadata$Sample
  
  keep <- rowSums(community_mat) > 0
  
  community_mat <- community_mat[keep, ]
  metadata <- metadata[keep, ]
  
  community_hel <- decostand(
    community_mat,
    method = "hellinger"
  )
  
  pca <- prcomp(
    community_hel,
    center = TRUE,
    scale. = FALSE
  )
  
  var_exp <- 100 * (pca$sdev^2 / sum(pca$sdev^2))
  
  pca_df <- data.frame(
    Sample = metadata$Sample,
    PC1 = pca$x[,1],
    PC2 = pca$x[,2]
  ) %>%
    left_join(
      ages,
      by = "Sample"
    )
  
  p <- ggplot(
    pca_df,
    aes(
      PC1,
      PC2,
      colour = Age_ka
    )
  ) +
    geom_point(
      size = 4
    ) +
    geom_text_repel(
      aes(label = Relative_Depth),
      size = 3
    ) +
    scale_colour_viridis_c(
      name = "Age (ka)"
    ) +
    theme_classic() +
    labs(
      title = paste(cave_name, "PCA"),
      x = paste0(
        "PC1 (",
        round(var_exp[1], 1),
        "%)"
      ),
      y = paste0(
        "PC2 (",
        round(var_exp[2], 1),
        "%)"
      )
    )
  
  return(p)
  
}

plot_cave_pca("Alexandra")
plot_cave_pca("Blanche")
plot_cave_pca("Cathedral")
plot_cave_pca("Douglas")
plot_cave_pca("Grant")
plot_cave_pca("Smoke")
plot_cave_pca("Titans")
plot_cave_pca("VFC")

caves <- c(
  "Alexandra",
  "Blanche",
  "Cathedral",
  "Douglas",
  "Grant",
  "Smoke",
  "Titans",
  "VFC"
)

for(cave in caves){
  
  p <- plot_cave_pca(cave)
  
  ggsave(
    filename = paste0(cave, "_PCA.png"),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300
  )
  
}
