############################################################
# PACKAGES
############################################################

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)
library(scales)
library(patchwork)
library(colorspace)

############################################################
# IMPORT DATA
############################################################

df <- read_xlsx("Taxa_table_with_metadata.xlsx")

df <- df %>%
  mutate(
    `Sequencing Outcome` = if_else(
      Unsuccessful,
      "Unsuccessful",
      "Successful"
    )
  )

############################################################
# RELATIVE LUMINANCE
############################################################

relative_luminance <- function(hex_colour) {
  rgb <- col2rgb(hex_colour) / 255
  sum(rgb * c(0.2126, 0.7152, 0.0722))
}

############################################################
# DARKEN COLOURS
############################################################

darken_for_legible_white_text <- function(colours,
                                          max_luminance = 0.42) {
  
  vapply(colours, function(col) {
    
    hcl_val <- as(hex2RGB(col), "polarLUV")
    
    h <- hcl_val@coords[1, "H"]
    c_ <- hcl_val@coords[1, "C"]
    l  <- hcl_val@coords[1, "L"]
    
    current_hex <- col
    
    while (relative_luminance(current_hex) > max_luminance &&
           l > 5) {
      
      l <- l - 1
      
      current_hex <- hex(
        polarLUV(L = l, C = c_, H = h),
        fixup = TRUE
      )
    }
    
    current_hex
    
  }, character(1))
}

############################################################
# MAXIMALLY SPREAD ORDER
############################################################

maximally_spread_order <- function(n) {
  
  if (n <= 2) return(seq_len(n))
  
  van_der_corput <- function(i, base = 2) {
    
    f <- 1
    r <- 0
    
    while (i > 0) {
      f <- f / base
      r <- r + f * (i %% base)
      i <- i %/% base
    }
    
    r
  }
  
  vdc_vals <- vapply(
    seq_len(n) - 1,
    van_der_corput,
    numeric(1)
  )
  
  order(vdc_vals)
}

############################################################
# TAXONOMY LOOKUP
############################################################

taxonomy <- tibble::tribble(
  ~Family,               ~Genus,            ~Species,
  "Dasyuridae",           "Antechinus",      "Antechinus flavipes",
  "Dasyuridae",           "Dasyurus",        NA_character_,
  "Dasyuridae",           "Phascogale",      NA_character_,
  "Dasyuridae",           "Sarcophilus",     NA_character_,
  "Hypsiprymnodontidae",  "Hypsiprymnodon",  NA_character_,
  "Macropodidae",         "Lagorchestes",   NA_character_,
  "Macropodidae",         "Lagostrophus",   NA_character_,
  "Macropodidae",         "Macropus",        NA_character_,
  "Macropodidae",         "Notamacropus",    NA_character_,
  "Macropodidae",         "Osphranter",      NA_character_,
  "Macropodidae",         "Setonix",         NA_character_,
  "Macropodidae",         "Wallabia",        "Wallabia bicolor",
  "Myrmecobiidae",        "Myrmecobius",     NA_character_,
  "Ornithorhynchidae",    "Ornithorhynchus", NA_character_,
  "Petauridae",           "Petaurus",        NA_character_,
  "Phalangeridae",        "Trichosurus",     NA_character_,
  "Potoroidae",           "Aepyprymnus",     NA_character_,
  "Potoroidae",           "Bettongia",       NA_character_,
  "Potoroidae",           "Potorous",        NA_character_,
  "Pseudocheiridae",      "Pseudocheirus",   NA_character_,
  "Pseudocheiridae",      "Pseudochirops",   NA_character_,
  "Tachyglossidae",       "Tachyglossus",    "Tachyglossus aculeatus",
  "Vombatidae",           "Vombatus",        "Vombatus ursinus"
)

############################################################
# SIBLING SHADE GENERATOR
############################################################

sibling_shades <- function(hue,
                           centre_l,
                           chroma,
                           n,
                           l_spread = 18) {
  
  if (n <= 1) {
    return(
      hex(
        polarLUV(
          L = centre_l,
          C = chroma,
          H = hue
        ),
        fixup = TRUE
      )
    )
  }
  
  l_seq <- seq(
    centre_l - l_spread / 2,
    centre_l + l_spread / 2,
    length.out = n
  )
  
  l_seq <- pmin(
    pmax(l_seq, 15),
    90
  )
  
  vapply(
    l_seq,
    function(l) {
      hex(
        polarLUV(
          L = l,
          C = chroma,
          H = hue
        ),
        fixup = TRUE
      )
    },
    character(1)
  )
}

############################################################
# BUILD HIERARCHICAL COLOURS
############################################################

build_hierarchical_colours <- function(
    taxonomy,
    family_col = "Family",
    genus_col = "Genus",
    species_col = "Species",
    family_c = 100,
    family_l = 55,
    genus_l_spread = 18,
    species_l_spread = 14,
    max_luminance = 0.42
) {
  
  families <- sort(unique(taxonomy[[family_col]]))
  
  raw_family_hex <- colorspace::qualitative_hcl(
    length(families),
    palette = "Dark 3",
    c = family_c,
    l = family_l
  )
  
  raw_family_hex <- raw_family_hex[
    maximally_spread_order(length(families))
  ]
  
  family_hue <- vapply(
    raw_family_hex,
    function(col) {
      as(hex2RGB(col), "polarLUV")@coords[1, "H"]
    },
    numeric(1),
    USE.NAMES = FALSE
  )
  
  names(family_hue) <- families
  
  family_colours <- setNames(
    
    vapply(
      families,
      function(fam) {
        
        hex(
          polarLUV(
            L = family_l,
            C = family_c,
            H = family_hue[[fam]]
          ),
          fixup = TRUE
        )
        
      },
      character(1)
    ),
    
    families
  )
  
  genus_colours <- c()
  species_colours <- c()
  
  for (fam in families) {
    
    genera <- taxonomy |>
      dplyr::filter(
        .data[[family_col]] == fam,
        !is.na(.data[[genus_col]]),
        trimws(.data[[genus_col]]) != ""
      ) |>
      dplyr::pull(.data[[genus_col]]) |>
      unique() |>
      sort()
    
    if (length(genera) == 0) next
    
    genus_hex <- sibling_shades(
      family_hue[[fam]],
      family_l,
      family_c,
      length(genera),
      l_spread = genus_l_spread
    )
    
    genus_hex <- setNames(
      genus_hex,
      genera
    )
    
    genus_colours <- c(
      genus_colours,
      genus_hex
    )
    
    for (gen in genera) {
      
      species <- taxonomy |>
        dplyr::filter(
          .data[[genus_col]] == gen,
          !is.na(.data[[species_col]]),
          trimws(.data[[species_col]]) != ""
        ) |>
        dplyr::pull(.data[[species_col]]) |>
        unique() |>
        sort()
      
      if (length(species) == 0) next
      
      gen_l <- as(
        hex2RGB(genus_hex[[gen]]),
        "polarLUV"
      )@coords[1, "L"]
      
      species_hex <- sibling_shades(
        family_hue[[fam]],
        gen_l,
        family_c,
        length(species),
        l_spread = species_l_spread
      )
      
      species_colours <- c(
        species_colours,
        setNames(species_hex, species)
      )
    }
  }
  
  list(
    family = setNames(
      darken_for_legible_white_text(
        family_colours,
        max_luminance
      ),
      names(family_colours)
    ),
    
    genus = setNames(
      darken_for_legible_white_text(
        genus_colours,
        max_luminance
      ),
      names(genus_colours)
    ),
    
    species = setNames(
      darken_for_legible_white_text(
        species_colours,
        max_luminance
      ),
      names(species_colours)
    )
  )
}

############################################################
# ORDER TAXA BY LINEAGE
############################################################

order_taxa_by_lineage <- function(
    taxonomy,
    rank = c("genus", "species"),
    family_order = NULL,
    family_col = "Family",
    genus_col = "Genus",
    species_col = "Species"
) {
  
  rank <- match.arg(rank)
  
  if (is.null(family_order)) {
    family_order <- sort(
      unique(
        taxonomy[[family_col]]
      )
    )
  }
  
  if (rank == "genus") {
    
    taxonomy |>
      dplyr::filter(
        !is.na(.data[[genus_col]]),
        trimws(.data[[genus_col]]) != ""
      ) |>
      dplyr::distinct(
        .data[[family_col]],
        .data[[genus_col]]
      ) |>
      dplyr::mutate(
        .family_rank = match(
          .data[[family_col]],
          family_order
        )
      ) |>
      dplyr::arrange(
        .family_rank,
        .data[[genus_col]]
      ) |>
      dplyr::pull(
        .data[[genus_col]]
      )
    
  } else {
    
    taxonomy |>
      dplyr::filter(
        !is.na(.data[[species_col]]),
        trimws(.data[[species_col]]) != ""
      ) |>
      dplyr::distinct(
        .data[[family_col]],
        .data[[genus_col]],
        .data[[species_col]]
      ) |>
      dplyr::mutate(
        .family_rank = match(
          .data[[family_col]],
          family_order
        )
      ) |>
      dplyr::arrange(
        .family_rank,
        .data[[genus_col]],
        .data[[species_col]]
      ) |>
      dplyr::pull(
        .data[[species_col]]
      )
  }
}

############################################################
# BUILD COLOURS AND ORDERS
############################################################

taxon_colours <- build_hierarchical_colours(taxonomy)

family_colours <- taxon_colours$family
genus_colours <- taxon_colours$genus
species_colours <- taxon_colours$species

genus_order <- order_taxa_by_lineage(
  taxonomy,
  rank = "genus"
)

species_order <- order_taxa_by_lineage(
  taxonomy,
  rank = "species"
)

############################################################
# BUILD SAMPLE DEPTHS FOR A LOCATION
############################################################

build_location_sample_depths <- function(...) {
  
  dfs <- list(...)
  
  if (length(dfs) == 0) {
    stop("build_location_sample_depths() needs at least one dataframe.")
  }
  
  dfs |>
    lapply(function(df) {
      
      df |>
        mutate(
          `Mean depth (cm)` = as.numeric(`Mean depth (cm)`),
          `Sequencing Outcome` =
            as.character(`Sequencing Outcome`)
        ) |>
        distinct(
          `Mean depth (cm)`,
          `Sequencing Outcome`,
          Mammals_Present
        )
      
    }) |>
    bind_rows() |>
    distinct(
      `Mean depth (cm)`,
      `Sequencing Outcome`,
      Mammals_Present
    ) |>
    arrange(
      `Mean depth (cm)`,
      `Sequencing Outcome`
    )
}

############################################################
# PLURALISE TAXONOMIC RANK
############################################################

pluralise_taxon_rank <- function(taxon_col) {
  
  plurals <- c(
    kingdom = "kingdoms",
    phylum = "phyla",
    class = "classes",
    order = "orders",
    family = "families",
    genus = "genera",
    species = "species"
  )
  
  key <- tolower(taxon_col)
  
  if (key %in% names(plurals)) {
    plurals[[key]]
  } else {
    paste0(key, "s")
  }
}

plot_taxon_by_depth <- function(
    data,
    taxon_col,
    proportion_col,
    location_to_plot,
    max_depth,
    taxon_colours,
    taxon_order = NULL,
    primer_name = "Mammals",
    small_threshold = 0.05,
    trace_marker_label = NULL,
    sample_depths = NULL,
    depth_plot_width = 0.15,
    angle_strip_text = NULL,
    angle_threshold = 20,
    none_facet_fill = "grey85"
) {
  
  data <- data %>%
    mutate(
      `Mean depth (cm)` = as.numeric(`Mean depth (cm)`),
      "{proportion_col}" := as.numeric(.data[[proportion_col]]),
      `Sequencing Outcome` = as.character(`Sequencing Outcome`)
    )
  
  strip_fontface <- if (
    tolower(taxon_col) %in% c("genus", "species")
  ) "bold.italic" else "bold"
  
  if (is.null(angle_strip_text)) {
    
    n_taxa_for_angle_check <- length(
      unique(
        data[[taxon_col]][
          !is.na(data[[taxon_col]]) &
            trimws(data[[taxon_col]]) != ""
        ]
      )
    )
    
    angle_strip_text <- n_taxa_for_angle_check > angle_threshold
  }
  
  strip_text_element <- if (angle_strip_text) {
    
    element_text(
      face = strip_fontface,
      colour = "white",
      size = 8,
      angle = 90,
      hjust = 0.5,
      vjust = 0.5,
      margin = margin(t = 4, r = 3, b = 4, l = 3)
    )
    
  } else {
    
    element_text(
      face = strip_fontface,
      colour = "white",
      size = 8,
      margin = margin(t = 4, r = 3, b = 4, l = 3)
    )
  }
  
  raw_taxa <- data[[taxon_col]]
  
  taxa <- unique(
    raw_taxa[
      !is.na(raw_taxa) &
        trimws(raw_taxa) != ""
    ]
  )
  
  if (!is.null(taxon_order)) {
    
    taxa <- taxon_order[
      taxon_order %in% taxa
    ]
  }
  
  missing_colours <- setdiff(
    taxa,
    names(taxon_colours)
  )
  
  if (length(missing_colours) > 0) {
    
    stop(
      "No colour defined in taxon_colours for: ",
      paste(missing_colours, collapse = ", ")
    )
  }
  
  if (is.null(sample_depths)) {
    
    sample_depths <- data %>%
      distinct(
        `Mean depth (cm)`,
        `Sequencing Outcome`
      ) %>%
      arrange(
        `Mean depth (cm)`,
        `Sequencing Outcome`
      )
  }
  
  sample_breaks <- sort(
    unique(sample_depths$`Mean depth (cm)`)
  )
  
  sample_lines <- data.frame(
    depth = sample_breaks
  )
  
  depth_spacing <- if(length(sample_breaks) > 1) {
    
    min(
      diff(sort(unique(sample_breaks))),
      na.rm = TRUE
    )
    
  } else {
    
    5
    
  }
  
  bar_width <- min(
    max(
      0.5,
      depth_spacing * 0.8
    ),
    5
  )
  
  min_depth <- min(sample_breaks, na.rm = TRUE)
  max_plot_depth <- max(sample_breaks, na.rm = TRUE)
  
  plot_data <- expand_grid(
    !!taxon_col := taxa,
    `Mean depth (cm)` = unique(sample_depths$`Mean depth (cm)`)
  ) %>%
    left_join(
      
      data %>%
        group_by(
          .data[[taxon_col]],
          `Mean depth (cm)`
        ) %>%
        summarise(
          "{proportion_col}" :=
            first(.data[[proportion_col]]),
          .groups = "drop"
        ),
      
      by = c(
        taxon_col,
        "Mean depth (cm)"
      )
      
    ) %>%
    mutate(
      "{proportion_col}" :=
        replace_na(
          .data[[proportion_col]],
          0
        )
    )
  
  if (is.null(trace_marker_label)) {
    
    trace_marker_label <- paste0(
      "Detected, below ",
      scales::percent(small_threshold),
      " of reads"
    )
  }
  
  plot_data <- plot_data %>%
    mutate(
      PlotType = case_when(
        .data[[proportion_col]] <= 0 ~ "None",
        .data[[proportion_col]] < small_threshold ~ "Trace",
        TRUE ~ "Bar"
      ),
      FacetTaxon = factor(
        .data[[taxon_col]],
        levels = taxa
      )
    )
  
  trace_data <- plot_data %>%
    filter(PlotType == "Trace") %>%
    mutate(
      Trace = trace_marker_label
    )
  
  none_labels <- plot_data %>%
    group_by(FacetTaxon) %>%
    summarise(
      has_detection =
        any(.data[[proportion_col]] > 0),
      .groups = "drop"
    ) %>%
    filter(!has_detection) %>%
    mutate(
      x = 0.5,
      y = max_depth / 2,
      label = "None"
    )
  
  depth_plot <- ggplot(
    sample_depths,
    aes(
      x = 0,
      y = `Mean depth (cm)`
    )
  ) +
    geom_point(
      aes(
        shape = case_when(
          `Sequencing Outcome` == "Unsuccessful" ~ "Unsuccessful",
          !Mammals_Present ~ "No mammals",
          TRUE ~ "Mammals detected"
        ),
        colour = case_when(
          `Sequencing Outcome` == "Unsuccessful" ~ "Unsuccessful",
          !Mammals_Present ~ "No mammals",
          TRUE ~ "Mammals detected"
        )
      ),
      size = 2,
      stroke = 0.8
    ) +
    scale_shape_manual(
      values = c(
        "Mammals detected" = 16,
        "No mammals" = 4,
        "Unsuccessful" = 4
      )
    ) +
    scale_colour_manual(
      values = c(
        "Mammals detected" = "black",
        "No mammals" = "orange",
        "Unsuccessful" = "red"
      )
    ) +
    scale_x_continuous(
      limits = c(-0.5, 0.5),
      breaks = NULL,
      labels = NULL
    ) +
    scale_y_reverse(
      limits = c(
        max_plot_depth + 5,
        min_depth - 5
      ),
      breaks = sample_breaks,
      labels = sample_breaks
    ) +
    theme_linedraw()
  
  facet_labeller <- if (
    tolower(taxon_col) == "species"
  ) {
    as_labeller(function(x) sub(" ", "\n", x, fixed = TRUE))
  } else {
    as_labeller(function(x) x)
  }
  
  taxon_plot <- ggplot(
    plot_data,
    aes(
      x = .data[[proportion_col]],
      y = `Mean depth (cm)`,
      fill = FacetTaxon
    )
  ) +
    
    geom_hline(
      data = sample_lines,
      aes(yintercept = depth),
      inherit.aes = FALSE,
      colour = "grey75",
      linewidth = 0.2
    ) +
    
    geom_rect(
      data = none_labels,
      xmin = -Inf,
      xmax = Inf,
      ymin = -Inf,
      ymax = Inf,
      inherit.aes = FALSE,
      fill = I(none_facet_fill),
      colour = NA
    ) +
    
    geom_col(
      data = plot_data %>%
        filter(PlotType == "Bar"),
      aes(x = .data[[proportion_col]]),
      orientation = "y",
      width = bar_width,
      position = "identity",
      colour = "black",
      linewidth = 0.2
    ) +
    
    geom_point(
      data = trace_data,
      aes(
        x = 0.08,
        y = `Mean depth (cm)`,
        shape = Trace
      ),
      colour = "black",
      size = 1,
      stroke = 0.8,
      inherit.aes = FALSE
    ) +
    
    geom_label(
      data = none_labels,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      fill = "grey40",
      colour = "white",
      fontface = "bold.italic",
      size = 3.5
    ) +
    
    facet_wrap2(
      vars(FacetTaxon),
      nrow = 1,
      drop = FALSE,
      labeller = facet_labeller,
      strip = strip_themed(
        background_x =
          elem_list_rect(
            fill = taxon_colours[taxa]
          )
      )
    ) +
    
    scale_fill_manual(
      values = taxon_colours[taxa],
      guide = "none"
    ) +
    
    scale_shape_manual(
      values = setNames(
        8,
        trace_marker_label
      )
    ) +
    
    coord_cartesian(xlim = c(0, 1)) +
    
    scale_x_continuous(
      breaks = c(0, 0.5, 1),
      minor_breaks = c(0.25, 0.75),
      labels = c("0", "0.5", "1"),
      expand = c(0, 0)
    ) +
    
    scale_y_reverse(
      limits = c(
        max_plot_depth + 5,
        min_depth - 5
      ),
      breaks = sample_breaks,
      labels = NULL
    ) +
    
    labs(
      x = "Proportion of reads at corresponding depth",
      y = NULL
    ) +
    
    theme_linedraw() +
    
    theme(
      strip.text = strip_text_element,
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.x = element_line(colour = "grey80")
    )
  
  depth_plot +
    taxon_plot +
    plot_layout(
      widths = c(depth_plot_width, 5),
      guides = "collect"
    ) &
    theme(
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

############################################################
# CREATE LOCATION LIST
############################################################

locations <- sort(unique(df$Location))

############################################################
# SAMPLE DEPTHS FOR EACH LOCATION
############################################################

sample_depths <- lapply(
  locations,
  function(loc) {
    build_location_sample_depths(
      filter(df, Location == loc)
    )
  }
)

names(sample_depths) <- locations

############################################################
# GENUS PLOTS
############################################################

genus_plots <- lapply(
  locations,
  function(loc) {
    
    plot_taxon_by_depth(
      data = filter(df, Location == loc),
      taxon_col = "Genus",
      proportion_col = "Proportion in sample (genus)",
      location_to_plot = loc,
      max_depth = max(filter(df, Location == loc)$`Mean depth (cm)`, na.rm = TRUE),
      taxon_colours = genus_colours,
      taxon_order = genus_order,
      sample_depths = sample_depths[[loc]]
    )
    
  }
)

names(genus_plots) <- locations

genus_plots$Alexandra
genus_plots$Blanche
genus_plots$Cathedral
genus_plots$Douglas
genus_plots$Grant
genus_plots$VFC
genus_plots$Smoke
genus_plots$Titans

for(loc in names(genus_plots)) {
  
  ggsave(
    filename = paste0(loc, "_Genus.png"),
    plot = genus_plots[[loc]],
    width = 16,
    height = 8,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  
}

#### With extra pits #### 

############################################################
# MULTI-PIT CAVE PLOTS
############################################################

plot_multi_pit_cave <- function(
    df,
    location_name,
    taxon_colours,
    taxon_order
) {
  
  pits <- sort(unique(
    df$`Pit number`[
      df$Location == location_name
    ]
  ))
  
  pit_plots <- lapply(pits, function(pit) {
    
    pit_data <- filter(
      df,
      Location == location_name,
      `Pit number` == pit
    )
    
    pit_depths <- build_location_sample_depths(
      pit_data
    )
    
    plot_taxon_by_depth(
      data = pit_data,
      taxon_col = "Genus",
      proportion_col = "Proportion in sample (genus)",
      location_to_plot = paste("Pit", pit),
      max_depth = max(
        pit_data$`Mean depth (cm)`,
        na.rm = TRUE
      ),
      taxon_colours = taxon_colours,
      taxon_order = taxon_order,
      sample_depths = pit_depths
    )
    
  })
  
  combined_plot <-
    wrap_plots(
      pit_plots,
      ncol = 1
    ) +
    plot_annotation(
      title = location_name
    )
  
  return(combined_plot)
}

douglas_plot <- plot_multi_pit_cave(
  df,
  "Douglas",
  genus_colours,
  genus_order
)

vfc_plot <- plot_multi_pit_cave(
  df,
  "VFC",
  genus_colours,
  genus_order
)

douglas_plot
vfc_plot

ggsave(
  "Douglas_Genus.png",
  douglas_plot,
  width = 16,
  height = 16,
  dpi = 300,
  bg = "white"
)

ggsave(
  "VFC_Genus.png",
  vfc_plot,
  width = 16,
  height = 16,
  dpi = 300,
  bg = "white"
)
