# ============================================================
# HIERARCHICAL TAXON COLOURS + LINEAGE-GROUPED FACET ORDERING
# ============================================================
# Companion to taxon_by_depth_plotting__shared_depth_marker_facet_.R
# Adds:
#   1. build_hierarchical_colours() - Family/Genus/Species colours
#      that share a hue within a lineage, with siblings under the
#      same parent getting distinguishable lightness "shades" of
#      that hue.
#   2. order_taxa_by_lineage() - facet ordering so Genus/Species
#      facets are grouped by their parent Family (in the same
#      left-to-right order the Family row uses), instead of pure
#      global alphabetical order.
#
# Requires the same packages as the main script (dplyr, colorspace),
# and reuses maximally_spread_order() and
# darken_for_legible_white_text() from that script - source that
# script FIRST, then this one.

# ============================================================
# STEP 0 - TAXONOMY LOOKUP (HAND-BUILT)
# ============================================================
# This is the ONLY source of truth for Family -> Genus -> Species
# relationships. It can NOT be derived from Full.breakdown2_with.unsuc,
# because Family/Genus/Species are independently alphabetised
# columns in that table (bound side-by-side for display), not
# per-row lineage - e.g. row 1 having Family = "Bovidae" and
# Genus = "Canis" on the same row is coincidental column
# alignment, not a real Bovidae/Canis relationship.
#
# Rows with a NA Genus (e.g. Bryaceae, Chenopodiaceae,
# Grimmiaceae, Hamamelidaceae, Malvaceae, Myrtaceae, Polygonaceae,
# Pottiaceae, Urticaceae) are Family-only taxa - no Genus/Species
# facet will be built for them, but they still get a Family-level
# colour. Rows with a NA Species only (e.g. Ovis, Osphranter,
# Rhinolophidae's Rhinolophus, and several plant genera) get a
# Genus-level colour but no Species colour, as before.
taxonomy <- tibble::tribble(
  ~Family,             ~Genus,          ~Species,
  "Bovidae",            "Capra",         "Capra hircus",
  "Bovidae",            "Ovis",          NA_character_,
  "Canidae",            "Canis",         "Canis lupus familiaris",
  "Dasyuridae",         "Antechinus",    "Antechinus flavipes",
  "Hominidae",          "Homo",          "Homo sapiens",
  "Macropodidae",       "Osphranter",    NA_character_,
  "Macropodidae",       "Petrogale",     "Petrogale penicillata",
  "Macropodidae",       "Wallabia",      "Wallabia bicolor",
  "Muridae",            "Mus",           "Mus musculus",
  "Muridae",            "Rattus",        "Rattus fuscipes",
  "Muridae",            "Rattus",        "Rattus rattus",
  "Petauridae",         "Petaurus",      "Petaurus breviceps",
  "Rhinolophidae",      "Rhinolophus",   NA_character_,
  "Suidae",             "Sus",           "Sus scrofa",
  "Tachyglossidae",     "Tachyglossus",  "Tachyglossus aculeatus",
  "Vespertilionidae",   "Miniopterus",   "Miniopterus australis",
  "Vespertilionidae",   "Nyctophilus",   "Nyctophilus geoffroyi",
  "Vombatidae",         "Vombatus",      "Vombatus ursinus",
  "Acrobolbaceae",      "Lethocolea",    NA_character_,
  "Amblystegiaceae",    "Leptodictyum",  "Leptodictyum riparium",
  "Asteraceae",         "Bidens",        NA_character_,
  "Asteraceae",         "Verbesina",    "Verbesina encelioides",
  "Bryaceae",           NA_character_,   NA_character_,
  "Campanulaceae",      "Lithotoma",     "Lithotoma petraea",
  "Caryophyllaceae",    "Stellaria",     "Stellaria media",
  "Caryophyllaceae",    "Petrorhagia",   "Petrorhagia prolifera",
  "Cephaloziellaceae",  "Cephaloziella", NA_character_,
  "Chenopodiaceae",     NA_character_,   NA_character_,
  "Commelinaceae",      "Commelina",     "Commelina benghalensis",
  "Cupressaceae",       "Callitris",     "Callitris preissii",
  "Ditrichaceae",       "Ditrichum",     "Ditrichum difficile",
  "Ericaceae",          "Brachyloma",    "Brachyloma daphnoidea",
  "Fabaceae",           "Glycine",       NA_character_,
  "Fabaceae",           "Trifolium",     NA_character_,
  "Fissidentaceae",     "Fissidens",     "Fissidens curvatus",
  "Fossombroniaceae",   "Fossombronia",  "Fossombronia papillata",
  "Funariaceae",        "Funaria",       NA_character_,
  "Grimmiaceae",        NA_character_,   NA_character_,
  "Haloragaceae",       "Gonocarpus",    "Gonocarpus micranthus",
  "Haloragaceae",       "Myriophyllum",  NA_character_,
  "Hamamelidaceae",     NA_character_,   NA_character_,
  "Malvaceae",          NA_character_,   NA_character_,
  "Moraceae",           "Ficus",         NA_character_,
  "Myrtaceae",          NA_character_,   NA_character_,
  "Philydraceae",       "Philydrum",     "Philydrum lanuginosum",
  "Pinaceae",           "Pinus",         NA_character_,
  "Poaceae",            "Setaria",       "Setaria viridis",
  "Poaceae",            "Sporobolus",    "Sporobolus fertilis",
  "Polygonaceae",       NA_character_,   NA_character_,
  "Pottiaceae",         NA_character_,   NA_character_,
  "Ranunculaceae",      "Clematis",      "Clematis decipiens",
  "Sapindaceae",        "Dodonaea",      NA_character_,
  "Solanaceae",         "Solanum",       NA_character_,
  "Urticaceae",         NA_character_,   NA_character_
  # ... add any further Family/Genus/Species combinations from your
  #     full dataset that aren't covered above. Any taxon missing
  #     from this table will be dropped from the hierarchical colour
  #     lookup, and plot_taxon_by_depth() will error out (via its
  #     existing "No colour defined for..." check) rather than
  #     silently plotting without a proper colour.
)

# ============================================================
# SIBLING SHADE GENERATOR
# ============================================================
# Produces `n` colours that all share the same hue (H) and chroma
# (C), spread evenly across a band of lightness (L) centred on
# `centre_l`. Used both for "genera under one family" and "species
# under one genus". With n = 1, just returns the centre colour -
# no band needed for an only child.
#
# `l_spread` is the FULL width of the band (e.g. 18 means +-9
# around centre_l). Lightness is used (not hue or chroma jitter)
# because it survives colourblindness and small-swatch legibility
# far better than subtle hue/chroma nudges.
sibling_shades <- function(hue, centre_l, chroma, n, l_spread = 18) {
  if (n <= 1) {
    return(hex(polarLUV(L = centre_l, C = chroma, H = hue), fixup = TRUE))
  }
  l_seq <- seq(centre_l - l_spread / 2, centre_l + l_spread / 2, length.out = n)
  # keep lightness in a sane visible range regardless of centre_l/spread
  l_seq <- pmin(pmax(l_seq, 15), 90)
  vapply(l_seq, function(l) hex(polarLUV(L = l, C = chroma, H = hue), fixup = TRUE),
         character(1))
}

# ============================================================
# BUILD HIERARCHICAL COLOUR LOOKUPS
# ============================================================
# Replaces the three independent build_taxon_colours() calls with
# ONE call that ties Genus/Species colours to their parent Family's
# hue. Returns a list with $family, $genus, $species - each a named
# hex-colour vector, in the same format build_taxon_colours()
# produced, so they drop straight into the existing
# family_colours / genus_colours / species_colours variables.
#
# `family_c`/`family_l` set the base chroma/lightness for the
# Family-level "anchor" colour (matches the old c = 100, l = 60
# defaults reasonably closely). `genus_l_spread`/`species_l_spread`
# control how far apart siblings are spread in lightness - raise
# these if same-family siblings still look too similar; lower them
# if a family with many children ends up with some shades too pale
# or too dark to read.
build_hierarchical_colours <- function(taxonomy,
                                       family_col = "Family",
                                       genus_col = "Genus",
                                       species_col = "Species",
                                       family_c = 100,
                                       family_l = 55,
                                       genus_l_spread = 18,
                                       species_l_spread = 14,
                                       max_luminance = 0.42) {
  
  families <- sort(unique(taxonomy[[family_col]]))
  
  # One hue per family - same approach as the original
  # build_taxon_colours() (qualitative_hcl + van der Corput
  # reordering so alphabetically-adjacent families don't get
  # hue-adjacent colours).
  raw_family_hex <- colorspace::qualitative_hcl(
    length(families), palette = "Dark 3", c = family_c, l = family_l
  )
  raw_family_hex <- raw_family_hex[maximally_spread_order(length(families))]
  
  family_hue <- vapply(raw_family_hex, function(col) {
    as(hex2RGB(col), "polarLUV")@coords[1, "H"]
  }, numeric(1), USE.NAMES = FALSE)
  names(family_hue) <- families
  
  family_colours <- setNames(
    vapply(families, function(fam) {
      hex(polarLUV(L = family_l, C = family_c, H = family_hue[[fam]]), fixup = TRUE)
    }, character(1)),
    families
  )
  
  genus_colours  <- c()
  species_colours <- c()
  
  for (fam in families) {
    
    genera <- taxonomy |>
      dplyr::filter(.data[[family_col]] == fam,
                    !is.na(.data[[genus_col]]),
                    trimws(.data[[genus_col]]) != "") |>
      dplyr::pull(.data[[genus_col]]) |>
      unique() |>
      sort()
    
    if (length(genera) == 0) next
    
    genus_hex <- sibling_shades(family_hue[[fam]], family_l, family_c,
                                length(genera), l_spread = genus_l_spread)
    genus_hex <- setNames(genus_hex, genera)
    genus_colours <- c(genus_colours, genus_hex)
    
    for (gen in genera) {
      
      species <- taxonomy |>
        dplyr::filter(.data[[genus_col]] == gen,
                      !is.na(.data[[species_col]]),
                      trimws(.data[[species_col]]) != "") |>
        dplyr::pull(.data[[species_col]]) |>
        unique() |>
        sort()
      
      if (length(species) == 0) next
      
      gen_l <- as(hex2RGB(genus_hex[[gen]]), "polarLUV")@coords[1, "L"]
      
      species_hex <- sibling_shades(family_hue[[fam]], gen_l, family_c,
                                    length(species), l_spread = species_l_spread)
      species_colours <- c(species_colours, setNames(species_hex, species))
    }
  }
  
  # Re-apply the same white-text-legibility darkening as before, on
  # every rank, AFTER the hierarchy is built (darkening only ever
  # lowers L further while holding H/C fixed, so it can't undo the
  # hue relationships - it can occasionally compress two already-
  # dark siblings closer together though; raise genus_l_spread /
  # species_l_spread above if that happens for a specific family).
  list(
    family  = setNames(darken_for_legible_white_text(family_colours, max_luminance),
                       names(family_colours)),
    genus   = setNames(darken_for_legible_white_text(genus_colours, max_luminance),
                       names(genus_colours)),
    species = setNames(darken_for_legible_white_text(species_colours, max_luminance),
                       names(species_colours))
  )
}

# ============================================================
# FACET ORDER: GROUP GENUS/SPECIES FACETS BY PARENT FAMILY
# ============================================================
# Returns the taxa (Genus or Species names) in the order they
# should be faceted, so that all taxa sharing a Family are
# adjacent, and Family-groups appear in the SAME left-to-right
# order as the Family row's own facet order (alphabetical, unless
# you pass a custom `family_order`). Within each Family-group,
# taxa are sorted alphabetically (Genus name for genus-level;
# Genus then Species name for species-level, so e.g. Rattus
# fuscipes sits next to Rattus rattus).
#
# NOTE: this gives matching GROUPING/ORDER across rows, not exact
# pixel-column alignment - facet_wrap2 still packs each row
# densely, so a Family with 1 genus vs one with 3 genera will
# shift everything after it out of alignment with the row above.
# True column alignment would need padding with blank placeholder
# facets per Family-slot, sized to the family with the most
# children - possible, but real extra complexity; flag if you want
# that version once this simpler grouping is confirmed to work.
order_taxa_by_lineage <- function(taxonomy,
                                  rank = c("genus", "species"),
                                  family_order = NULL,
                                  family_col = "Family",
                                  genus_col = "Genus",
                                  species_col = "Species") {
  rank <- match.arg(rank)
  if (is.null(family_order)) {
    family_order <- sort(unique(taxonomy[[family_col]]))
  }
  
  if (rank == "genus") {
    taxonomy |>
      dplyr::filter(!is.na(.data[[genus_col]]), trimws(.data[[genus_col]]) != "") |>
      dplyr::distinct(.data[[family_col]], .data[[genus_col]]) |>
      dplyr::mutate(.family_rank = match(.data[[family_col]], family_order)) |>
      dplyr::arrange(.family_rank, .data[[genus_col]]) |>
      dplyr::pull(.data[[genus_col]])
  } else {
    taxonomy |>
      dplyr::filter(!is.na(.data[[species_col]]), trimws(.data[[species_col]]) != "") |>
      dplyr::distinct(.data[[family_col]], .data[[genus_col]], .data[[species_col]]) |>
      dplyr::mutate(.family_rank = match(.data[[family_col]], family_order)) |>
      dplyr::arrange(.family_rank, .data[[genus_col]], .data[[species_col]]) |>
      dplyr::pull(.data[[species_col]])
  }
}

# ============================================================
# INTEGRATION - TWO SMALL EDITS TO plot_taxon_by_depth()
# ============================================================
# The existing function currently derives facet order implicitly,
# from unique() on a character column (which facet_wrap2 then
# displays alphabetically). To use order_taxa_by_lineage()'s order
# instead, plot_taxon_by_depth() needs a new optional argument and
# one extra line. Everything else in the function stays the same.
#
# 1. Add a new parameter to the function signature:
#
#      plot_taxon_by_depth <- function(data,
#                                       taxon_col,
#                                       proportion_col,
#                                       location_to_plot,
#                                       max_depth,
#                                       taxon_colours,
#                                       taxon_order = NULL,   # <-- ADD THIS
#                                       primer_name = "L2513/H2714",
#                                       ...
#
# 2. Right after `taxa <- unique(raw_taxa[...])` (around the
#    "TAXA PRESENT IN THIS DATASET" section), add:
#
#      if (!is.null(taxon_order)) {
#        taxa <- intersect(taxon_order, taxa)   # keep only taxa present, in lineage order
#        data[[taxon_col]] <- factor(data[[taxon_col]], levels = taxon_order)
#      }
#
#    The factor conversion is what actually makes facet_wrap2 (via
#    facet_wrap()'s default behaviour on factors) respect this
#    order instead of alphabetising - `taxa` alone controls colour
#    lookup, but the DATA's column also needs to be a leveled
#    factor for the facets themselves to follow suit.
#
# Family stays untouched (no taxon_order needed there - it's
# already the reference order everything else groups around).

# ============================================================
# EXAMPLE USAGE
# ============================================================
# STEP 1 - build every rank's colours from ONE hierarchical call,
# instead of three independent build_taxon_colours() calls.
#
# taxon_colours <- build_hierarchical_colours(taxonomy)
# family_colours  <- taxon_colours$family
# genus_colours   <- taxon_colours$genus
# species_colours <- taxon_colours$species
#
# STEP 2 - build the lineage-grouped facet order for Genus/Species
# (Family needs no order argument - leave those calls exactly as
# they were).
#
 genus_order   <- order_taxa_by_lineage(taxonomy, rank = "genus")
 species_order <- order_taxa_by_lineage(taxonomy, rank = "species")
#
# STEP 3 - pass taxon_order in on the Genus/Species calls only:
#
 BC.Pit_1.L2513_H2714.Genus.plot <- plot_taxon_by_depth(
   data              = BC.Pit_1.L2513_H2714.Genus,
   taxon_col         = "Genus",
   proportion_col    = "Proportion in sample (genus)",
   location_to_plot  = "Bat Cave (pit 1)",
   max_depth         = 22,
   taxon_colours     = genus_colours,
   taxon_order       = genus_order,     # <-- NEW
   sample_depths     = sample_depths_duffers_pit1
 )
 BC.Pit_1.L2513_H2714.Genus.plot
#
 BC.Pit_1.L2513_H2714.Species.plot <- plot_taxon_by_depth(
   data              = BC.Pit_1.L2513_H2714.Species,
   taxon_col         = "Species",
   proportion_col    = "Proportion in sample (species)",
   location_to_plot  = "Bat Cave (pit 1)",
   max_depth         = 22,
   taxon_colours     = species_colours,
   taxon_order       = species_order,   # <-- NEW
   sample_depths     = sample_depths_duffers_pit1
 )
