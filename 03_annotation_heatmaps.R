# =============================================================================
# Figures 5C and 5F - carbohydrate-active and oxidoreductase enzyme families
# in the genomes of candidate enterolignan-metabolising bacteria.
#
#   5C  glycoside hydrolase (GH) families, dbCAN hits
#   5F  Pfam oxidoreductase families, HMMER hits
#
# Both panels: counts per family per species, normalised to proteome size,
# drawn as a tile heatmap. One shared plotting function so the two panels of
# one figure cannot drift apart in styling, which they had.
#
# Inputs resolve under ELAE_DATA_DIR (default ./data); outputs under ./output.
# =============================================================================

library(tidyverse)

# ---- Configuration ----------------------------------------------------------
DATA_DIR  <- Sys.getenv("ELAE_DATA_DIR", unset = "data")
OUT_DIR   <- "output"
TABLE_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR   <- file.path(OUT_DIR, "figures")

FIG_W_IN <- 3.25   # text sizes below are calibrated for this width
FIG_H_IN <- 3.25
FIG_DPI  <- 600    # was 300; JCI asks for 600

# These two differ between the panels in the original scripts. They sit side
# by side in one figure, so set them to the same value to harmonise.
TILE_BORDER_5C <- "grey70"
TILE_BORDER_5F <- "white"
TITLE_HJUST_5C <- 1       # right-aligned
TITLE_HJUST_5F <- 0.5     # centred

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR,   recursive = TRUE, showWarnings = FALSE)

# ---- Shared plotting --------------------------------------------------------
# Species are italicised via plotmath, so ggtext is not needed (the original
# GH script loaded it and never used it).
italic_labels <- function(x) parse(text = paste0("italic('", x, "')"))

abbreviate_species <- function(x) str_replace(x, "^([A-Za-z])[a-z]*_", "\\1. ")

tile_heatmap <- function(d, fill_scale, title, x_lab, tile_border, title_hjust) {
  ggplot(d, aes(x = Family, y = Species, fill = Normalized)) +
    geom_tile(color = tile_border) +
    fill_scale +
    scale_y_discrete(labels = italic_labels) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 12),
      axis.text.y  = element_text(size = 12),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      plot.title   = element_text(size = 14, hjust = title_hjust),
      plot.title.position = "plot",
      panel.grid   = element_blank(),
      # Legend below rather than beside: a right-side legend plus its title
      # competes with the species names and can squeeze the tile panel to
      # zero width.
      legend.position      = "bottom",
      legend.justification = "left",
      legend.title = element_text(size = 9),
      legend.text  = element_text(size = 8),
      plot.margin  = margin(4, 4, 4, 4)
    ) +
    guides(fill = guide_colorbar(title.position = "top",
                                 barwidth  = unit(1.8, "in"),
                                 barheight = unit(0.15, "in"))) +
    labs(title = title, x = x_lab, y = "Species",
         fill = "Normalized Abundance")
}

# Normalise counts to proteome size, filling absent combinations with measured
# zeros, and report anything that would otherwise fail silently.
build_counts <- function(hits, proteome, panel) {
  missing_prot <- setdiff(unique(hits$Species), proteome$Species)
  if (length(missing_prot))
    stop(panel, ": no proteome length for ",
         paste(missing_prot, collapse = ", "),
         " - these would normalise to NA and vanish from the panel.")

  out <- hits %>%
    dplyr::count(Species, Family, name = "Count") %>%
    left_join(proteome, by = "Species") %>%
    mutate(Normalized = Count / Proteome_length) %>%
    tidyr::complete(Species, Family,
                    fill = list(Count = 0, Normalized = 0)) %>%
    mutate(Species = abbreviate_species(Species))

  message(panel, ": ", n_distinct(out$Species), " species x ",
          n_distinct(out$Family), " families")
  message("  species: ", paste(sort(unique(out$Species)), collapse = ", "))
  message("  families: ", paste(levels(factor(out$Family)), collapse = ", "))
  out
}

save_panel <- function(p, d, stem) {
  for (ext in c(".png", ".pdf"))
    ggsave(file.path(FIG_DIR, paste0(stem, ext)), plot = p,
           width = FIG_W_IN, height = FIG_H_IN, units = "in",
           dpi = FIG_DPI, bg = "white")
  write_csv(d, file.path(TABLE_DIR, paste0(stem, "_values.csv")))
  message("  wrote ", stem, ".{png,pdf} and ", stem, "_values.csv")
}

# =============================================================================
# Figure 5C - glycoside hydrolases
# =============================================================================

# Species excluded from the panel. State the reason in the figure legend or
# Methods; an unexplained exclusion is the first thing a reviewer asks about.
GH_EXCLUDE_SPECIES <- c("Eisenbergiella_OF01-20", "D_formicigenerans")

# GH families retained. The basis for this selection belongs in Methods.
GH_KEEP <- c("GH1", "GH3", "GH5", "GH9")

gh_raw <- read_tsv(file.path(DATA_DIR, "GH_analysis", "all_hits.txt"),
                   col_names = c("Family", "Protein", "Species"),
                   show_col_types = FALSE)

message("Fig 5C: ", nrow(gh_raw), " raw hits, ",
        n_distinct(gh_raw$Species), " species")
message("  excluding species: ", paste(GH_EXCLUDE_SPECIES, collapse = ", "),
        " (", sum(gh_raw$Species %in% GH_EXCLUDE_SPECIES), " hits)")

gh_hits <- gh_raw %>%
  filter(!Species %in% GH_EXCLUDE_SPECIES) %>%
  # Harmonise with the manuscript: Ruminococcus gnavus was reclassified as
  # Mediterraneibacter gnavus. Matched on the epithet so either genus
  # spelling in all_hits.txt works. Done before the proteome join.
  mutate(Species = if_else(str_detect(Species, "gnavus"),
                           "Mediterraneibacter_gnavus", Species)) %>%
  # Exact family match, so subclade labels (GH13_1) are excluded by
  # construction. The original script built a df_clean to strip them and
  # then never used it.
  filter(Family %in% GH_KEEP) %>%
  mutate(Family = factor(Family,
           levels = GH_KEEP[order(as.numeric(str_remove(GH_KEEP, "GH")))]))

gh_proteome <- read_tsv(file.path(DATA_DIR, "GH_analysis", "proteome_lengths.tsv"),
                        show_col_types = FALSE) %>%
  mutate(Species = if_else(str_detect(Species, "gnavus"),
                           "Mediterraneibacter_gnavus", Species))

gh_counts <- build_counts(gh_hits, gh_proteome, "Fig 5C")

p_5C <- tile_heatmap(
  gh_counts,
  fill_scale  = scale_fill_gradient(low = "white", high = "steelblue"),
  # The panel shows GH1, GH3, GH5 and GH9. GH5 and GH9 are not
  # beta-glucosidases, so "Glycoside hydrolase abundance" matches both the
  # data and the Figure 5 legend; the original title said beta-glucosidase.
  title       = "Glycoside Hydrolase Abundance",
  x_lab       = "GH Family",
  tile_border = TILE_BORDER_5C,
  title_hjust = TITLE_HJUST_5C
)
print(p_5C)
save_panel(p_5C, gh_counts, "Figure5C_GH_heatmap")

# =============================================================================
# Figure 5F - Pfam oxidoreductases
# =============================================================================

# Pfam families excluded. As above, the reason belongs in Methods.
#   PF00171 aldehyde dehydrogenase, PF01370 NAD-dependent epimerase
SDR_EXCLUDE_PFAM <- c("PF00171", "PF01370")

sdr_raw <- read_tsv(file.path(DATA_DIR, "SDR_analysis", "all_oxidoreductase_hits2.txt"),
                    col_names = c("Pfam_ID", "Pfam_Name", "Species"),
                    show_col_types = FALSE)

message("Fig 5F: ", nrow(sdr_raw), " raw hits, ",
        n_distinct(sdr_raw$Species), " species")

sdr_hits <- sdr_raw %>%
  mutate(Family = str_remove(Pfam_ID, "\\..*")) %>%
  # Source folder was named C_celerecrescens; the organism is Lacrimispora
  # celerecrescens. Corrected here rather than renaming the input.
  mutate(Species = case_match(Species,
           "C_celerecrescens" ~ "L_celerecrescens", .default = Species))

message("  excluding Pfam: ", paste(SDR_EXCLUDE_PFAM, collapse = ", "),
        " (", sum(sdr_hits$Family %in% SDR_EXCLUDE_PFAM), " hits)")
sdr_hits <- sdr_hits %>% filter(!Family %in% SDR_EXCLUDE_PFAM)

sdr_proteome <- read_tsv(file.path(DATA_DIR, "SDR_analysis", "proteome_lengths.tsv"),
                         show_col_types = FALSE) %>%
  mutate(Species = case_match(Species,
           "C_celerecrescens" ~ "L_celerecrescens", .default = Species))

sdr_counts <- build_counts(sdr_hits, sdr_proteome, "Fig 5F")

p_5F <- tile_heatmap(
  sdr_counts,
  # The original set a steelblue gradient that was silently overridden by
  # this scale; the dead line has been removed.
  fill_scale  = scale_fill_distiller(palette = "Greens", direction = 1),
  title       = "Oxidoreductase Abundance",
  x_lab       = "Pfam Family",
  tile_border = TILE_BORDER_5F,
  title_hjust = TITLE_HJUST_5F
)
print(p_5F)
save_panel(p_5F, sdr_counts, "Figure5F_oxidoreductase_heatmap")

sessionInfo()
