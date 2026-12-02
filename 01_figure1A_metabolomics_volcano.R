# =============================================================================
# Figure 1A - untargeted stool metabolomics, Alzheimer's disease vs
# propensity-matched cognitively healthy controls.
#
# Produces : Figure1A_metabolomics_volcano.tiff / .pdf
#            Figure1A_SupportingDataValues.csv
#
# Input    : UNMA-01-22VW DATA TABLES.XLSX
#            NOT distributed with this repository. It contains identifiable
#            clinical metadata collected under IRB docket H00010892 and is
#            available only through the corresponding author. See README.
#
# Analysis : Welch's t test on batch-normalised abundances, with
#            Benjamini-Hochberg correction computed and reported. No
#            metabolite survives correction, so this panel is presented
#            throughout as an exploratory discovery screen against a nominal,
#            explicitly uncorrected threshold of P < 0.05. It is not used to
#            make any claim of statistical significance.
#
#            Note: fold changes are computed in log2 space while the t tests
#            run on the untransformed values. Tests on log2-transformed
#            abundances give a different and more permissive result
#            (11 metabolites at q < 0.05); that analysis is not used here, and
#            the exploratory framing of this panel is what makes the choice
#            immaterial to any conclusion in the paper.
# =============================================================================

library(tidyverse)   # ggplot2, dplyr, purrr, stringr, tidyr
library(readxl)
library(broom)
library(ggrepel)

# purrr::map() is masked whenever the 'maps' package is attached, and the
# symptom is an opaque "Error in map.poly(): database type not supported".
# Every purrr call below is namespace-qualified so this cannot recur.
if ("package:maps" %in% search())
  message("Note: 'maps' is attached and masks purrr::map(); ",
          "purrr calls here are namespace-qualified.")

# ---- Configuration ----------------------------------------------------------
# Point ELAE_DATA_DIR at the directory holding the source workbook, or place
# it in ./data. Nothing is read from outside these paths.
DATA_DIR  <- Sys.getenv("ELAE_DATA_DIR", unset = "data")
DATA_XLSX <- file.path(DATA_DIR, "UNMA-01-22VW DATA TABLES.XLSX")
OUT_DIR   <- "output"

FIG_W_CM <- 8.6     # panel width; JCI's 9-18 cm applies to the assembled figure
FIG_H_CM <- 7.1
FIG_DPI  <- 600

COL_CHC <- "#2166AC"   # blue  - enriched in cHC
COL_AD  <- "#B2182B"   # red   - enriched in AD
COL_MID <- "grey88"

# Labelled on the panel. Note this is substring matching, so "enterolactone"
# also captures "enterolactone sulfate" - which is intended.
LIGNAN_PATTERN <- "enterolactone|enterodiol"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(DATA_XLSX))
  stop("Source workbook not found at ", DATA_XLSX,
       ". Set ELAE_DATA_DIR or see README for data access.")

theme_set(theme_light())

# ---- Import and join --------------------------------------------------------
metabolomics_raw <- read_xlsx(DATA_XLSX, sheet = "Batch-norm Imputed Data")
metadata_raw     <- read_xlsx(DATA_XLSX, sheet = "Sample Meta Data")

metabolomics_raw <- metadata_raw %>%
  dplyr::select(PARENT_SAMPLE_NAME, AD, CDR) %>%
  left_join(metabolomics_raw, by = "PARENT_SAMPLE_NAME") %>%
  mutate(across(c(AD, CDR), as.factor)) %>%
  dplyr::select(where(~ n_distinct(.) > 1))   # drop constant columns

# ---- Log transform (fold changes only) --------------------------------------
# Fold changes are differences in log2 space; the t tests below use the
# untransformed values. See the header note.
num_cols <- metabolomics_raw %>% dplyr::select(where(is.numeric))
if (any(num_cols <= 0, na.rm = TRUE))
  stop("Non-positive abundances present; log2 would return -Inf. ",
       "Check the imputation in the source workbook.")

metabolomics_log <- metabolomics_raw %>%
  purrr::map_if(., is.numeric, log2) %>%
  as_tibble()

# ---- Fold change relative to the control mean -------------------------------
control_mean <- metabolomics_log %>%
  filter(AD == "0") %>%
  summarise_if(is.numeric, mean) %>%
  unlist(use.names = FALSE)

metabolomics_log_rel <- metabolomics_log %>%
  dplyr::select_if(is.numeric) %>%
  purrr::map2(., control_mean, ~ .x - .y) %>%   # subtraction in log space
  bind_cols(dplyr::select(metabolomics_log, AD, CDR), .)

metabolomics_fc <- metabolomics_log_rel %>%
  group_by(AD) %>%
  summarise_if(is.numeric, mean) %>%
  pivot_longer(cols = -AD, names_to = "metabolite",
               values_to = "normalized_control") %>%
  filter(AD == "1")                              # AD group vs the cHC mean

# ---- Welch's t test, then BH ------------------------------------------------
metabolomics_p <- metabolomics_raw %>%
  filter(AD == "0" | AD == "1") %>%
  dplyr::select(-PARENT_SAMPLE_NAME) %>%
  pivot_longer(cols = -c(AD, CDR), names_to = "metabolite",
               values_to = "value") %>%
  group_by(metabolite) %>%
  nest() %>%
  mutate(t_test = purrr::map(data,
            ~ broom::tidy(t.test(value ~ AD, data = .x)))) %>%  # var.equal = FALSE
  unnest(t_test) %>%
  ungroup() %>%        # ESSENTIAL: nest() leaves the frame grouped, and a
                       # grouped p.adjust runs within groups of one row, which
                       # is the identity - q would silently equal p.
  dplyr::select(metabolite, p.value) %>%
  mutate(q.values = p.adjust(p.value, method = "fdr"))

stopifnot(!dplyr::is_grouped_df(metabolomics_p))

message("tests: ",        nrow(metabolomics_p),
        " | raw p<0.05: ", sum(metabolomics_p$p.value  < 0.05),
        " | q<0.05: ",     sum(metabolomics_p$q.values < 0.05),
        " | q<0.10: ",     sum(metabolomics_p$q.values < 0.10))

metabolomics_plot <- metabolomics_fc %>%
  left_join(metabolomics_p, by = "metabolite") %>%
  ungroup() %>%
  mutate(rank_p = rank(p.value, ties.method = "min"),
         direction = case_when(p.value >= 0.05            ~ "ns",
                               normalized_control < 0     ~ "Enriched in cHC",
                               TRUE                       ~ "Enriched in AD"))

# Counts quoted in the Results - read them from here, do not carry forward.
message("nominal P<0.05  enriched in cHC: ",
        sum(metabolomics_plot$direction == "Enriched in cHC"),
        " | enriched in AD: ",
        sum(metabolomics_plot$direction == "Enriched in AD"))

write_csv(metabolomics_plot %>% arrange(p.value),
          file.path(OUT_DIR, "Figure1A_SupportingDataValues.csv"))

# ---- Highlighted metabolites ------------------------------------------------
lignans <- metabolomics_plot %>%
  filter(str_detect(str_to_lower(metabolite), LIGNAN_PATTERN))
if (nrow(lignans) == 0) stop("No lignan metabolite matched LIGNAN_PATTERN.")
message("labelled: ", paste(lignans$metabolite, collapse = ", "))

enl <- metabolomics_plot %>% filter(metabolite == "enterolactone")
if (nrow(enl) == 1)
  message(sprintf("enterolactone: %.2f-fold %s in AD, P = %.4f (rank %d of %d), q = %.3f",
                  2^abs(enl$normalized_control),
                  if (enl$normalized_control < 0) "lower" else "higher",
                  enl$p.value, enl$rank_p, nrow(metabolomics_plot), enl$q.values))

# ---- Plot -------------------------------------------------------------------
fc_lim <- max(abs(metabolomics_plot$normalized_control), na.rm = TRUE)

p_volcano <- ggplot(metabolomics_plot,
                    aes(x = normalized_control, y = -log10(p.value))) +
  geom_vline(xintercept = c(-1, 1), linetype = "dotted", colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey60") +
  annotate("text", x = fc_lim, y = -log10(0.05), label = "nominal P = 0.05",
           hjust = 1.05, vjust = -0.5, size = 2.3, colour = "grey45") +
  geom_point(aes(fill = normalized_control),
             shape = 21, size = 1.8, alpha = 0.55,
             colour = "grey55", stroke = 0.1) +
  geom_point(data = lignans, aes(fill = normalized_control),
             shape = 21, size = 4, alpha = 1, colour = "black", stroke = 0.9) +
  geom_label_repel(data = lignans, aes(label = metabolite),
                   fontface = "bold", size = 2.8,
                   label.padding = unit(0.18, "lines"), label.size = 0.25,
                   segment.size = 0.4, segment.colour = "black",
                   min.segment.length = 0,
                   box.padding = 1.0, point.padding = 0.7,
                   max.overlaps = Inf, seed = 42) +
  scale_fill_gradient2(low = COL_CHC, mid = COL_MID, high = COL_AD,
                       midpoint = 0, limits = c(-fc_lim, fc_lim),
                       name = expression("Log"[2]*"FC")) +
  labs(x = expression("Fold change in AD vs cHC (log"[2]*")"),
       y = expression("-log"[10]*" "*italic(P)*" (uncorrected)")) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.2),
        axis.ticks = element_line(colour = "grey40", linewidth = 0.25),
        axis.text  = element_text(colour = "black"))

print(p_volcano)

for (ext in c(".tiff", ".pdf")) {
  args <- list(filename = file.path(OUT_DIR,
                 paste0("Figure1A_metabolomics_volcano", ext)),
               plot = p_volcano, width = FIG_W_CM, height = FIG_H_CM,
               units = "cm", dpi = FIG_DPI, bg = "white")
  if (ext == ".tiff") args$compression <- "lzw"
  do.call(ggsave, args)
}

sessionInfo()
