##### Alpha and beta diversity, AD vs cognitively healthy control (cHC) #####
# Rebuilt from ELAE67-05_shannon_diversity.R
# Outputs two panels for Figure 6:
#   Fig6A   Shannon diversity (alpha)
#   Fig6B   PCoA of Bray-Curtis distance (beta) with PERMANOVA
#   FigS5A  Simpson index
#   FigS5B  Observed species richness

# Load packages -------------------------------------------------------------
library(vegan)        # diversity, vegdist, adonis2, betadisper
library(ggplot2)
library(dplyr)
library(readxl)
library(tibble)

# ---- Paths ----------------------------------------------------------------
# Inputs resolve under ELAE_DATA_DIR (default ./data); outputs under ./output.
DATA_DIR  <- Sys.getenv("ELAE_DATA_DIR", unset = "data")
OUT_DIR   <- "output"
TABLE_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR   <- file.path(OUT_DIR, "figures")

METAPHLAN_TSV  <- file.path(DATA_DIR, "20260213_metaphlan.tsv")
METADATA_XLSX  <- file.path(DATA_DIR, "UNMA-01-22VW DATA TABLES.XLSX")
METADATA_SHEET <- "Sample Meta Data maaslin"

N_PERM   <- 9999     # report this number in Methods
SEED     <- 42
FIG_DPI  <- 600

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR,   recursive = TRUE, showWarnings = FALSE)
for (f in c(METAPHLAN_TSV, METADATA_XLSX))
  if (!file.exists(f)) stop("Input not found: ", f, " (set ELAE_DATA_DIR)")

# Save every panel as both vector PDF and 600 dpi TIFF.
save_panel <- function(p, stem, w, h) {
  ggsave(file.path(FIG_DIR, paste0(stem, ".pdf")), p, width = w, height = h,
         units = "in", device = cairo_pdf, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(stem, ".tiff")), p, width = w, height = h,
         units = "in", dpi = FIG_DPI, compression = "lzw", bg = "white")
}

# ---- Shared style ---------------------------------------------------------
# Matches the rest of the manuscript: blue = less affected, red = more affected.
group_colors <- c("cHC" = "#2166AC",
                  "AD"  = "#B2182B")

theme_ms <- function() {
  theme_classic(base_size = 14, base_family = "Arial") +
    theme(
      axis.title      = element_text(size = 14, family = "Arial"),
      axis.text       = element_text(size = 12, family = "Arial", colour = "black"),
      axis.line       = element_line(linewidth = 0.3),
      axis.ticks      = element_line(linewidth = 0.3),
      legend.position = "none",
      plot.margin     = margin(2, 2, 2, 2)
    )
}
lab_size <- 12 / .pt   # 12 pt annotation text

# ---- 1. Import ------------------------------------------------------------
metaphlan <- read.table(METAPHLAN_TSV, header = TRUE, sep = "\t",
                        row.names = 1, check.names = FALSE)
colnames(metaphlan) <- gsub("_mph", "", colnames(metaphlan))

samples <- read_excel(METADATA_XLSX, sheet = METADATA_SHEET) %>%
  dplyr::rename(Sample = CLIENT_SAMPLE_ID)

stopifnot("GROUP_ID" %in% names(samples))

# Species rows only, dropping strain-level rows
metaphlan_species <- metaphlan[grep("s__", rownames(metaphlan)), ]
metaphlan_species <- metaphlan_species[grep("t__", rownames(metaphlan_species),
                                            invert = TRUE), ]

# Samples as rows, species as columns
mat <- as.data.frame(t(metaphlan_species))
mat[] <- lapply(mat, as.numeric)
mat[is.na(mat)] <- 0

# MetaPhlAn returns percentages; convert to proportions summing to 1
mat <- sweep(mat, 1, rowSums(mat), "/")
mat <- mat[rowSums(mat, na.rm = TRUE) > 0, , drop = FALSE]

# ---- 2. Group assignment --------------------------------------------------
meta <- tibble(Sample = rownames(mat)) %>%
  left_join(samples, by = "Sample") %>%
  mutate(gid   = tolower(trimws(as.character(GROUP_ID))),
         Group = factor(case_when(
                   startsWith(gid, "control") ~ "cHC",
                   startsWith(gid, "alzheim") ~ "AD",
                   TRUE                       ~ NA_character_),
                 levels = c("cHC", "AD")))

# Report anything GROUP_ID contained that did not map, so samples are never
# dropped silently.
unmatched <- unique(meta$gid[is.na(meta$Group) & !is.na(meta$gid)])
if (length(unmatched)) {
  warning("unmapped GROUP_ID values: ", paste(unmatched, collapse = ", "))
}
message("samples with no metadata match: ", sum(is.na(meta$gid)))

keep <- !is.na(meta$Group)
mat  <- mat[keep, , drop = FALSE]
meta <- meta[keep, ]
stopifnot(identical(rownames(mat), meta$Sample))   # order must match for adonis2

message("samples: ", nrow(mat),
        "  (cHC = ", sum(meta$Group == "cHC"),
        ", AD = ",   sum(meta$Group == "AD"), ")")

# ---- 3. Alpha diversity ---------------------------------------------------
alpha_div <- meta %>%
  mutate(Shannon  = diversity(mat, index = "shannon"),
         Simpson  = diversity(mat, index = "simpson"),
         Observed = specnumber(mat))

write.csv(alpha_div, file.path(TABLE_DIR, "Figure6A_alpha_diversity_values.csv"),
          row.names = FALSE)

# One builder for all three indices so Shannon (main figure) and Simpson /
# observed richness (supplement) are styled identically.
alpha_tests <- list()
alpha_panel <- function(index, y_label, stem) {
  v  <- alpha_div[[index]]
  wt <- wilcox.test(v ~ alpha_div$Group)

  # Median (IQR) per group, for quoting in the results text
  summ <- alpha_div %>%
    group_by(Group) %>%
    summarise(median = median(.data[[index]]),
              q1     = quantile(.data[[index]], 0.25),
              q3     = quantile(.data[[index]], 0.75),
              n      = dplyr::n(), .groups = "drop")

  message("\n", index)
  for (i in seq_len(nrow(summ))) {
    message(sprintf("  %-4s n = %2d   median %.3f (IQR %.3f-%.3f)",
                    summ$Group[i], summ$n[i], summ$median[i],
                    summ$q1[i], summ$q3[i]))
  }
  message(sprintf("  Mann-Whitney P = %.4f", wt$p.value))

  p <- ggplot(alpha_div, aes(x = Group, y = .data[[index]], fill = Group)) +
    geom_violin(alpha = 0.7, linewidth = 0.3, trim = TRUE) +
    geom_jitter(width = 0.12, size = 1.2, stroke = 0, colour = "black") +
    annotate("text", x = 1.5, y = Inf,
             label = paste0("P = ", formatC(wt$p.value, format = "f", digits = 4)),
             vjust = 1.3, size = lab_size, family = "Arial") +
    scale_fill_manual(values = group_colors) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = NULL, y = y_label) +
    theme_ms()

  save_panel(p, stem, w = 2.25, h = 2.0)
  alpha_tests[[index]] <<- data.frame(Index = index, Test = "Mann-Whitney",
                                      W = unname(wt$statistic), P = wt$p.value)
  invisible(p)
}

message("\n--- alpha diversity, cHC vs AD ---")
alpha_panel("Shannon",  "Shannon Diversity", "Figure6A_shannon")
# Simpson and observed richness are Supplemental Figure 5A and 5B; only
# Shannon appears in Figure 6A.
alpha_panel("Simpson",  "Simpson Index",     "SupplementalFigure5A_simpson")
alpha_panel("Observed", "Observed Species",  "SupplementalFigure5B_richness")
write.csv(do.call(rbind, alpha_tests),
          file.path(TABLE_DIR, "Figure6A_alpha_diversity_tests.csv"),
          row.names = FALSE)

# ---- 4. Beta diversity ----------------------------------------------------
# Bray-Curtis is the convention for MetaPhlAn relative abundances. An
# Aitchison (CLR + Euclidean) alternative is given at the bottom.
set.seed(SEED)
bc <- vegdist(mat, method = "bray")

# PERMANOVA: does community composition differ by group?
pmv <- adonis2(bc ~ Group, data = meta, permutations = N_PERM, by = "terms")
print(pmv)

# Dispersion check. A significant PERMANOVA can reflect unequal within-group
# spread rather than different centroids, so this must be reported alongside.
bd      <- betadisper(bc, meta$Group)
bd_test <- permutest(bd, permutations = N_PERM)
print(bd_test)

# PCoA
pco     <- cmdscale(bc, k = 2, eig = TRUE)
var_exp <- round(100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0]), 1)

r2_val  <- pmv$R2[1]
p_val   <- pmv$`Pr(>F)`[1]

message("\n--- numbers for the figure legend ---")
message("PERMANOVA: R2 = ", formatC(r2_val, format = "f", digits = 4),
        ", P = ",            formatC(p_val,  format = "f", digits = 4),
        "  (", formatC(100 * r2_val, format = "f", digits = 1),
        "% of compositional variance)")
message("betadisper dispersion: P = ",
        formatC(bd_test$tab$`Pr(>F)`[1], format = "f", digits = 4))
message("PCo1 = ", var_exp[1], "%, PCo2 = ", var_exp[2], "%\n")

pcoa_df <- data.frame(PC1 = pco$points[, 1],
                      PC2 = pco$points[, 2],
                      Group = meta$Group)
write.csv(pcoa_df, file.path(TABLE_DIR, "Figure6B_pcoa_values.csv"),
          row.names = FALSE)

# Beta-diversity statistics, for the legend and the Supporting Data Values.
write.csv(data.frame(
  Statistic = c("PERMANOVA R2", "PERMANOVA P", "betadisper P",
                "PCo1 variance explained (%)", "PCo2 variance explained (%)",
                "permutations"),
  Value = c(r2_val, p_val, bd_test$tab$`Pr(>F)`[1],
            var_exp[1], var_exp[2], N_PERM)),
  file.path(TABLE_DIR, "Figure6B_beta_diversity_stats.csv"), row.names = FALSE)

# Statistics are reported in the figure legend rather than on the panel;
# the values are printed to the console above.
p_beta_plot <- ggplot(pcoa_df, aes(PC1, PC2, colour = Group, fill = Group)) +
  stat_ellipse(type = "t", level = 0.95, linewidth = 0.4, show.legend = FALSE) +
  geom_point(size = 1.4, stroke = 0, alpha = 0.85) +
  scale_colour_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  labs(x = paste0("PCo1 (", var_exp[1], "%)"),
       y = paste0("PCo2 (", var_exp[2], "%)")) +
  coord_equal() +
  theme_ms() +
  theme(legend.position = c(0.98, 0.02),
        legend.justification = c(1, 0),
        legend.title = element_blank(),
        legend.text  = element_text(size = 12, family = "Arial"),
        legend.key.size = unit(3, "mm"),
        legend.background = element_blank())

save_panel(p_beta_plot, "Figure6B_pcoa_bray", w = 2.6, h = 2.3)

# ---- 5. Aitchison alternative (compositionally aware) ----------------------
# Uncomment to run. Relative abundances are compositional; a CLR transform
# with a small pseudocount is the standard alternative to Bray-Curtis.
# pseudo   <- min(mat[mat > 0]) / 2
# clr      <- t(apply(mat + pseudo, 1, function(x) log(x) - mean(log(x))))
# ait      <- dist(clr, method = "euclidean")
# print(adonis2(ait ~ Group, data = meta, permutations = 9999))
# print(permutest(betadisper(ait, meta$Group), permutations = 9999))

sessionInfo()
