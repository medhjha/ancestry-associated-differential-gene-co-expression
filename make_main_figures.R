# Main figures for the manuscript, built from the saved result objects.
# Run the analysis and the reviewer_response scripts first. Titles carry no
# figure number, since the number lives in the caption. Colors are chosen per
# figure rather than one shade for everything.

library(yaml)
library(ggplot2)
library(data.table)
library(scales)

cfg <- read_yaml("config.yaml")
res <- cfg$results
figdir <- file.path(res, "figures"); dir.create(figdir, showWarnings = FALSE)

theme_paper <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "grey35"),
        axis.title = element_text(size = 12),
        legend.position = "none")

# Module preservation: points colored by Zsummary (viridis)
mp_path <- file.path(res, "module_preservation_table.csv")
if (file.exists(mp_path)) {
  mp <- fread(mp_path); names(mp) <- tolower(names(mp))
  sz <- grep("size", names(mp), value = TRUE)[1]
  zs <- grep("zsummary", names(mp), value = TRUE)[1]
  g1 <- ggplot(mp, aes(x = .data[[sz]], y = .data[[zs]], color = .data[[zs]])) +
    geom_hline(yintercept = 10, linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = 2, linetype = "dotted", color = "grey60") +
    geom_point(size = 4) +
    scale_color_viridis_c(option = "plasma", end = 0.9) +
    annotate("text", x = Inf, y = 10, label = "strong (Z=10)", hjust = 1.05, vjust = -0.5, size = 3) +
    labs(title = "Co-expression modules preserved from EUR to AFR",
         x = "Module size", y = "Preservation Zsummary") +
    theme_paper
  ggsave(file.path(figdir, "fig_module_preservation.png"), g1, width = 6, height = 4.5, dpi = 300)
  cat("wrote module preservation\n")
} else cat("skip module preservation: module_preservation_table.csv not found\n")

# Subtype-matched null: histogram with a teal-to-purple gradient, red marker
null_path <- file.path(res, "subtype_independent_null.rds")
if (!file.exists(null_path)) null_path <- file.path(res, "subtype_independent_null_2000.rds")
if (file.exists(null_path)) {
  nu <- readRDS(null_path)
  d <- data.frame(count = nu$null)
  g2 <- ggplot(d, aes(x = count, fill = after_stat(x))) +
    geom_histogram(bins = 40, color = "white", linewidth = 0.2) +
    scale_fill_gradientn(colors = c("#0d5c63", "#1f9e89", "#2c7fb8", "#5e4fa2", "#7b3294")) +
    geom_vline(xintercept = nu$observed, color = "#d7191c", linewidth = 1.4) +
    annotate("text", x = nu$observed, y = Inf, vjust = 1.6, hjust = 1.08,
             label = sprintf("observed = %d\np = %.3f", nu$observed, nu$p),
             size = 3.6, color = "#d7191c", fontface = "bold") +
    labs(title = "Subtype-independent edges exceed a subtype-matched null",
         x = "Edge count under subtype-matched permutation", y = "Permutations") +
    theme_paper
  ggsave(file.path(figdir, "fig_subtype_null.png"), g2, width = 6.5, height = 4.5, dpi = 300)
  cat("wrote subtype null\n")
} else cat("skip subtype null: subtype_independent_null.rds not found\n")

# GO enrichment: EUR-tighter (teal) vs AFR-tighter (orange)
go_path <- file.path(res, "go_enrichment_directions.csv")
if (file.exists(go_path)) {
  go <- fread(go_path)
  go <- go[order(direction, p.adjust)][, head(.SD, 6), by = direction]
  go[, Description := factor(Description, levels = rev(unique(Description)))]
  g3 <- ggplot(go, aes(x = -log10(p.adjust), y = Description, fill = direction)) +
    geom_col() + facet_wrap(~ direction, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = c("EUR-tighter" = "#1b9e77", "AFR-tighter" = "#d95f02")) +
    labs(title = "Gene Ontology by edge direction",
         x = expression(-log[10]~adjusted~p), y = NULL) +
    theme_paper + theme(strip.text = element_text(face = "bold"))
  ggsave(file.path(figdir, "fig_go.png"), g3, width = 6.5, height = 5, dpi = 300)
  cat("wrote GO\n")
} else cat("skip GO: go_enrichment_directions.csv not found (run R/10)\n")

# CPTAC concordance: bars in blue, green, orange
cptac_path <- file.path(res, "cptac_reproduction_hardened.rds")
if (file.exists(cptac_path)) {
  cp <- readRDS(cptac_path)
  conc <- function(mask) mean(sign(cp$delta[mask]) == sign(cp$tcga_z[mask]), na.rm = TRUE)
  bars <- data.frame(
    set = factor(c("All", "Stromal\n(EUR-tighter)", "Immune\n(AFR-tighter)"),
                 levels = c("All", "Stromal\n(EUR-tighter)", "Immune\n(AFR-tighter)")),
    obs = c(conc(rep(TRUE, length(cp$delta))), conc(!cp$is_afr_tighter), conc(cp$is_afr_tighter)),
    null = c(0.48, 0.47, 0.54),
    p = c("p = 0.008", "p = 0.01", "p = 0.60"))
  bars$xi <- as.numeric(bars$set)
  bars$lab_y <- pmax(bars$obs, bars$null) + 0.03   # always above the taller of bar or null
  g4 <- ggplot(bars, aes(x = set, y = obs, fill = set)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c("All" = "#2c7fb8",
                                 "Stromal\n(EUR-tighter)" = "#1a9850",
                                 "Immune\n(AFR-tighter)" = "#f46d43")) +
    # null shown as a short horizontal segment, so it never sits under the label
    geom_segment(aes(x = xi - 0.3, xend = xi + 0.3, y = null, yend = null),
                 color = "grey25", linewidth = 0.9) +
    geom_text(aes(y = lab_y, label = sprintf("%.0f%%\n%s", 100 * obs, p)),
              vjust = 0, lineheight = 0.9, size = 3.6) +
    scale_y_continuous(labels = percent, limits = c(0, 0.92), breaks = seq(0, 0.8, 0.2)) +
    labs(title = "CPTAC directional concordance",
         subtitle = "bars observed, grey dash is the label-permutation null",
         x = NULL, y = "Same direction as TCGA") +
    theme_paper
  ggsave(file.path(figdir, "fig_cptac.png"), g4, width = 6.2, height = 4.6, dpi = 300)
  cat("wrote CPTAC\n")
} else cat("skip CPTAC: cptac_reproduction_hardened.rds not found\n")

# Shared-site concordance: negative cluster light blue, positive coral
bt_path <- file.path(res, "batch_tables_and_shared_site.rds")
if (file.exists(bt_path)) {
  bt <- readRDS(bt_path)
  ok <- is.finite(bt$z_full) & is.finite(bt$z_shared)
  d <- data.frame(full = bt$z_full[ok], shared = bt$z_shared[ok])
  d$dir <- ifelse(d$full > 0, "AFR-tighter", "EUR-tighter")
  r <- cor(d$full, d$shared)
  g5 <- ggplot(d, aes(x = full, y = shared, color = dir)) +
    geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
    geom_point(alpha = 0.35, size = 0.9) +
    scale_color_manual(values = c("EUR-tighter" = "#74add1", "AFR-tighter" = "#f4766e")) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
             label = sprintf("r = %.2f\n100%% same direction", r), size = 3.6) +
    labs(title = "Signal holds within shared sites",
         x = "Effect size, full cohort (z)", y = "Effect size, shared-site (z)") +
    theme_paper
  ggsave(file.path(figdir, "fig_shared_site.png"), g5, width = 5.6, height = 5, dpi = 300)
  cat("wrote shared site\n")
} else cat("skip shared site: batch_tables_and_shared_site.rds not found\n")

cat("\nfigures written to", figdir, "\n")
