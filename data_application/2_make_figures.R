# Figures for the data application (main-text Figures 3 and 4), drawn at print
# size in the same style as the simulation figures (simulation/plot_combined.R):
# theme_classic, base text size 10pt, 6.5in wide (Biometrika text width is
# 35pc = 5.8in, so text prints at about 8-9pt). Each figure is written as a
# vector PDF and a 600 dpi PNG.
#
# Reads only saved outputs, so nothing is refit:
#   - 0_preprocessing.R: the modelling bundle (exposure and spatial bases) and
#     the map geometry (same row order);
#   - 1_run_analysis.R: oracle, baseline, spatial coordinates and selected
#     results.
#
#   Figure 3  exposure_decomposition_maps_print.{pdf,png}: A, and the estimated
#             A_uc and A_c for the k selected at map_cutoff (with covariates).
#   Figure 4  selected_estimates_across_cutoffs_print.{pdf,png}: estimates with
#             covariates, as 100 (psi - 1).

suppressMessages({
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(gridExtra)
})

# -----------------------------------------------------------------------------
# Paths (run from data_application/, after 0_preprocessing.R and 1_run_analysis.R)
# -----------------------------------------------------------------------------
base_path <- ".." # Path to this repository
basis_run_tag <- "k50_allzip_knn"
data_dir <- file.path(base_path, "data_application", "preprocessed")
preprocessed_path <- file.path(data_dir, paste0("preprocessed_analysis_and_bases_", basis_run_tag, ".rds"))
map_path <- file.path(data_dir, paste0("basis_map_geometry_", basis_run_tag, ".rds"))
output_dir <- file.path(base_path, "data_application", "results", "full_sample_basis_selection")
images_dir <- file.path(base_path, "data_application", "images")
dir.create(images_dir, recursive = TRUE, showWarnings = FALSE)

map_cutoff <- 8          # cutoff whose selected k is shown in Figure 3
adjustment_shown <- "with_covariates"

# -----------------------------------------------------------------------------
# Shared style
# -----------------------------------------------------------------------------
fig_width <- 6.5
base_size <- 10
theme_paper <- theme_classic(base_size = base_size) +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = base_size - 1),
        plot.title = element_text(size = base_size - 1, hjust = 0.5))
ug_m3 <- expression(mu * g / m^3)

save_both <- function(plot, name, height) {
  ggsave(file.path(images_dir, paste0(name, ".pdf")), plot, width = fig_width,
         height = height, device = cairo_pdf, bg = "white")
  ggsave(file.path(images_dir, paste0(name, ".png")), plot, width = fig_width,
         height = height, dpi = 600, bg = "white")
  message("Wrote ", file.path(images_dir, name), ".{pdf,png}")
}

# -----------------------------------------------------------------------------
# Results
# -----------------------------------------------------------------------------
selected_results <- read.csv(file.path(output_dir, "selected_results.csv"))
oracle_results <- read.csv(file.path(output_dir, "oracle_results.csv"))
baseline_results <- read.csv(file.path(output_dir, "baseline_results.csv"))
spatialcoord_results <- read.csv(file.path(output_dir, "spatialcoord_results.csv"))

# -----------------------------------------------------------------------------
# Figure 4: estimates across cutoffs
# -----------------------------------------------------------------------------
method_levels <- c("Oracle", "Baseline", "Spatial coordinates", "IV-TPS", "IV-GL")
across_cutoff_data <- bind_rows(
  transmute(oracle_results, cutoff, method = "Oracle", psi, ci_lower, ci_upper),
  baseline_results %>% filter(adjustment == adjustment_shown) %>%
    transmute(cutoff, method = "Baseline", psi, ci_lower, ci_upper),
  spatialcoord_results %>% filter(adjustment == adjustment_shown) %>%
    transmute(cutoff, method = "Spatial coordinates", psi, ci_lower, ci_upper),
  selected_results %>% filter(adjustment == adjustment_shown) %>%
    transmute(cutoff, method = basis, psi, ci_lower, ci_upper)
) %>%
  mutate(method = factor(sub("IV-GraphLaplacian", "IV-GL", method), levels = method_levels),
         percent_change = 100 * (psi - 1),
         percent_lower = 100 * (ci_lower - 1),
         percent_upper = 100 * (ci_upper - 1)) %>%
  filter(is.finite(percent_change), is.finite(percent_lower), is.finite(percent_upper))

# Methods are told apart by colour (legend on top) rather than by 35 rotated
# axis labels. IV-TPS and IV-GL use the blue/orange of the simulation figure.
method_colours <- c("Oracle" = "forestgreen", "Baseline" = "red3",
                    "Spatial coordinates" = "grey45", "IV-TPS" = "#3182BD",
                    "IV-GL" = "#E6550D")
estimates_plot <- ggplot(across_cutoff_data,
                         aes(method, percent_change, ymin = percent_lower,
                             ymax = percent_upper, colour = method)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
  geom_errorbar(width = 0.3, linewidth = 0.4) +
  geom_point(size = 1.3) +
  facet_grid(~ cutoff, labeller = label_bquote(cols = .(cutoff) ~ mu * plain(g) / plain(m)^3)) +
  scale_colour_manual(values = method_colours, name = NULL) +
  labs(x = NULL, y = "Change in mortality rate (%)") +
  theme_paper +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.spacing.x = unit(0.4, "lines"),
        legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"))
save_both(estimates_plot, "selected_estimates_across_cutoffs_print", height = 2.6)

# -----------------------------------------------------------------------------
# Figure 3: exposure decomposition maps
# -----------------------------------------------------------------------------
prep <- readRDS(preprocessed_path)
map_sf <- readRDS(map_path)
stopifnot(identical(as.character(map_sf$ZIP), as.character(prep$zip)))
a <- as.numeric(prep$a)

# Number of larger-scale columns in B_c at the selected k (k = m - n_ac).
selected_n_ac <- function(basis_name) {
  row <- filter(selected_results, cutoff == map_cutoff, adjustment == adjustment_shown,
                basis == basis_name)
  stopifnot(nrow(row) == 1L)
  message(basis_name, ": k = ", row$selected_n_uc, " (n_ac = ", row$selected_n_ac, ")")
  row$selected_n_ac
}
decompose <- function(B, n_ac) {
  Bc <- as.matrix(B)[, seq_len(n_ac), drop = FALSE]  # orthonormal columns
  Ac <- as.numeric(Bc %*% crossprod(Bc, a))
  list(Ac = Ac, Auc = a - Ac)
}
tps <- decompose(prep$B_tps, selected_n_ac("IV-TPS"))
gl <- decompose(prep$B_gl, selected_n_ac("IV-GraphLaplacian"))

plot_sf <- sf::st_transform(map_sf, crs = 4326)
plot_sf$A <- a
plot_sf$Auc_TPS <- tps$Auc
plot_sf$Ac_TPS <- tps$Ac
plot_sf$Auc_GL <- gl$Auc
plot_sf$Ac_GL <- gl$Ac

map_panel <- function(variable, title) {
  ggplot(plot_sf) +
    geom_sf(aes(fill = .data[[variable]], colour = .data[[variable]]), size = 0.05, linewidth = 0) +
    scale_fill_viridis_c(name = ug_m3, breaks = scales::breaks_pretty(n = 3),
                         guide = guide_colourbar(title.position = "right", title.vjust = 0.9)) +
    scale_colour_viridis_c(guide = "none") +
    coord_sf(xlim = c(-125, -66), ylim = c(24, 50), expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = base_size) +
    theme(plot.title = element_text(size = base_size - 1, hjust = 0.5),
          legend.position = "bottom",
          legend.title = element_text(size = base_size - 3),
          legend.text = element_text(size = base_size - 3),
          legend.key.width = unit(0.22, "in"), legend.key.height = unit(0.06, "in"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(2, 4, 2, 4))
}
maps <- list(
  map_panel("A", expression(paste(PM[2.5], " exposure ", A, ", 2001-2010"))),
  map_panel("Auc_TPS", expression(paste(A[uc], ", thin plate spline basis"))),
  map_panel("Auc_GL", expression(paste(A[uc], ", graph Laplacian basis"))),
  map_panel("Ac_TPS", expression(paste(A[c], ", thin plate spline basis"))),
  map_panel("Ac_GL", expression(paste(A[c], ", graph Laplacian basis")))
)
maps_plot <- arrangeGrob(grobs = maps, layout_matrix = rbind(c(1, 2, 4), c(1, 3, 5)))
save_both(maps_plot, "exposure_decomposition_maps_print", height = 2.9)
