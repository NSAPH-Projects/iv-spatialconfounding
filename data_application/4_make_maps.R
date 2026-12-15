# Maps of the exposure and its estimated instrumental and non-instrumental
# variation at the k selected for cutoff 8 ug/m3 (Figure 3).
# Usage: Rscript 4_make_maps.R

suppressMessages({
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(gridExtra)
})

# -----------------------------------------------------------------------------
# Paths (run from data_application/, after 0_preprocessing.R)
# -----------------------------------------------------------------------------
base_path <- ".." # Path to this repository
basis_run_tag <- "k50_allzip_knn"
data_dir <- file.path(base_path, "data_application", "preprocessed")
preprocessed_path <- file.path(data_dir, paste0("preprocessed_analysis_and_bases_", basis_run_tag, ".rds"))
map_path <- file.path(data_dir, paste0("basis_map_geometry_", basis_run_tag, ".rds"))
images_dir <- file.path(base_path, "data_application", "images")
dir.create(images_dir, recursive = TRUE, showWarnings = FALSE)

# k selected at cutoff 8 ug/m3 with covariates (results/main_results.csv).
k_shown <- c("IV-TPS" = 48L, "IV-GL" = 44L)

# -----------------------------------------------------------------------------
# Shared style
# -----------------------------------------------------------------------------
fig_width <- 6.5
base_size <- 10
ug_m3 <- expression(mu * g / m^3)

save_both <- function(plot, name, height) {
  ggsave(file.path(images_dir, paste0(name, ".pdf")), plot, width = fig_width,
         height = height, device = cairo_pdf, bg = "white")
  ggsave(file.path(images_dir, paste0(name, ".png")), plot, width = fig_width,
         height = height, dpi = 600, bg = "white")
  message("Wrote ", file.path(images_dir, name), ".{pdf,png}")
}

prep <- readRDS(preprocessed_path)
map_sf <- readRDS(map_path)
stopifnot(identical(as.character(map_sf$ZIP), as.character(prep$zip)))
a <- as.numeric(prep$a)

# Number of larger-scale columns in B_c at the shown k (k = m - n_ac).
n_ac_shown <- function(B, basis_name) ncol(B) - k_shown[[basis_name]]
decompose <- function(B, n_ac) {
  Bc <- as.matrix(B)[, seq_len(n_ac), drop = FALSE]  # orthonormal columns
  Ac <- as.numeric(Bc %*% crossprod(Bc, a))
  list(Ac = Ac, Auc = a - Ac)
}
tps <- decompose(prep$B_tps, n_ac_shown(prep$B_tps, "IV-TPS"))
gl <- decompose(prep$B_gl, n_ac_shown(prep$B_gl, "IV-GL"))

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
