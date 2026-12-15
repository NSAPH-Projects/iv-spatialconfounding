# Fixed inputs for the simulation (US outline, states, reference points,
# spatial surfaces), saved to sim.rds.
# Usage: Rscript preprocessing.R

suppressMessages({
  library(sf)
})
source("funcs.R")

set.seed(20261013)

# ---- Outline and states ----
temp_zip <- tempfile(fileext = ".zip")
download.file("https://www2.census.gov/geo/tiger/GENZ2018/shp/cb_2018_us_state_20m.zip",
              temp_zip, mode = "wb")
unzip(temp_zip, exdir = tempdir())
states_raw <- st_read(file.path(tempdir(), "cb_2018_us_state_20m.shp"), quiet = TRUE)
unlink(temp_zip)

# Drop Alaska, Hawaii, and Puerto Rico; project to km.
states_raw <- states_raw[!states_raw$STATEFP %in% c("02", "15", "72"), ]
outline <- st_make_valid(st_union(st_transform(states_raw, us_crs_km)))
outline <- st_sf(id = 1, geometry = outline)

# ---- Reference points ----
reference_points <- sample_us_points(outline, n_truth_points)
sim <- list(outline = outline, reference_points = reference_points)

# Coordinate function of coordnoise, standardized over the US.
coord_bbox <- unclass(st_bbox(outline))[c("xmin", "ymin", "xmax", "ymax")]
coord_raw <- coord_surface_raw(reference_points, coord_bbox)
sim$coord_u <- list(bbox = coord_bbox, center = mean(coord_raw), scale = sd(coord_raw))

# ---- Surfaces ----
check_points <- reference_points[1:2e5, ]
values_at <- function(surface) eval_surface(surface, check_points)

# First seed >= start whose surface has |r| < tol with every vector in others.
first_uncorrelated <- function(band, start, others, tol = 0.1) {
  for (seed in start + 0:99) {
    surface <- make_band_surface(band, reference_points, seed = seed)
    v <- values_at(surface)
    if (all(abs(vapply(others, function(o) cor(v, o), numeric(1))) < tol)) {
      message(sprintf("band %g-%g km: seed %d", band[1], band[2], seed))
      return(surface)
    }
  }
  stop("No seed found")
}

surfaces <- list(
  medium_conf = make_band_surface(wavelength_bands$medium, reference_points, seed = 202),
  large = make_band_surface(wavelength_bands$large, reference_points, seed = 101)
)
small <- make_band_surface(wavelength_bands$small, reference_points, seed = 301)
sim$surfaces <- surfaces
g_values <- list(large = values_at(surfaces$large), medium_conf = values_at(surfaces$medium_conf),
                 small = values_at(small), coord = coord_surface(sim, check_points))
surfaces$x <- first_uncorrelated(wavelength_bands$x, 203, g_values)
surfaces$large2 <- first_uncorrelated(wavelength_bands$large, 102,
                                      list(g_values$large, values_at(surfaces$x)))
sim$surfaces <- surfaces

# ---- States (mechanism stateJump) ----
states <- states_raw[, c("STATEFP", "NAME")]
states <- st_make_valid(st_transform(states, us_crs_km))
states <- states[order(states$STATEFP), ]
sim$states <- states
set.seed(601)
offsets <- setNames(rnorm(nrow(states)), states$NAME)
sim$jump <- list(offsets = unname(offsets), ref_state = NULL)
chunks <- split(seq_len(nrow(reference_points)), ceiling(seq_len(nrow(reference_points)) / 2e5))
ref_state <- unlist(lapply(chunks, function(i) state_of(sim, reference_points[i, , drop = FALSE])),
                    use.names = FALSE)
raw <- eval_surface(surfaces$large, reference_points) + sim$jump$offsets[ref_state]
sim$jump$ref_state <- ref_state
sim$jump$center <- mean(raw)
sim$jump$scale <- sd(raw)
message(sprintf("stateJump: %d states; offsets account for %.0f%% of Var(G_LS + b)",
                nrow(states), 100 * var(sim$jump$offsets[ref_state]) / var(raw)))

vals <- sapply(c(names(surfaces), "coord", "jump"), function(k) eval_named_surface(sim, k, check_points))
print(round(cor(vals), 2))

saveRDS(sim, "sim.rds")
