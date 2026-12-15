# Shared settings and helpers for 1_fit_nuisance.R (stage 1) and
# 2_estimate.R (stage 2). Sourced by both, from data_application/.

base_path <- ".." # Path to this repository
source(file.path(base_path, "R", "basis_construction.R"))
source(file.path(base_path, "R", "truncated_effect.R"))
source(file.path(base_path, "R", "basis_selection.R"))

# ---- Analysis settings (Section 6 and Supplementary Section 5) ---------------
cutoffs <- 6:12
# Reference k_0: the smallest adjustment set B_c whose exposure R^2 is at
# least tau (k_0 = m - n_ac0).
r2_reference <- 0.5
selection_seed <- 12001L
n_grid <- 25L
# SL.earth is left out of the library in the data application because some
# fits with it were unstable (Supplementary Section 5).
sl_library <- c("SL.gam", "SL.glm", "SL.mean", "SL.glm.interaction")

basis_run_tag <- "k50_allzip_knn"
preprocessed_dir <- file.path(base_path, "data_application", "preprocessed")
# Saved nuisance fits (unit-level predictions: keep inside ReD).
cache_dir <- file.path(base_path, "data_application", "nuisance_cache")

load_application_data <- function() {
  prep <- readRDS(file.path(preprocessed_dir,
                            paste0("preprocessed_analysis_and_bases_", basis_run_tag, ".rds")))
  d <- list(
    y = as.numeric(prep$y), a = as.numeric(prep$a),
    x = as.matrix(prep$xmat), covs = as.matrix(prep$covs),
    coords = cbind(lon = as.numeric(prep$lon_n), lat = as.numeric(prep$lat_n)),
    bases = list("IV-TPS" = as.matrix(prep$B_tps), "IV-GL" = as.matrix(prep$B_gl))
  )
  validate_ordered_basis(d$bases[["IV-TPS"]], prep$roughness_tps)
  validate_ordered_basis(d$bases[["IV-GL"]], prep$roughness_gl)
  d$n <- length(d$y)
  d
}

# n_ac0: the smallest adjustment set whose exposure R^2 reaches r2_reference
# (as in select_basis_dimension_maxt()).
reference_n_ac <- function(B, a) {
  r2 <- exposure_r2_curve(B, a)
  reached <- which(r2 >= r2_reference)
  as.integer(if (length(reached)) reached[1L] else ncol(B))
}

usual_grid <- function(cutoff) seq(cutoff - 1, cutoff + 1, length.out = n_grid)

# One fit: list(cutoff, adjustment, method, n_ac). adjustment is "oracle" for
# the oracle (all covariates) and "with_covariates" otherwise; n_ac is NA
# except for IV-TPS / IV-GL.
fit_label <- function(f) {
  paste0("cutoff ", f$cutoff, ", ", f$method, if (!is.na(f$n_ac)) paste0(", n_ac ", f$n_ac))
}

fit_path <- function(f) {
  id <- gsub("[^A-Za-z0-9]+", "_", paste(f$method, f$adjustment, if (is.na(f$n_ac)) "" else paste0("nac", f$n_ac)))
  file.path(cache_dir, paste0("c", f$cutoff), paste0(sub("_$", "", id), ".rds"))
}

# Adjustment matrix of one fit: all covariates (oracle), the measured
# covariates x (baseline), x and the coordinates (spatial coordinates), or
# A_c(n_ac) and x (IV-TPS / IV-GL).
fit_covariates <- function(dat, f) {
  if (f$method == "Oracle") return(dat$covs)
  x <- dat$x
  switch(f$method,
    "Baseline" = x,
    "Spatial coordinates" = cbind(x[, apply(x, 2L, stats::var) > 0, drop = FALSE], dat$coords),
    cbind(Ac = project_Ac_full(dat$bases[[f$method]], dat$a, f$n_ac)$Ac, x))
}

# Fits the nuisance models on the window A >= c - 1 and saves what the
# estimator needs. No density floor is applied here: it is set in stage 2.
fit_and_save_nuisance <- function(dat, f, path) {
  above <- dat$a >= f$cutoff - 1
  w <- .name_adjustment_matrix(fit_covariates(dat, f))
  set.seed(selection_seed)
  nu <- estimate_nuisance_superlearner_full(
    y = dat$y[above], a = dat$a[above], w = w[above, , drop = FALSE],
    a_grid = usual_grid(f$cutoff), sl_library = sl_library, density_trim = 0)
  ce <- environment(nu$residual_cdf)   # approxfun's knots, so no fitting environment is saved
  out <- list(
    exposure_mean = nu$exposure_mean, exposure_sd = nu$exposure_sd,
    cdf_knots = list(x = ce$x, y = ce$y),
    pihat_raw = nu$pihat_raw, pihat_grid = nu$pihat_grid,
    muhat = nu$muhat, muhat_grid = nu$muhat_grid,
    a_grid = usual_grid(f$cutoff), n = dat$n, n_window = sum(above), sum_a = sum(dat$a),
    fit = f)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(out, tmp)
  file.rename(tmp, path)               # a crash mid-write never leaves a partial file
  invisible(path)
}

# A nuisance_estimator for estimate_truncated_effect_full() that returns a
# saved fit, with the density floored at its density_trim quantile.
cached_nuisance <- function(nu) {
  residual_cdf <- stats::approxfun(nu$cdf_knots$x, nu$cdf_knots$y, yleft = 0, yright = 1)
  function(y, a, w, a_grid, density_trim, ...) {
    if (!isTRUE(all.equal(a_grid, nu$a_grid))) stop("Grid differs from the saved fit.")
    if (length(a) != length(nu$pihat_raw)) stop("Saved fit does not match these data.")
    floor <- max(as.numeric(stats::quantile(nu$pihat_raw, density_trim, names = FALSE)), .Machine$double.eps)
    list(exposure_mean = nu$exposure_mean, exposure_sd = nu$exposure_sd,
         residual_cdf = residual_cdf,
         pihat = pmax(nu$pihat_raw, floor), pihat_raw = nu$pihat_raw,
         pihat_grid = nu$pihat_grid, muhat = nu$muhat, muhat_grid = nu$muhat_grid,
         density_floor = floor)
  }
}
