# Data-generating process and estimators for the simulation. The graph is
#   S -> X, S -> U, X -> A_uc, (X, U) -> A_c, A = A_c + A_uc, (X, A, U) -> Y,
# with S drawn uniformly over the contiguous US and
#   X    = 0.6 F(S) + 0.8 eta
#   U    = G(S)                      (G depends on the mechanism)
#   A_c  = U + 0.3 X + 0.5 nu
#   A_uc = 0.3 X + eps
#   Y    = mu(A, X, U) + N(0, 1)     (noiseless_y())
# where eta, nu, eps are iid N(0, 1). Mechanisms:
#   LS          G large-scale (1200-2500 km)
#   MS          G medium-scale (800-1500 km)
#   twoU        two large-scale confounders, A_c = 0.7 U1 + 0.7 U2 + 0.3 X + 0.5 nu
#   coordnoise  G a smooth function of the coordinates
#   stateJump   G = LS surface plus a fixed N(0, 1) offset per state

# CONUS Albers equal-area, in km.
us_crs_km <- "+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +datum=NAD83 +units=km"

n_truth_points <- 2e6

# Wavelength bands (km) of the cosine-wave surfaces (preprocessing.R).
wavelength_bands <- list(
  large = c(1200, 2500),   # G in LS and stateJump, U1 and U2 in twoU
  medium = c(800, 1500),   # G in MS
  x = c(500, 1500),        # F, the spatial part of X
  small = c(200, 500)      # used only in the seed rule for F (preprocessing.R)
)

# Which fixed surface plays G in each mechanism (names in sim$surfaces).
scenarios <- list(
  LS = list(u = "large"),
  MS = list(u = "medium_conf"),
  twoU = list(u = c("large", "large2")),
  coordnoise = list(u = "coord"),
  stateJump = list(u = "jump")
)
scenario_names <- names(scenarios)

# ---- Locations ----

# Uniform points inside the outline, by rejection from its bounding box.
sample_us_points <- function(outline, n) {
  bb <- sf::st_bbox(outline)
  out <- matrix(numeric(0), 0, 2)
  while (nrow(out) < n) {
    m <- ceiling(1.8 * (n - nrow(out))) + 100L
    cand <- cbind(runif(m, bb["xmin"], bb["xmax"]), runif(m, bb["ymin"], bb["ymax"]))
    pts <- sf::st_as_sf(as.data.frame(cand), coords = c(1, 2), crs = sf::st_crs(outline))
    keep <- lengths(sf::st_intersects(pts, outline)) > 0
    out <- rbind(out, cand[keep, , drop = FALSE])
  }
  out <- out[seq_len(n), , drop = FALSE]
  colnames(out) <- c("x", "y")
  out
}

# ---- Surfaces ----

# Sum of n_waves cosines with random directions and phases; wavelengths are
# log-uniform within band (km). Standardized over the reference sample.
make_band_surface <- function(band, reference_points, n_waves = 30L, seed) {
  set.seed(seed)
  wavelength <- exp(runif(n_waves, log(band[1]), log(band[2])))
  angle <- runif(n_waves, 0, 2 * pi)
  surface <- list(
    omega = cbind(cos(angle), sin(angle)) / wavelength,
    phase = runif(n_waves, 0, 2 * pi),
    center = 0,
    scale = 1
  )
  ref <- eval_surface(surface, reference_points)
  surface$center <- mean(ref)
  surface$scale <- sd(ref)
  surface
}

eval_surface <- function(surface, points, chunk = 2e5) {
  n <- nrow(points)
  out <- numeric(n)
  for (start in seq(1L, n, by = chunk)) {
    idx <- start:min(n, start + chunk - 1L)
    arg <- 2 * pi * points[idx, , drop = FALSE] %*% t(surface$omega)
    arg <- sweep(arg, 2L, surface$phase, `+`)
    out[idx] <- rowSums(cos(arg))
  }
  (out - surface$center) / surface$scale
}


# Unstandardized coordinate function of mechanism coordnoise; (x, y) rescaled
# to [0, 1] over the US bounding box. Center and scale from preprocessing.R.
coord_surface_raw <- function(points, bbox) {
  x <- (points[, 1] - bbox[["xmin"]]) / (bbox[["xmax"]] - bbox[["xmin"]])
  y <- (points[, 2] - bbox[["ymin"]]) / (bbox[["ymax"]] - bbox[["ymin"]])
  sin(pi * x) + cos(pi * y) + x * y
}

# ---- Data ----

coord_surface <- function(sim, points) {
  (coord_surface_raw(points, sim$coord_u$bbox) - sim$coord_u$center) / sim$coord_u$scale
}

# Index (into sim$states) of the state containing each point. Points on a
# border take the first match; the few in no polygon (slivers between the
# state polygons and the dissolved outline) take the nearest state. The
# reference points' states are cached in sim$jump$ref_state.
state_of <- function(sim, points) {
  if (nrow(points) == nrow(sim$reference_points) && identical(points, sim$reference_points)) {
    return(sim$jump$ref_state)
  }
  pts <- sf::st_as_sf(as.data.frame(points), coords = c(1, 2), crs = sf::st_crs(sim$states))
  hits <- sf::st_intersects(pts, sim$states)
  idx <- vapply(hits, function(h) if (length(h)) h[1] else NA_integer_, integer(1))
  if (anyNA(idx)) idx[is.na(idx)] <- sf::st_nearest_feature(pts[is.na(idx), ], sim$states)
  idx
}

# Mechanism stateJump: LS's surface plus a fixed offset per state.
jump_surface <- function(sim, points) {
  raw <- eval_surface(sim$surfaces$large, points) + sim$jump$offsets[state_of(sim, points)]
  (raw - sim$jump$center) / sim$jump$scale
}

eval_named_surface <- function(sim, name, points) {
  switch(name,
         coord = coord_surface(sim, points),
         jump = jump_surface(sim, points),
         eval_surface(sim$surfaces[[name]], points))
}

draw_scenario_data <- function(sim, scenario, points) {
  sc <- scenarios[[scenario]]
  n <- nrow(points)
  d <- list(s = points)
  d$X <- cbind(X = 0.6 * eval_surface(sim$surfaces$x, points) + 0.8 * rnorm(n))
  if (length(sc$u) == 2L) {
    d$U1 <- eval_named_surface(sim, sc$u[1], points)
    d$U2 <- eval_named_surface(sim, sc$u[2], points)
    u_part <- 0.7 * d$U1 + 0.7 * d$U2
  } else {
    d$U <- eval_named_surface(sim, sc$u, points)
    u_part <- d$U
  }
  d$Ac <- u_part + 0.3 * d$X[, 1] + 0.5 * rnorm(n)
  d$Auc <- 0.3 * d$X[, 1] + rnorm(n)
  d$A <- d$Ac + d$Auc
  d
}

# E(Y | A = a, X, U). Intercept 8 keeps E(Y) > 0, so psi reads as a relative
# outcome rate; tanh is nonlinear in A but has no curvature at the cutoff 0.
# twoU: -2 U1 - U2 and interaction -(U1 + 0.5 U2) a (halved in tanh).
noiseless_y <- function(d, a, option) {
  if (is.null(d$U1)) {
    base <- 8 - 2 * d$U
    slope_u <- -d$U
  } else {
    base <- 8 - 2 * d$U1 - d$U2
    slope_u <- -(d$U1 + 0.5 * d$U2)
  }
  base <- base + 0.5 * d$X[, 1]
  switch(
    option,
    linear = base + a + slope_u * a,
    tanh = base + 2 * tanh(a / 2) + 0.5 * slope_u * a,
    stop("Unknown outcome option: ", option)
  )
}

# ---- Truth ----

# psi = E{Y(min(A, c))} / E(Y) (Corollary 2):
#   psi = (theta1 (1 - theta2) + theta2 theta3) / theta4,
#   theta1 = E[ E(Y | A = c, X, U) | A > c ],
#   theta2 = P(A <= c), theta3 = E(Y | A <= c), theta4 = E(Y),
# by Monte Carlo over the 2e6 reference points and fresh noise.
true_psi <- function(sim, scenario, option, cutoff, seed = 999L) {
  set.seed(seed)
  d <- draw_scenario_data(sim, scenario, sim$reference_points)
  m <- noiseless_y(d, d$A, option)
  m_at_cutoff <- noiseless_y(d, cutoff, option)
  below <- d$A <= cutoff
  theta1 <- mean(m_at_cutoff[!below])
  theta2 <- mean(below)
  theta3 <- mean(m[below])
  theta4 <- mean(m)
  (theta1 * (1 - theta2) + theta2 * theta3) / theta4
}

# ---- Spatial bases (rebuilt for every dataset's sampled locations) ----

# Full-rank thin plate spline basis, ordered from smoothest to roughest:
# the affine null space (constant, x, y), then the Demmler-Reinsch basis of
# the TPS kernel E_ij = r_ij^2 log r_ij projected off the affine space. For
# M = Z' E Z = V diag(lambda) V', the column Z v_j has roughness 1 / lambda_j,
# so columns are ordered by decreasing lambda. Equivalent to
# build_tps_basis_truncated(k_max = n - 1) in ../R/basis_construction.R but
# one eigendecomposition instead of mgcv's construction (~5 s vs ~13 s at
# n = 1000); the leading columns span the same subspaces. Drops the roughest
# column, giving m = n - 1 columns. coords are in thousands of km.
build_tps_basis_full <- function(coords) {
  n <- nrow(coords)
  r <- as.matrix(stats::dist(coords))
  E <- ifelse(r > 0, r^2 * log(r), 0)
  Q <- qr.Q(qr(cbind(1, coords)), complete = TRUE)
  affine <- Q[, 1:3]
  Z <- Q[, -(1:3)]
  eig <- eigen(crossprod(Z, E %*% Z), symmetric = TRUE)
  ord <- order(eig$values, decreasing = TRUE)
  B <- cbind(affine, Z %*% eig$vectors[, ord])[, seq_len(n - 1L)]
  for (j in seq_len(ncol(B))) {
    pivot <- which.max(abs(B[, j]))
    if (B[pivot, j] < 0) B[, j] <- -B[, j]
  }
  attr(B, "roughness") <- c(0, 0, 0, 1 / eig$values[ord])[seq_len(n - 1L)]
  B
}

# Graph Laplacian basis of the symmetric k-nearest-neighbour graph, with the
# smallest k (up to k_max) that makes the graph connected, as in
# ../data_application/0_preprocessing.R. Ordered by eigenvalue; drops the
# roughest column (m = n - 1). Base R only (no RANN / igraph), so cluster
# jobs do not depend on extra packages.
build_gl_basis_full <- function(coords, k_max = 30L) {
  n <- nrow(coords)
  dist_matrix <- as.matrix(stats::dist(coords))
  diag(dist_matrix) <- Inf
  nn <- t(apply(dist_matrix, 1L, function(row) order(row)[seq_len(k_max)]))
  is_connected <- function(W) {
    seen <- rep(FALSE, n)
    frontier <- 1L
    seen[1L] <- TRUE
    while (length(frontier) > 0L) {
      nxt <- which(colSums(W[frontier, , drop = FALSE]) > 0 & !seen)
      seen[nxt] <- TRUE
      frontier <- nxt
    }
    all(seen)
  }
  for (k in seq_len(k_max)) {
    W <- matrix(0, n, n)
    W[cbind(rep(seq_len(n), each = k), as.vector(t(nn[, seq_len(k), drop = FALSE])))] <- 1
    W <- pmax(W, t(W))
    if (is_connected(W)) break
  }
  if (!is_connected(W)) stop("kNN graph not connected for k <= ", k_max)
  eig <- eigen(diag(rowSums(W)) - W, symmetric = TRUE)
  ord <- order(eig$values)
  B <- eig$vectors[, ord][, seq_len(n - 1L)]
  for (j in seq_len(ncol(B))) {
    pivot <- which.max(abs(B[, j]))
    if (B[pivot, j] < 0) B[, j] <- -B[, j]
  }
  attr(B, "roughness") <- pmax(eig$values[ord], 0)[seq_len(n - 1L)]
  attr(B, "knn_k") <- k
  B
}

# ---- Fits ----

# Each method's own covariates plus X (baseline = X only).
method_covariates <- function(d, method) {
  own <- switch(
    method,
    oracle = if (is.null(d$U1)) cbind(U = d$U) else cbind(U1 = d$U1, U2 = d$U2),
    baseline = cbind(Intercept = rep(1, length(d$A))),
    spatialcoord = {
      # Coordinates scaled to [0, 1].
      x <- d$s[, 1]
      y <- d$s[, 2]
      cbind(x = (x - min(x)) / diff(range(x)), y = (y - min(y)) / diff(range(y)))
    },
    trueIV = cbind(Ac = d$Ac),
    stop("Unknown method: ", method)
  )
  if (method == "baseline") d$X else cbind(own, d$X)
}

# Estimator settings (Supplementary Section 3.2). The Super Learner library
# includes SL.earth (MARS with pairwise interactions), which can represent
# interactions such as A x (A^c)^2 that the other candidates cannot.
# Pseudo-outcomes are not clipped (constrain = FALSE), and the conditional
# exposure density is floored at its 0.1th percentile (density_trim = 0.001).
sl_library_main <- c("SL.gam", "SL.glm", "SL.mean", "SL.glm.interaction", "SL.earth")
effect_settings <- list(
  nuisance_args = list(sl_library = sl_library_main, density_trim = 0.001),
  n_grid = 25L,
  density_trim = 0.001,
  constrain = FALSE
)

# Family-wise levels alpha of the max-t rule. Both come from the same
# trajectory and bootstrap draws.
iv_alphas <- c(0.05, 0.20)
# Rows per IV method and dataset (Supplementary Table of IV variants):
#   main                   ensemble (nonnegative GLS weights), alpha = 0.20
#   last k, alpha 0.20     estimate at the selected k-hat
#   GLS, alpha 0.20        ensemble with weights unconstrained in sign
#   NN-GLS, alpha 0.05     ensemble, alpha = 0.05
#   reference              k = k_0, no selection
iv_variants <- c("main", "last k, alpha 0.20", "GLS, alpha 0.20", "NN-GLS, alpha 0.05", "reference")
iv_row_fields <- c("psi", "ci_lower", "ci_upper", "n_ac", "n_ac0", "n_fits", "cor_ac", "cor_auc",
                   "crit", "n_accepted", "max_weight", "weight_ref", "cond")
# Replicates whose full trajectory (psi and SE at every k) is saved, for the
# trajectory figures.
trajectory_reps <- 1:5

fit_method <- function(d, y, method, cutoff) {
  # Same Super Learner CV splits whatever ran before.
  set.seed(12001L)
  # Errors propagate to run_sim.R, which records the message.
  fit <- do.call(
    estimate_truncated_effect_full,
    c(list(y = y, a = d$A, w = method_covariates(d, method), cutoff = cutoff), effect_settings)
  )
  c(psi = fit$psi, ci_lower = fit$confidence_interval[1L], ci_upper = fit$confidence_interval[2L])
}

# IV-TPS / IV-GL: the max-t sequential stability rule on the dataset's basis
# (../R/basis_selection.R), then the ensemble of the accepted estimates
# (combine_estimates()). Every row is read off one trajectory (CI = psi +-
# 1.96 SE). Also returns how well the split at the selected k recovers the
# confounding: cor_ac = corr(A^c, U's part of A^c), cor_auc = corr(A^uc,
# true A^uc); NA when one side is constant.
# Returns list(rows = named list of vectors (names iv_variants),
#              weights = nonzero ensemble weights for each alpha,
#              trajectory = psi and SE at every k, for trajectory_reps only).
fit_iv <- function(d, y, B, cutoff, tau = 0.5, rep_id = NA) {
  m <- ncol(B)
  store <- new.env()
  store$ic <- list()
  estimator <- function(...) {
    fit <- estimate_truncated_effect_full(...)
    store$ic[[length(store$ic) + 1L]] <- fit$influence_curve
    fit
  }
  sel <- select_basis_dimension_maxt(
    y = y, a = d$A, x = d$X, B = B, cutoff = cutoff,
    effect_estimator = estimator,
    effect_args = effect_settings,
    r2_reference = tau, family_alpha = iv_alphas, seed = 12001L, boot_seed = 4242L
  )
  traj <- sel$trajectory
  stopifnot(length(store$ic) == nrow(traj))
  IC <- do.call(cbind, store$ic)
  r2 <- exposure_r2_curve(B, d$A)
  z <- stats::qnorm(0.975)
  split_cor <- function(q) {
    Ac <- project_Ac_full(B, d$A, q)$Ac
    c(cor_ac = safe_cor(Ac, confounded_part(d)), cor_auc = safe_cor(d$A - Ac, d$Auc))
  }
  row <- function(psi, se, q, crit, n_accepted = NA, max_weight = NA, weight_ref = NA, cond = NA) {
    c(psi = psi, ci_lower = psi - z * se, ci_upper = psi + z * se, n_ac = q, n_ac0 = sel$n_ac0,
      n_fits = nrow(traj), split_cor(q), crit = crit, n_accepted = n_accepted,
      max_weight = max_weight, weight_ref = weight_ref, cond = cond)
  }
  # Accepted set for level alpha: trajectory rows n_ac0, ..., selected n_ac.
  accepted <- function(i) {
    q <- sel$by_alpha$n_ac[i]
    list(q = q, cv = sel$by_alpha$critical_value[i], j = which(traj$n_ac == q))
  }
  ensemble <- function(i, nonneg) {
    a <- accepted(i); acc <- seq_len(a$j)
    g <- combine_estimates(traj$psi[acc], IC[, acc, drop = FALSE], nonneg = nonneg)
    list(g = g, acc = acc, row = row(g$psi, g$se, a$q, a$cv, n_accepted = a$j,
                                     max_weight = max(abs(g$w)), weight_ref = g$w[1L], cond = g$cond))
  }
  i05 <- which(iv_alphas == 0.05); i20 <- which(iv_alphas == 0.20)
  nn <- lapply(seq_along(iv_alphas), ensemble, nonneg = TRUE)
  a20 <- accepted(i20)
  rows <- list(
    main = nn[[i20]]$row,
    "last k, alpha 0.20" = row(traj$psi[a20$j], traj$standard_error[a20$j], a20$q, a20$cv,
                               n_accepted = a20$j),
    "GLS, alpha 0.20" = ensemble(i20, nonneg = FALSE)$row,
    "NN-GLS, alpha 0.05" = nn[[i05]]$row,
    reference = row(traj$psi[1L], traj$standard_error[1L], sel$n_ac0, NA_real_, n_accepted = 1L)
  )
  stopifnot(identical(names(rows), iv_variants))
  weights <- do.call(rbind, lapply(seq_along(iv_alphas), function(i) {
    e <- nn[[i]]; nz <- which(e$g$w > 1e-8); q <- traj$n_ac[e$acc][nz]
    data.frame(rep = rep_id, alpha = iv_alphas[i], n_ac = q, k = m - q, exposure_R2 = r2[q],
               weight = e$g$w[nz], n_accepted = length(e$acc))
  }))
  trajectory <- if (rep_id %in% trajectory_reps) {
    data.frame(rep = rep_id, n_ac = traj$n_ac, k = m - traj$n_ac, exposure_R2 = r2[traj$n_ac],
               psi = traj$psi, standard_error = traj$standard_error)
  } else NULL
  list(rows = rows, weights = weights, trajectory = trajectory)
}

# Spatial confounded part of A^c.
confounded_part <- function(d) if (is.null(d$U1)) d$U else 0.7 * d$U1 + 0.7 * d$U2

safe_cor <- function(u, v) {
  if (stats::sd(u) < 1e-12 || stats::sd(v) < 1e-12) NA_real_ else stats::cor(u, v)
}
