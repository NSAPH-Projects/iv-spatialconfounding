# Sequential stability rule (max-t) for the number of spatial basis functions,
# and the ensemble estimator (main text Section 4, Supplementary Section S3).
# The code counts n_ac, the number of large-scale columns in B_c; the paper's
# k is m - n_ac.

project_Ac_full <- function(B, A, n_ac) {
  B <- as.matrix(B)
  A <- as.numeric(A)
  n_ac <- as.integer(n_ac)

  if (length(A) != nrow(B)) stop("A must have one value per row of B.")
  if (n_ac < 1L || n_ac > ncol(B)) {
    stop("n_ac must satisfy 1 <= n_ac <= ncol(B).")
  }

  Bc <- B[, seq_len(n_ac), drop = FALSE]
  Ac <- drop(Bc %*% qr.coef(qr(Bc), A))
  Auc <- A - Ac

  exposure_R2 <- 1 - sum(Auc^2) / sum((A - mean(A))^2)

  list(
    Ac = Ac,
    Auc = Auc,
    exposure_R2 = min(max(exposure_R2, 0), 1),
    n_ac = n_ac
  )
}


# Exposure R^2 of B_c(q) for every q = 1, ..., m, via one QR of B (valid for
# any full-rank B, orthonormal or not).
exposure_r2_curve <- function(B, A) {
  B <- as.matrix(B)
  A <- as.numeric(A)
  qty <- qr.qty(qr(B), A)[seq_len(ncol(B))]
  1 - (sum(A^2) - cumsum(qty^2)) / sum((A - mean(A))^2)
}


# Sequential stability rule with a max-t critical value.
#
# Fits the whole trajectory n_ac0, ..., 1 (the bootstrap needs every
# candidate). family_alpha may be a vector: by_alpha gives the selection for
# each value, from the same bootstrap draws. effect_estimator must return psi,
# standard_error and influence_curve.
#
# Returns
#   by_alpha    data.frame(alpha, critical_value, n_ac): selected n_ac (k-hat)
#               for each alpha; the accepted set is n_ac0, ..., n_ac
#   trajectory  data.frame(n_ac, psi, standard_error) for every fitted n_ac
#   n_ac0       reference n_ac (k_0 = m - n_ac0)
select_basis_dimension_maxt <- function(
    y, a, x, B, cutoff,
    effect_estimator,
    effect_args = list(),
    r2_reference = 0.5,
    family_alpha = 0.20,
    n_boot = 2000L,
    seed = 12001L,
    boot_seed = NULL,
    rows = NULL) {

  B <- as.matrix(B); x <- as.matrix(x)
  n_all <- length(y)
  if (is.null(rows)) rows <- seq_len(n_all)
  m <- ncol(B)

  r2 <- exposure_r2_curve(B, a)
  reached <- which(r2 >= r2_reference)
  n_ac0 <- if (length(reached)) reached[1L] else m

  # Projections use every unit's exposure (no outcome information); the
  # effect is estimated on `rows` only (all units by default).
  fit_at <- function(q) {
    Ac <- project_Ac_full(B, a, q)$Ac
    set.seed(seed)
    tryCatch(do.call(effect_estimator,
      c(list(y = y[rows], a = a[rows], w = cbind(Ac = Ac, x)[rows, , drop = FALSE], cutoff = cutoff),
        effect_args)), error = function(e) NULL)
  }

  qs <- seq.int(n_ac0, 1L)
  fits <- lapply(qs, fit_at)
  ok <- !vapply(fits, is.null, logical(1))
  if (!ok[1L]) stop("The reference fit failed.")
  qs <- qs[ok]; fits <- fits[ok]

  psi <- vapply(fits, `[[`, numeric(1), "psi")
  IC <- sapply(fits, `[[`, "influence_curve")
  n <- nrow(IC)
  J <- length(qs) - 1L
  if (J == 0L) {
    crit_alpha <- rep(NA_real_, length(family_alpha))
    pick_alpha <- rep(1L, length(family_alpha))
  } else {
    D <- IC[, -1L, drop = FALSE] - IC[, 1L]
    dj <- psi[-1L] - psi[1L]
    sej <- apply(D, 2L, stats::sd) / sqrt(n)
    Dc <- sweep(D, 2L, colMeans(D))
    if (!is.null(boot_seed)) set.seed(boot_seed)
    xi <- matrix(stats::rnorm(n * n_boot), n_boot, n)
    tmax <- apply(abs((xi %*% Dc) / n) / matrix(sej, n_boot, J, byrow = TRUE), 1L, max)
    crit_alpha <- as.numeric(stats::quantile(tmax, 1 - family_alpha))
    # Index into qs of the last accepted candidate (1 = reference).
    first_rejection <- function(cv) {
      rej <- which(abs(dj) > cv * sej)
      if (length(rej)) rej[1L] else J + 1L
    }
    pick_alpha <- vapply(crit_alpha, first_rejection, integer(1))
  }

  list(
    by_alpha = data.frame(alpha = family_alpha, critical_value = crit_alpha,
                          n_ac = qs[pick_alpha]),
    trajectory = data.frame(n_ac = qs, psi = psi,
                            standard_error = vapply(fits, `[[`, numeric(1), "standard_error")),
    n_ac0 = n_ac0
  )
}


# GLS combination of the accepted estimates psi (length J) with influence
# curves IC (n x J): weights minimize the estimated variance w' S w subject to
# sum(w) = 1, with S = cov(IC) / n. nonneg = FALSE: closed form with a
# pseudo-inverse of S (relative eigenvalue tolerance 1e-10). nonneg = TRUE
# (the ensemble estimator): also w >= 0 (nnls on S = R'R plus a heavily
# weighted row for sum(w) = 1). SE = sqrt(w' S w), which treats the accepted
# set and the weights as fixed.
combine_estimates <- function(psi, IC, nonneg = FALSE) {
  J <- length(psi)
  Ic <- sweep(IC, 2L, colMeans(IC))
  S <- crossprod(Ic) / nrow(IC)^2
  if (J == 1L) return(list(psi = psi, se = sqrt(S[1, 1]), w = 1, cond = 1))
  e <- eigen(S, symmetric = TRUE)
  keep <- e$values > 1e-10 * e$values[1L]
  V <- e$vectors[, keep, drop = FALSE]
  cond <- e$values[1L] / max(e$values[J], .Machine$double.eps)
  if (!nonneg) {
    s1 <- drop(V %*% (crossprod(V, rep(1, J)) / e$values[keep]))
    w <- s1 / sum(s1)
  } else {
    R <- t(V %*% diag(sqrt(e$values[keep]), sum(keep)))
    M <- 1e3 * sqrt(e$values[1L])
    w <- nnls::nnls(rbind(R, M * rep(1, J)), c(rep(0, nrow(R)), M))$x
    w <- w / sum(w)
  }
  list(psi = sum(w * psi), se = sqrt(max(drop(t(w) %*% S %*% w), 0)), w = w, cond = cond)
}
