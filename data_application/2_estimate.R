# Stage 2: estimates, sequential stability rule and ensemble estimator from
# the saved nuisance fits; writes results/.
# Usage: Rscript 2_estimate.R

suppressMessages(library(dplyr))
source("common.R")

# Estimation settings of the data application (Supplementary Section 5).
bw_seq_length <- 100L      # bandwidth chosen by cross-validation in every fit
density_trim <- 0.01       # conditional exposure density floored at its 1st percentile
constrain <- TRUE          # pseudo-outcomes clipped to the range of Y
alphas <- c(0.20, 0.05)    # family-wise levels of the max-t rule; the first is the main one
n_boot <- 2000L
boot_seed <- 4242L

dat <- load_application_data()
bw_args <- list(bw_seq = seq(stats::sd(dat$a) / 10, stats::sd(dat$a), length.out = bw_seq_length))
output_dir <- file.path(base_path, "data_application", "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

z <- stats::qnorm(0.975)
placeholder_w <- matrix(1, nrow = dat$n, ncol = 1L)   # the saved fit replaces the covariates

read_fit <- function(f) {
  path <- fit_path(f)
  if (!file.exists(path)) stop("Missing nuisance fit (", fit_label(f), "): run 1_fit_nuisance.R")
  nu <- readRDS(path)
  if (nu$n != dat$n || !isTRUE(all.equal(nu$sum_a, sum(dat$a)))) {
    stop("Saved fit ", path, " was made on different data.")
  }
  nu
}

estimate_from_fit <- function(nu, cutoff) {
  do.call(estimate_truncated_effect_full, c(
    list(y = dat$y, a = dat$a, w = placeholder_w, cutoff = cutoff,
         nuisance_estimator = cached_nuisance(nu), a_grid = usual_grid(cutoff),
         n_grid = n_grid, density_trim = density_trim, constrain = constrain),
    bw_args))
}

# Max-t critical values, as in select_basis_dimension_maxt(), from the
# influence curves IC (n x (J + 1), first column = k_0). The multiplier draws
# are generated in blocks of units, in the same order as there, so the
# results are identical but the n_boot x n matrix is never held in memory.
maxt_selection <- function(psi, IC, alphas) {
  J <- length(psi) - 1L
  if (J == 0L) return(list(crit = rep(NA_real_, length(alphas)), pick = rep(1L, length(alphas))))
  n <- nrow(IC)
  D <- IC[, -1L, drop = FALSE] - IC[, 1L]
  dj <- psi[-1L] - psi[1L]
  sej <- apply(D, 2L, stats::sd) / sqrt(n)
  Dc <- sweep(D, 2L, colMeans(D))
  set.seed(boot_seed)
  S <- matrix(0, n_boot, J)
  block <- 2000L
  for (start in seq.int(1L, n, by = block)) {
    idx <- start:min(n, start + block - 1L)
    xi <- matrix(stats::rnorm(n_boot * length(idx)), n_boot, length(idx))
    S <- S + xi %*% Dc[idx, , drop = FALSE]
  }
  tmax <- apply(abs(S / n) / matrix(sej, n_boot, J, byrow = TRUE), 1L, max)
  crit <- as.numeric(stats::quantile(tmax, 1 - alphas))
  pick <- vapply(crit, function(cv) {
    rej <- which(abs(dj) > cv * sej)
    if (length(rej)) rej[1L] else J + 1L
  }, integer(1))
  list(crit = crit, pick = pick, z = dj / sej)
}

# ---- Estimates -----------------------------------------------------------------
method_rows <- list(); iv_rows <- list(); traj_rows <- list()
adj <- "with_covariates"

for (cc in cutoffs) {
  message("Cutoff ", cc)
  singles <- list(list(cutoff = cc, adjustment = "oracle", method = "Oracle", n_ac = NA),
                  list(cutoff = cc, adjustment = adj, method = "Baseline", n_ac = NA),
                  list(cutoff = cc, adjustment = adj, method = "Spatial coordinates", n_ac = NA))
  for (f in singles) {
    fit <- estimate_from_fit(read_fit(f), cc)
    method_rows[[length(method_rows) + 1L]] <- data.frame(
      cutoff = cc, adjustment = f$adjustment, method = f$method, psi = fit$psi,
      standard_error = fit$standard_error, ci_lower = fit$confidence_interval[1L],
      ci_upper = fit$confidence_interval[2L], bandwidth = fit$bandwidth)
  }

  for (basis in names(dat$bases)) {
    B <- dat$bases[[basis]]
    m <- ncol(B)
    n_ac0 <- reference_n_ac(B, dat$a)
    r2 <- exposure_r2_curve(B, dat$a)
    # Trajectory n_ac0, n_ac0 - 1, ..., 1 (k = k_0, ..., k_max), used by the rule.
    qs <- seq.int(n_ac0, 1L)
    fits <- lapply(qs, function(q) estimate_from_fit(
      read_fit(list(cutoff = cc, adjustment = adj, method = basis, n_ac = q)), cc))
    psi <- vapply(fits, `[[`, 0, "psi")
    se <- vapply(fits, `[[`, 0, "standard_error")
    IC <- sapply(fits, `[[`, "influence_curve")
    if (is.null(dim(IC))) IC <- matrix(IC, ncol = 1L)
    sel <- maxt_selection(psi, IC, alphas)

    traj_rows[[length(traj_rows) + 1L]] <- data.frame(
      cutoff = cc, adjustment = adj, method = basis, n_ac = qs, k = m - qs,
      exposure_R2 = r2[qs], psi = psi, standard_error = se,
      ci_lower = psi - z * se, ci_upper = psi + z * se,
      z_vs_k0 = c(0, if (length(psi) > 1L) sel$z),
      bandwidth = vapply(fits, `[[`, 0, "bandwidth"),
      k0 = m - n_ac0, in_rule = TRUE)
    # k below k_0 (n_ac > n_ac0, more adjustment): shown in the figure, not used by the rule.
    for (q in seq.int(n_ac0 + 1L, m)[n_ac0 < m]) {
      fq <- estimate_from_fit(read_fit(list(cutoff = cc, adjustment = adj, method = basis, n_ac = q)), cc)
      dq <- fq$influence_curve - IC[, 1L]              # paired with k_0
      traj_rows[[length(traj_rows) + 1L]] <- data.frame(
        cutoff = cc, adjustment = adj, method = basis, n_ac = q, k = m - q,
        exposure_R2 = r2[q], psi = fq$psi, standard_error = fq$standard_error,
        ci_lower = fq$psi - z * fq$standard_error, ci_upper = fq$psi + z * fq$standard_error,
        z_vs_k0 = (fq$psi - psi[1L]) / (stats::sd(dq) / sqrt(length(dq))),
        bandwidth = fq$bandwidth, k0 = m - n_ac0, in_rule = FALSE)
    }

    # For each alpha: estimate at k-hat, GLS and nonnegative GLS (ensemble)
    # over the accepted set k_0, ..., k-hat; then the reference psi(k_0).
    est <- list()
    for (i in seq_along(alphas)) {
      j <- sel$pick[i]; acc <- seq_len(j)
      lab <- formatC(alphas[i], format = "f", digits = 2)
      common <- data.frame(alpha = alphas[i], k0 = m - n_ac0, k_hat = m - qs[j], n_accepted = j,
                           critical_value = sel$crit[i])
      est[[length(est) + 1L]] <- cbind(data.frame(estimator = paste0("last k, alpha ", lab), psi = psi[j],
                                                  standard_error = se[j], weight_ref = NA_real_), common)
      for (nn in c(FALSE, TRUE)) {
        g <- combine_estimates(psi[acc], IC[, acc, drop = FALSE], nonneg = nn)
        est[[length(est) + 1L]] <- cbind(data.frame(
          estimator = paste0(if (nn) "NN-GLS" else "GLS", ", alpha ", lab), psi = g$psi,
          standard_error = g$se, weight_ref = g$w[1L]), common)
      }
    }
    est[[length(est) + 1L]] <- data.frame(
      estimator = "reference k0", psi = psi[1L], standard_error = se[1L], weight_ref = 1,
      alpha = NA_real_, k0 = m - n_ac0, k_hat = NA_real_, n_accepted = 1L,
      critical_value = NA_real_)
    est <- bind_rows(est) %>%
      mutate(ci_lower = psi - z * standard_error, ci_upper = psi + z * standard_error)
    iv_rows[[length(iv_rows) + 1L]] <- cbind(data.frame(cutoff = cc, adjustment = adj, method = basis), est)
  }
}

methods_tab <- bind_rows(method_rows)
iv_tab <- bind_rows(iv_rows)
traj_tab <- bind_rows(traj_rows)
# Main IV estimate: the ensemble (NN-GLS) at the first alpha.
main_label <- paste0("NN-GLS, alpha ", formatC(alphas[1L], format = "f", digits = 2))
main_tab <- bind_rows(
  methods_tab %>% select(cutoff, adjustment, method, psi, standard_error, ci_lower, ci_upper),
  iv_tab %>% filter(estimator == main_label) %>%
    select(cutoff, adjustment, method, psi, standard_error, ci_lower, ci_upper, k0, k_hat, n_accepted)
) %>% arrange(cutoff, adjustment, method)

write.csv(main_tab, file.path(output_dir, "main_results.csv"), row.names = FALSE)
write.csv(methods_tab, file.path(output_dir, "method_results.csv"), row.names = FALSE)
write.csv(iv_tab, file.path(output_dir, "iv_results.csv"), row.names = FALSE)
write.csv(traj_tab, file.path(output_dir, "iv_trajectories.csv"), row.names = FALSE)

options(width = 200)
pct <- function(v) 100 * (v - 1)
message("\n== Main results: % change in mortality rate (IV = ensemble, ", main_label, ") ==")
print(main_tab %>% transmute(cutoff, method, pct = round(pct(psi), 2),
                             lower = round(pct(ci_lower), 2), upper = round(pct(ci_upper), 2),
                             k0, k_hat, n_accepted), row.names = FALSE)
message("Wrote results/{main,method,iv}_results.csv and results/iv_trajectories.csv")
