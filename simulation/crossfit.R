# Cross-fitting variants of IV-TPS / IV-GL for the sensitivity analysis
# (Table S9): V1 cross-fits the nuisances; V2b also selects k and the ensemble
# weights out of fold; reference is k_0 with cross-fitted nuisances.

K_FOLDS <- 2L
xfit_alpha <- 0.20
xfit_fold_seed <- 7000L      # fold labels of replicate r: set.seed(xfit_fold_seed + r)
xfit_variants <- c("crossfit V1", "crossfit V2b", "crossfit reference")
xfit_row_fields <- c(iv_row_fields, paste0("n_ac_fold", seq_len(K_FOLDS)),
                     paste0("n_accepted_fold", seq_len(K_FOLDS)), "bandwidth")
xfit_args <- list(sl_library = sl_library_main, n_grid = 25L, trim_q = 0.001)

fit_iv_xfit <- function(d, y, B, cutoff, tau = 0.5, rep_id = NA) {
  m <- ncol(B); n <- length(y); z <- stats::qnorm(0.975)
  set.seed(xfit_fold_seed + rep_id)
  fold <- sample(rep_len(seq_len(K_FOLDS), n))
  split_cor <- function(q) {
    Ac <- project_Ac_full(B, d$A, q)$Ac
    c(cor_ac = safe_cor(Ac, confounded_part(d)), cor_auc = safe_cor(d$A - Ac, d$Auc))
  }
  row <- function(psi, se, n_ac = NA, n_ac0 = NA, n_fits = NA, cors = c(cor_ac = NA, cor_auc = NA),
                  crit = NA, n_accepted = NA, max_weight = NA, weight_ref = NA, cond = NA,
                  n_ac_folds = rep(NA, K_FOLDS), n_acc_folds = rep(NA, K_FOLDS), bandwidth = NA) {
    v <- c(psi, psi - z * se, psi + z * se, n_ac, n_ac0, n_fits, cors, crit, n_accepted, max_weight,
           weight_ref, cond, n_ac_folds, n_acc_folds, bandwidth)
    setNames(as.numeric(v), xfit_row_fields)
  }

  # ---- V1: cross-fitted nuisances, rule and ensemble on the full sample ----
  store <- new.env(); store$ic <- list()
  est_v1 <- function(y, a, w, cutoff, ...) {
    fit <- do.call(estimate_truncated_effect_xfit,
                   c(list(y = y, a = a, w_by_fold = rep(list(w), K_FOLDS), fold = fold, cutoff = cutoff),
                     xfit_args))
    store$ic[[length(store$ic) + 1L]] <- fit$influence_curve
    fit
  }
  sel1 <- select_basis_dimension_maxt(
    y = y, a = d$A, x = d$X, B = B, cutoff = cutoff, effect_estimator = est_v1,
    r2_reference = tau, family_alpha = xfit_alpha, seed = 12001L, boot_seed = 4242L)
  traj1 <- sel1$trajectory
  stopifnot(length(store$ic) == nrow(traj1))
  IC1 <- do.call(cbind, store$ic)
  q1 <- sel1$by_alpha$n_ac[1L]; acc1 <- seq_len(which(traj1$n_ac == q1))
  g1 <- combine_estimates(traj1$psi[acc1], IC1[, acc1, drop = FALSE], nonneg = TRUE)
  n_ac0 <- sel1$n_ac0
  rows <- list()
  rows[["crossfit V1"]] <- row(g1$psi, g1$se, n_ac = q1, n_ac0 = n_ac0, n_fits = nrow(traj1),
                               cors = split_cor(q1), crit = sel1$by_alpha$critical_value[1L],
                               n_accepted = length(acc1), max_weight = max(g1$w), weight_ref = g1$w[1L],
                               cond = g1$cond)

  # ---- V2: selection and weights on the other folds ----
  sel_folds <- lapply(seq_len(K_FOLDS), function(j) {
    tr <- which(fold != j)
    st <- new.env(); st$ic <- list()
    est_v0 <- function(...) {
      fit <- estimate_truncated_effect_full(...)
      st$ic[[length(st$ic) + 1L]] <- fit$influence_curve
      fit
    }
    s <- select_basis_dimension_maxt(
      y = y, a = d$A, x = d$X, B = B, cutoff = cutoff, effect_estimator = est_v0,
      effect_args = effect_settings, r2_reference = tau, family_alpha = xfit_alpha,
      seed = 12001L, boot_seed = 4242L, rows = tr)
    stopifnot(length(st$ic) == nrow(s$trajectory), s$n_ac0 == n_ac0)
    q <- s$by_alpha$n_ac[1L]; acc <- seq_len(which(s$trajectory$n_ac == q))
    g <- combine_estimates(s$trajectory$psi[acc], do.call(cbind, st$ic)[, acc, drop = FALSE], nonneg = TRUE)
    list(n_ac = q, accepted = s$trajectory$n_ac[acc], w = setNames(g$w, s$trajectory$n_ac[acc]))
  })

  # Out-of-fold pieces for every n_ac accepted in some fold (only the folds
  # that accepted it are fitted).
  needed <- sort(unique(unlist(lapply(sel_folds, `[[`, "accepted"))), decreasing = TRUE)
  pieces <- lapply(setNames(needed, needed), function(q) {
    folds_q <- which(vapply(sel_folds, function(s) q %in% s$accepted, logical(1)))
    wq <- cbind(Ac = project_Ac_full(B, d$A, q)$Ac, d$X)
    set.seed(12001L)
    do.call(.xfit_pieces, c(list(y = y, a = d$A, w_by_fold = rep(list(wq), K_FOLDS), fold = fold,
                                 cutoff = cutoff, folds = folds_q),
                            xfit_args[c("sl_library", "n_grid", "trim_q")]))
  })
  ref <- pieces[[as.character(n_ac0)]]
  # Per-unit weighted average of the pieces: fold j's units use the weights
  # chosen on the other folds (weights_by_fold[[j]], named by n_ac).
  combine_pieces <- function(weights_by_fold) {
    out <- ref
    out$pseudo[] <- 0; out$base_pre[] <- 0
    for (j in seq_len(K_FOLDS)) {
      idx <- which(ref$fold_above == j)
      for (qn in names(weights_by_fold[[j]])) {
        wt <- weights_by_fold[[j]][[qn]]
        out$pseudo[idx] <- out$pseudo[idx] + wt * pieces[[qn]]$pseudo[idx]
        out$base_pre[idx, ] <- out$base_pre[idx, ] + wt * pieces[[qn]]$base_pre[idx, , drop = FALSE]
      }
    }
    out
  }
  n_ac_folds <- vapply(sel_folds, `[[`, 0, "n_ac")
  n_acc_folds <- vapply(sel_folds, function(s) length(s$accepted), 0)
  common <- list(n_ac0 = n_ac0, n_fits = length(needed), n_ac_folds = n_ac_folds, n_acc_folds = n_acc_folds)

  # V2b: ensemble with the other folds' weights; bandwidth by CV at k_0.
  bw_ref <- .select_local_linear_bandwidth(
    d$A[ref$idx_above], ref$pseudo, seq(stats::sd(d$A) / 10, stats::sd(d$A), length.out = 100L),
    stats::dnorm)$bandwidth
  f2b <- .xfit_finish(combine_pieces(lapply(sel_folds, `[[`, "w")), y, d$A, cutoff, bandwidth = bw_ref)
  rows[["crossfit V2b"]] <- do.call(row, c(list(f2b$psi, f2b$standard_error,
                                                n_accepted = mean(n_acc_folds),
                                                max_weight = max(unlist(lapply(sel_folds, `[[`, "w"))),
                                                weight_ref = mean(vapply(sel_folds, function(s) s$w[[1L]], 0)),
                                                bandwidth = bw_ref), common))
  # Reference k_0, cross-fitted, no selection; bandwidth by CV.
  f0 <- .xfit_finish(ref, y, d$A, cutoff)
  rows[["crossfit reference"]] <- row(f0$psi, f0$standard_error, n_ac = n_ac0, n_ac0 = n_ac0, n_fits = 1,
                                      cors = split_cor(n_ac0), n_accepted = 1, bandwidth = f0$bandwidth)
  list(rows = rows[xfit_variants])
}
