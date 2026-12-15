# Runs the simulation for the given mechanisms, methods and replicates
# (called by run_job.sh).
# Usage: Rscript run_sim.R key=value ...; keys and defaults are in settings
# below.

suppressMessages({
  library(parallel)
})
source("funcs.R")
source("../R/truncated_effect.R")  # includes estimate_truncated_effect_xfit
source("../R/basis_selection.R")
source("crossfit.R")

settings <- list(
  nsims = "100", rep_start = "1", cores = "8", results = "results",
  scenarios = paste(scenario_names, collapse = ","),
  methods = "oracle,baseline,spatialcoord,trueIV",
  options = "linear,tanh",
  tag = "all", tau = "0.5", crossfit = "FALSE"
)
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(settings)) stop("Unknown argument: ", a)
  settings[[kv[1]]] <- kv[2]
}
nsims <- as.integer(settings$nsims)
rep_start <- as.integer(settings$rep_start)
reps <- rep_start - 1L + seq_len(nsims)
n_cores <- as.integer(settings$cores)
results_dir <- settings$results
scenario_names <- strsplit(settings$scenarios, ",")[[1]]
methods <- strsplit(settings$methods, ",")[[1]]
options <- strsplit(settings$options, ",")[[1]]
tau <- as.numeric(settings$tau)
crossfit <- as.logical(settings$crossfit)
stopifnot(!is.na(nsims), !is.na(rep_start), rep_start >= 1, !is.na(n_cores),
          !is.na(tau), tau > 0, tau < 1, all(scenario_names %in% names(scenarios)))

n <- 1000L
cutoff <- 0
seed <- 20261013L

sim <- readRDS("sim.rds")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

iv_methods <- c("IV-TPS", "IV-GL")
# Rows per IV method: the variants of fit_iv(), or of fit_iv_xfit() (crossfit.R).
iv_rows <- if (crossfit) xfit_variants else iv_variants
iv_fields <- if (crossfit) xfit_row_fields else iv_row_fields

na_fit <- setNames(rep(NA_real_, length(iv_fields)), iv_fields)
na_iv <- na_fit[setdiff(iv_fields, c("psi", "ci_lower", "ci_upper"))]

one_rep <- function(rep_id, scenario, option) {
  set.seed(seed + rep_id)
  points <- sample_us_points(sim$outline, n)
  d <- draw_scenario_data(sim, scenario, points)
  coords <- points / 1000  # thousands of km
  y <- noiseless_y(d, d$A, option) + rnorm(n)
  rows <- lapply(methods, function(m) {
    t0 <- proc.time()[["elapsed"]]
    # Any failure (including basis construction) gives NA rows with the
    # error message, rather than an error object in the results.
    error <- ""
    if (m %in% iv_methods) {
      # One row per variant of the rule (iv_variants; see fit_iv()).
      out <- tryCatch({
        b <- if (m == "IV-TPS") "tps" else "gl"
        B <- if (b == "tps") build_tps_basis_full(coords) else build_gl_basis_full(coords)
        if (crossfit) fit_iv_xfit(d, y, B, cutoff, tau = tau, rep_id = rep_id)
        else fit_iv(d, y, B, cutoff, tau = tau, rep_id = rep_id)
      }, error = function(e) {
        error <<- conditionMessage(e)
        list(rows = setNames(rep(list(na_fit), length(iv_rows)), iv_rows))
      })
      secs <- proc.time()[["elapsed"]] - t0
      labels <- setNames(ifelse(iv_rows == "main", m, paste0(m, " (", iv_rows, ")")), iv_rows)
      res <- do.call(rbind, lapply(names(labels), function(v)
        data.frame(rep = rep_id, method = labels[[v]], t(out$rows[[v]]), seconds = secs, error = error)))
      # Ensemble weights and (for trajectory_reps) the trajectory, labelled by method.
      if (!is.null(out$weights)) attr(res, "weights") <- cbind(method = m, out$weights)
      if (!is.null(out$trajectory)) attr(res, "trajectory") <- cbind(method = m, out$trajectory)
      res
    } else {
      out <- tryCatch(c(fit_method(d, y, m, cutoff), na_iv), error = function(e) {
        error <<- conditionMessage(e)
        na_fit
      })
      data.frame(rep = rep_id, method = m, t(out), seconds = proc.time()[["elapsed"]] - t0,
                 error = error)
    }
  })
  res <- do.call(rbind, rows)
  attr(res, "weights") <- do.call(rbind, lapply(rows, attr, "weights"))
  attr(res, "trajectory") <- do.call(rbind, lapply(rows, attr, "trajectory"))
  res
}

for (scenario in scenario_names) {
  for (option in options) {
    t0 <- Sys.time()
    psi0 <- true_psi(sim, scenario, option, cutoff)
    out <- mclapply(reps, one_rep, scenario = scenario,
                    option = option, mc.cores = n_cores)
    # A worker that crashed returns an error object instead of a data frame.
    crashed <- !vapply(out, is.data.frame, logical(1))
    if (any(crashed)) {
      stop(sprintf("%s / %s: %d replicate(s) crashed, e.g. %s", scenario, option, sum(crashed),
                   as.character(out[[which(crashed)[1]]])))
    }
    extras <- lapply(c(weights = "weights", trajectories = "trajectory"), function(a)
      do.call(rbind, lapply(out, attr, a)))
    res <- do.call(rbind, out)
    if (any(res$error != "")) {
      warning(sprintf("%s / %s: %d fit(s) failed, e.g. %s", scenario, option,
                      sum(res$error != ""), res$error[res$error != ""][1]))
    }
    res$scenario <- scenario
    res$option <- option
    res$psi_true <- psi0
    res$tau <- tau
    write.csv(res, file.path(results_dir, sprintf("%s_%s_%s.csv", scenario, option, settings$tag)),
              row.names = FALSE)
    # Ensemble weights (all reps) and trajectories (trajectory_reps) in subfolders.
    for (x in names(extras)) {
      if (is.null(extras[[x]])) next
      dir.create(file.path(results_dir, x), showWarnings = FALSE)
      write.csv(cbind(extras[[x]], scenario = scenario, option = option),
                file.path(results_dir, x, sprintf("%s_%s_%s.csv", scenario, option, settings$tag)),
                row.names = FALSE)
    }
    message(sprintf("%s / %s: true psi %.4f, %d reps in %.1f min", scenario, option, psi0, nsims,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}
