# Sensitivity tables for tau and cross-fitting (Tables S8-S9).
# Usage: Rscript make_sensitivity_tables.R

args <- commandArgs(trailingOnly = TRUE)
dirs <- c(main = "results_final", tau0.25 = "results_sens_tau0.25",
          tau0.75 = "results_sens_tau0.75", xfit = "results_sens_xfit")
dirs[seq_along(args)] <- args

rd <- function(dir) {
  files <- list.files(dir, "^LS_linear_iv(tps|gl)_.*[.]csv$", full.names = TRUE)
  if (!length(files)) stop("No LS_linear IV results in ", dir)
  do.call(rbind, lapply(files, function(f) {
    x <- read.csv(f)
    x[, c("rep", "method", "psi", "ci_lower", "ci_upper", "n_ac0", "psi_true")]
  }))
}
summ <- function(x, meth) {
  x <- x[x$method == meth & is.finite(x$psi), ]
  if (nrow(x) != 1000L) stop(meth, ": ", nrow(x), " finite replicates, expected 1000")
  e <- x$psi - x$psi_true
  c(bias = 100 * abs(mean(e)), rmse = 100 * sqrt(mean(e^2)),
    cover = mean(x$ci_lower <= x$psi_true & x$psi_true <= x$ci_upper),
    width = 100 * mean(x$ci_upper - x$ci_lower),
    k0 = 1000 - stats::median(x$n_ac0))   # k = m - n_ac with m = 1000, as in make_manuscript_tables.R
}
d <- lapply(dirs, rd)
f2 <- function(v) sprintf("%.2f", v)
bases <- c("IV-TPS", "IV-GL")

# ---- tau ---------------------------------------------------------------------
taus <- c("0.25" = "tau0.25", "0.5" = "main", "0.75" = "tau0.75")
tau_rows <- unlist(lapply(bases, function(b) {
  c(sprintf("\\multicolumn{8}{l}{\\textit{%s}} \\\\", b), "\\cmidrule(lr){1-8}",
    vapply(names(taus), function(t) {
      ref <- summ(d[[taus[[t]]]], paste0(b, " (reference)"))
      ens <- summ(d[[taus[[t]]]], b)
      paste0(t, " & ", sprintf("%.0f", ref[["k0"]]), " & ",
             paste(f2(c(ref[c("bias", "rmse", "cover")], ens[c("bias", "rmse", "cover")])), collapse = " & "),
             " \\\\")
    }, ""))
}))
writeLines(c("\\begin{tabular}{@{}cc*{6}{c}@{}}", "\\toprule",
  " & & \\multicolumn{3}{c}{Reference $k_0$} & \\multicolumn{3}{c}{Ensemble, $\\alpha = 0.20$} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "$\\tau$ & Median $k_0$ & Bias & RMSE & Cov. & Bias & RMSE & Cov. \\\\", "\\midrule",
  tau_rows, "\\bottomrule", "\\end{tabular}"), "tables/manuscript_sens_tau.tex")

# ---- cross-fitting -----------------------------------------------------------
variants <- list(
  c("No cross-fitting (main)", "main", ""),
  c("Cross-fitted nuisances (V1)", "xfit", " (crossfit V1)"),
  c("Selection on the other fold (V2b)", "xfit", " (crossfit V2b)"),
  c("Reference $k_0$, no cross-fitting", "main", " (reference)"),
  c("Reference $k_0$, cross-fitted", "xfit", " (crossfit reference)"))
xfit_rows <- vapply(variants, function(v) {
  vals <- unlist(lapply(bases, function(b) summ(d[[v[2]]], paste0(b, v[3]))[c("bias", "rmse", "cover", "width")]))
  paste0(v[1], " & ", paste(f2(vals), collapse = " & "), " \\\\")
}, "")
writeLines(c("\\begin{tabular}{@{}l*{8}{c}@{}}", "\\toprule",
  " & \\multicolumn{4}{c}{IV-TPS} & \\multicolumn{4}{c}{IV-GL} \\\\",
  "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
  "Estimator & Bias & RMSE & Cov. & Width & Bias & RMSE & Cov. & Width \\\\", "\\midrule",
  xfit_rows[1:3], "\\midrule", xfit_rows[4:5], "\\bottomrule", "\\end{tabular}"),
  "tables/manuscript_sens_xfit.tex")
message("Wrote tables/manuscript_sens_tau.tex and tables/manuscript_sens_xfit.tex")
