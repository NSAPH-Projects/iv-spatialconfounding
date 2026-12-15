# Simulation tables (Table 2, Tables S5-S7).
# Usage: Rscript make_manuscript_tables.R [results_final]

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1L) args[[1]] else "results_final"
rd <- function(dir, pat) do.call(rbind, lapply(list.files(dir, pat, full.names = TRUE), function(f) {
  x <- read.csv(f); x$error <- as.character(x$error); x }))
keep <- c("scenario", "option", "rep", "method", "psi", "ci_lower", "ci_upper", "n_ac", "psi_true",
          "n_accepted", "weight_ref")
nc <- rd(results_dir, "_iv(tps|gl)_.*[.]csv$")
mx <- rd(results_dir, "_noniv_.*[.]csv$")
for (v in c("n_accepted", "weight_ref")) if (is.null(mx[[v]])) mx[[v]] <- NA
d <- rbind(nc[, keep], mx[, keep])
d <- d[is.finite(d$psi), ]
m_total <- 999  # m - 1 = k_max in the simulation (m = 1000)
s <- do.call(rbind, lapply(split(d, list(d$scenario, d$option, d$method), drop = TRUE), function(x) {
  e <- x$psi - x$psi_true
  data.frame(scenario = x$scenario[1], option = x$option[1], method = x$method[1], n = nrow(x),
             abias = 100 * abs(mean(e)), rmse = 100 * sqrt(mean(e^2)),
             cover = mean(x$ci_lower <= x$psi_true & x$psi_true <= x$ci_upper),
             width = mean(x$ci_upper - x$ci_lower),
             k = if (all(is.na(x$n_ac))) NA else 1000 - stats::median(x$n_ac),
             accepted = stats::median(x$n_accepted), w0 = mean(x$weight_ref))
}))
stopifnot(all(s$n == 1000))
mech <- c(LS = 1, MS = 2, twoU = 3, coordnoise = 4, stateJump = 5)
outc <- c(linear = "linear", tanh = "nonlinear")
get <- function(sc, op, meth, col) s[s$scenario == sc & s$option == op & s$method == meth, col]
rows <- expand.grid(option = names(outc), scenario = names(mech), stringsAsFactors = FALSE)[, 2:1]
f2 <- function(x) sprintf("%.2f", x); f3 <- function(x) sprintf("%.3f", x)
cols <- c("oracle", "baseline", "spatialcoord", "trueIV", "IV-TPS", "IV-GL")
block <- function(col, fmt, first_only = FALSE) apply(rows, 1, function(r) {
  lab <- if (first_only && r[["option"]] != "linear") "" else mech[[r[["scenario"]]]]
  paste0(lab, " & ", outc[[r[["option"]]]], " & ",
         paste(sapply(cols, function(m) fmt(get(r[["scenario"]], r[["option"]], m, col))), collapse = " & "), " \\\\")
})
hdr <- "\\makecell[c]{Confounding\\\\mechanism} & \\makecell[c]{Outcome\\\\model} & Oracle & Baseline & \\makecell{Spatial\\\\coordinates} & True IV & IV-TPS & IV-GL \\\\"
writeLines(c("\\begin{tabular}{@{}cc*{6}{c}@{}}", "\\toprule", hdr, "\\midrule",
  "\\multicolumn{8}{l}{\\textit{Absolute bias}} \\\\", "\\cmidrule(lr){1-8}", block("abias", f2),
  "\\midrule", "\\multicolumn{8}{l}{\\textit{Root mean squared error (RMSE)}} \\\\", "\\cmidrule(lr){1-8}",
  block("rmse", f2), "\\bottomrule", "\\end{tabular}"), "tables/manuscript_bias_rmse.tex")
writeLines(c("\\begin{tabular}{@{}cc*{6}{c}@{}}", "\\toprule", hdr, "\\midrule",
  "\\multicolumn{8}{l}{\\textit{Empirical coverage}} \\\\", "\\cmidrule(lr){1-8}", block("cover", f3),
  "\\midrule", "\\multicolumn{8}{l}{\\textit{Average width}} \\\\", "\\cmidrule(lr){1-8}",
  block("width", f3), "\\bottomrule", "\\end{tabular}"), "tables/manuscript_coverage_width.tex")
# Main-text RMSE table: same column order as the original main table.
cols_main <- c("oracle", "trueIV", "baseline", "spatialcoord", "IV-TPS", "IV-GL")
main_rows <- apply(rows, 1, function(r) {
  lab <- if (r[["option"]] != "linear") "" else mech[[r[["scenario"]]]]
  paste0(lab, " & ", outc[[r[["option"]]]], " & ",
         paste(sapply(cols_main, function(m) f2(get(r[["scenario"]], r[["option"]], m, "rmse"))), collapse = " & "), " \\\\")
})
writeLines(c("\\begin{tabular}{llcccccc}", "\\toprule",
  "\\makecell[l]{Confounding\\\\mechanism} & \\makecell[l]{Outcome\\\\model} & Oracle & True IV & Baseline & \\makecell{Spatial\\\\coordinates} & IV-TPS & IV-GL \\\\",
  "\\midrule", main_rows, "\\bottomrule", "\\end{tabular}"), "tables/manuscript_main_rmse.tex")
# IV variants: reference k_0 only (no selection), last k (alpha 0.20), GLS
# (alpha 0.20, weights may be negative), NN-GLS (alpha 0.05), NN-GLS (alpha
# 0.20, main).
var_suffix <- c(" (reference)", " (last k, alpha 0.20)", " (GLS, alpha 0.20)", " (NN-GLS, alpha 0.05)", "")
vrows <- c()
for (b in c("IV-TPS", "IV-GL")) {
  vrows <- c(vrows, sprintf("\\multicolumn{17}{l}{\\textit{%s}} \\\\", b), "\\cmidrule(lr){1-17}")
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, ]; lab <- if (r$option != "linear") "" else mech[[r$scenario]]
    cells <- c()
    for (v in var_suffix) {
      m <- paste0(b, v)
      cells <- c(cells, f2(get(r$scenario, r$option, m, "abias")), f2(get(r$scenario, r$option, m, "rmse")),
                 f2(get(r$scenario, r$option, m, "cover")))
    }
    acc <- get(r$scenario, r$option, b, "accepted")
    vrows <- c(vrows, paste0(lab, " & ", outc[[r$option]], " & ", paste(cells, collapse = " & "), " \\\\"))
  }
}
writeLines(c("\\begin{tabular}{@{}cc*{15}{c}@{}}", "\\toprule",
  " & & \\multicolumn{3}{c}{Reference $k_0$} & \\multicolumn{3}{c}{Selected $\\hat k$} & \\multicolumn{3}{c}{Unconstrained weights} & \\multicolumn{3}{c}{Ensemble, $\\alpha = 0.05$} & \\multicolumn{3}{c}{Ensemble, $\\alpha = 0.20$} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\\cmidrule(lr){12-14}\\cmidrule(lr){15-17}",
  "\\makecell[c]{Mech.} & Outcome & Bias & RMSE & Cov. & Bias & RMSE & Cov. & Bias & RMSE & Cov. & Bias & RMSE & Cov. & Bias & RMSE & Cov. \\\\",
  "\\midrule", vrows, "\\bottomrule", "\\end{tabular}"), "tables/manuscript_iv_variants.tex")
# Selection summaries for the text.
sel <- s[s$method %in% c("IV-TPS", "IV-GL"), c("scenario", "option", "method", "k", "accepted", "w0")]
write.csv(s, "tables/manuscript_summary.csv", row.names = FALSE)
print(sel, row.names = FALSE, digits = 3)
cat("accepted range:", range(sel$accepted), " k range:", range(sel$k), " w0 range:", round(range(sel$w0), 3), "\n")
