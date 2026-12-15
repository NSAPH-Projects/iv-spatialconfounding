# Data application figures (Figure 4 and Figure S5) from the CSVs in results/.
# Usage: Rscript 3_make_figures.R

suppressMessages({
  library(dplyr)
  library(ggplot2)
})

settings <- list(results = "results", out = "images")
for (arg in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(settings)) stop("Unknown argument: ", arg)
  settings[[kv[1]]] <- kv[2]
}
results_dir <- settings$results
images_dir <- settings$out
dir.create(images_dir, recursive = TRUE, showWarnings = FALSE)

read_tab <- function(name) {
  path <- file.path(results_dir, name)
  if (!file.exists(path)) stop("Missing ", path)
  read.csv(path, stringsAsFactors = FALSE)
}
main_tab <- read_tab("main_results.csv")
methods_tab <- read_tab("method_results.csv")
iv_tab <- read_tab("iv_results.csv")
traj_tab <- read_tab("iv_trajectories.csv")
pct <- function(v) 100 * (v - 1)

# The main IV estimate is the ensemble (NN-GLS) at alpha = 0.20.
main_label <- "NN-GLS, alpha 0.20"
main_iv <- main_tab %>% filter(method %in% c("IV-TPS", "IV-GL")) %>%
  inner_join(iv_tab %>% filter(estimator == main_label), by = c("cutoff", "adjustment", "method"))
stopifnot(nrow(main_iv) > 0, all(abs(main_iv$psi.x - main_iv$psi.y) < 1e-12))
message("Main IV estimator: ", main_label, "; figures in ", images_dir)

adjustment_labels <- c(without_covariates = "Without measured covariates",
                       with_covariates = "With measured covariates")
basis_labels <- c("IV-TPS" = "Thin plate spline", "IV-GL" = "Graph Laplacian")
cutoff_levels <- sort(unique(traj_tab$cutoff))
cutoff_labels <- setNames(sprintf("Cutoff %s µg/m³", cutoff_levels), cutoff_levels)
label_rows <- function(d) mutate(d,
  adjustment_label = factor(adjustment_labels[adjustment], levels = adjustment_labels),
  basis_label = factor(basis_labels[method], levels = basis_labels),
  cutoff_label = factor(cutoff_labels[as.character(cutoff)], levels = cutoff_labels))

# ---- Trajectories ------------------------------------------------------------
traj_plot <- traj_tab %>%
  left_join(iv_tab %>% filter(estimator == main_label) %>% select(cutoff, adjustment, method, k_hat),
            by = c("cutoff", "adjustment", "method")) %>%
  mutate(accepted = in_rule & !is.na(k_hat) & k <= k_hat) %>% label_rows()
panel_keys <- traj_plot %>% distinct(cutoff, cutoff_label, adjustment, adjustment_label, method, basis_label)
region <- traj_plot %>% filter(accepted) %>%
  group_by(cutoff, cutoff_label, adjustment, adjustment_label, method, basis_label) %>%
  summarise(k0 = min(k), k_hat = max(k), .groups = "drop")
oracle_ref <- methods_tab %>% filter(method == "Oracle") %>% select(cutoff, psi, ci_lower, ci_upper) %>%
  inner_join(panel_keys, by = "cutoff")
baseline_ref <- methods_tab %>% filter(method == "Baseline") %>% select(cutoff, adjustment, psi) %>%
  inner_join(panel_keys, by = c("cutoff", "adjustment"))
k_range <- range(traj_plot$k)

make_traj_plot <- function(keep, rows, title = NULL, ylim = NULL, base = 15, scales = "fixed",
                           pt = 3, zero = TRUE) {
  sub <- function(d) d[keep(d), , drop = FALSE]
  ggplot(sub(traj_plot), aes(k, pct(psi))) +
    {if (zero) geom_hline(yintercept = 0, colour = "gray75")} +
    geom_rect(data = sub(region), aes(xmin = k0 - 0.5, xmax = k_hat + 0.5), ymin = -Inf, ymax = Inf,
              inherit.aes = FALSE, fill = "grey50", alpha = 0.12) +
    geom_rect(data = sub(oracle_ref), aes(ymin = pct(ci_lower), ymax = pct(ci_upper)), xmin = -Inf, xmax = Inf,
              inherit.aes = FALSE, fill = "forestgreen", alpha = 0.10) +
    geom_hline(data = sub(oracle_ref), aes(yintercept = pct(psi)), colour = "forestgreen", linewidth = 0.8) +
    geom_hline(data = sub(baseline_ref), aes(yintercept = pct(psi)), linetype = "dotted", colour = "gray35") +
    geom_vline(data = sub(region), aes(xintercept = k_hat), linetype = "dashed", colour = "#D7301F",
               linewidth = 0.7, alpha = 0.6) +
    geom_line(colour = "#2C7FB8", linewidth = 0.8) +
    geom_errorbar(aes(ymin = pct(ci_lower), ymax = pct(ci_upper)), width = 0.15, colour = "gray40", linewidth = pt / 6) +
    geom_point(aes(fill = accepted), shape = 21, size = pt, colour = "#2C7FB8") +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#D7301F"), guide = "none") +
    scale_x_continuous(breaks = if (diff(k_range) <= 15) seq(k_range[1], k_range[2]) else
      function(l) { b <- scales::breaks_pretty()(l); b[b == round(b)] }) +
    facet_grid(rows, scales = scales, labeller = traj_labeller) +
    labs(x = expression("Number of spatial basis functions used to approximate the instrumental variation, " * italic(k)),
         y = "Change in mortality rate (%)", title = title) +
    # coord_cartesian zooms without dropping points (ylim() would remove
    # out-of-range estimates and break the lines and error bars).
    coord_cartesian(ylim = ylim) +
    scale_y_continuous(breaks = if (is.null(ylim)) scales::breaks_pretty(n = 4) else scales::breaks_width(2.5)) +
    theme_classic(base_size = base) +
    theme(strip.background = element_blank(), strip.text = element_text(size = rel(1)),
          legend.position = "none", plot.title = element_text(hjust = 0.5))
}
# The adjustment strip ("With measured covariates") is only drawn when the
# results contain both adjustments.
one_adj <- length(unique(traj_plot$adjustment)) == 1L
traj_labeller <- labeller(cutoff = function(x) paste0("c = ", x, " \u00b5g/m\u00b3"))
row_var <- if (one_adj) . ~ basis_label else adjustment_label ~ basis_label
# All cutoffs in one figure: rows are cutoffs, columns are bases; each row has
# its own y range.
for (adj in unique(traj_plot$adjustment)) {
  p <- make_traj_plot(function(d) d$adjustment == adj, cutoff ~ basis_label,
                      ylim = NULL, base = 11, scales = "free_y", pt = 1.4, zero = FALSE) +
    labs(x = expression("Number of basis functions approximating the instrumental variation, " * italic(k))) +
    theme(panel.spacing.y = unit(0.6, "lines"), strip.text.y = element_text(angle = 0))
  name <- file.path(images_dir, paste0("da_trajectory_all_cutoffs", if (one_adj) "" else paste0("_", adj)))
  ggsave(paste0(name, ".pdf"), p, width = 7.5, height = 10, device = cairo_pdf, bg = "white")
  ggsave(paste0(name, ".png"), p, width = 7.5, height = 10, dpi = 300, bg = "white")
}

# ---- Estimates across cutoffs ------------------------------------------------
method_levels <- c("Oracle", "Baseline", "Spatial coordinates", "IV-TPS", "IV-GL")
method_colours <- c("Oracle" = "forestgreen", "Baseline" = "red3", "Spatial coordinates" = "grey45",
                    "IV-TPS" = "#3182BD", "IV-GL" = "#E6550D")
base_size <- 10
for (adj in intersect(names(adjustment_labels), main_tab$adjustment)) {
  d <- bind_rows(main_tab %>% filter(adjustment == adj),
                 main_tab %>% filter(method == "Oracle") %>% mutate(adjustment = adj)) %>%
    mutate(method = factor(method, levels = method_levels)) %>%
    filter(is.finite(psi), is.finite(ci_lower), is.finite(ci_upper))
  p <- ggplot(d, aes(method, pct(psi), ymin = pct(ci_lower), ymax = pct(ci_upper), colour = method)) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_errorbar(width = 0.3, linewidth = 0.4) +
    geom_point(size = 1.3) +
    facet_grid(~ cutoff, labeller = label_bquote(cols = .(cutoff) ~ mu * plain(g) / plain(m)^3)) +
    scale_colour_manual(values = method_colours, name = NULL, drop = FALSE) +
    labs(x = NULL, y = "Change in mortality rate (%)") +
    theme_classic(base_size = base_size) +
    theme(strip.background = element_blank(), strip.text = element_text(size = base_size - 1),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.spacing.x = unit(0.4, "lines"),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"))
  name <- file.path(images_dir, paste0("da_estimates_across_cutoffs", if (one_adj) "" else paste0("_", adj)))
  ggsave(paste0(name, ".pdf"), p, width = 6.5, height = 2.6, device = cairo_pdf, bg = "white")
  ggsave(paste0(name, ".png"), p, width = 6.5, height = 2.6, dpi = 600, bg = "white")
}
message("Wrote da_trajectory_all_cutoffs and da_estimates_across_cutoffs in ", images_dir)
