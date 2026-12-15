# Estimates as k varies for five datasets, with k-hat (Figure 2: main;
# Figure S3: supp).
# Usage: Rscript plot_trajectories.R main|supp

suppressMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1L) args[[1]] else "main"
results_dir <- if (length(args) >= 2L) args[[2]] else "results_final"
stopifnot(mode %in% c("main", "supp"))

m_basis <- 999L
alpha_label <- "0.20"
scenario_labels <- c(LS = "Mechanism 1", MS = "Mechanism 2", twoU = "Mechanism 3",
                     coordnoise = "Mechanism 4", stateJump = "Mechanism 5")
option_labels <- c(linear = "linear", tanh = "nonlinear")
methods <- c("IV-TPS", "IV-GL")
method_cols <- c("IV-TPS" = "#9ECAE1", "IV-GL" = "#FDAE6B")

if (mode == "main") {
  plot_scenarios <- c("LS", "MS"); plot_options <- "linear"
  out_path <- "images/sensitivity_selection_main_print.pdf"
} else {
  plot_scenarios <- names(scenario_labels); plot_options <- c("linear", "tanh")
  out_path <- "images/sensitivity_selection_print.pdf"
}

# ---- Trajectories (replicates 1-5) ----
traj <- do.call(rbind, lapply(list.files(file.path(results_dir, "trajectories"),
                                         pattern = "\\.csv$", full.names = TRUE), read.csv))
if (!exists("plot_reps")) plot_reps <- unique(traj$rep)
traj <- traj[traj$scenario %in% plot_scenarios & traj$option %in% plot_options &
               traj$method %in% methods & traj$rep %in% plot_reps, ]

# ---- Per-dataset results: k-hat, ensemble estimate, k_0 ----
files <- list.files(results_dir, pattern = "^[A-Za-z0-9]+_[a-z]+_iv(tps|gl)_r[0-9]+\\.csv$", full.names = TRUE)
res <- do.call(rbind, lapply(files, function(f) {
  d <- read.csv(f)
  d[d$method %in% methods, c("scenario", "option", "method", "rep", "psi", "n_ac", "n_ac0", "psi_true")]
}))
res <- res[res$scenario %in% plot_scenarios & res$option %in% plot_options & !is.na(res$n_ac) &
             res$method %in% methods, ]
res$k_hat <- m_basis - res$n_ac
res$k0 <- m_basis - res$n_ac0

# ---- Replicates 1-5: accepted part of the trajectory, k-hat, ensemble ----
key <- c("scenario", "option", "method", "rep")
reps <- res[res$rep %in% unique(traj$rep), c(key, "psi", "k_hat", "k0")]
names(reps)[names(reps) == "psi"] <- "psi_nngls"
traj <- merge(traj, reps, by = key)
selected_pts <- traj[traj$k == traj$k_hat, ]

# Check: the trajectory at k-hat equals the "last k" estimate in the result files.
lastk <- do.call(rbind, lapply(files, function(f) {
  d <- read.csv(f)
  d[d$method %in% paste0(methods, " (last k, alpha ", alpha_label, ")") &
      d$rep %in% unique(traj$rep), c("scenario", "option", "method", "rep", "psi")]
}))
lastk$method <- sub(" \\(.*", "", lastk$method)
chk <- merge(selected_pts[, c(key, "psi")], lastk, by = key)
stopifnot(nrow(chk) == nrow(selected_pts))
message("Check: trajectory at k-hat vs last-k estimate, max difference ", signif(max(abs(chk$psi.x - chk$psi.y)), 3))
if (max(abs(chk$psi.x - chk$psi.y)) > 1e-8)
  warning("trajectory at k-hat differs from the last-k estimate by up to ", max(abs(chk$psi.x - chk$psi.y)))

# ---- Horizontal lines: truth and mean baseline ----
truth <- unique(res[, c("scenario", "option", "psi_true")])
base <- do.call(rbind, lapply(list.files(results_dir, "_noniv_r[0-9]+\\.csv$", full.names = TRUE), function(f) {
  d <- read.csv(f)
  d[d$method == "baseline", c("scenario", "option", "psi")]
}))
base <- aggregate(psi ~ scenario + option,
                  base[base$scenario %in% plot_scenarios & base$option %in% plot_options, ], mean)
hlines <- rbind(
  data.frame(scenario = truth$scenario, option = truth$option, y = truth$psi_true, line = "truth"),
  data.frame(scenario = base$scenario, option = base$option, y = base$psi, line = "baseline"))
hlines <- merge(hlines, data.frame(method = methods))

# ---- Histogram band below the trajectories ----
# main: one band per panel; supp: rows (mechanisms) share a y axis, so one band per row.
band <- 0.22
gap <- 0.03
group_vars <- if (mode == "main") c("scenario", "option", "method") else "scenario"
yvals <- rbind(traj[, c("scenario", "option", "method")], hlines[, c("scenario", "option", "method")])
yvals$y <- c(traj$psi, hlines$y)
range_tab <- do.call(rbind, lapply(split(yvals, yvals[group_vars], drop = TRUE), function(d) {
  r <- range(d$y)
  h <- diff(r) / (1 - band - gap)
  out <- d[1, group_vars, drop = FALSE]
  out$band_top <- r[1] - gap * h
  out$band_bottom <- r[1] - (gap + band) * h
  out
}))

hist_rects <- do.call(rbind, lapply(split(res, res[c("scenario", "option", "method")], drop = TRUE), function(d) {
  tr <- traj[traj$scenario == d$scenario[1] & traj$option == d$option[1] & traj$method == d$method[1], ]
  xr <- range(c(d$k_hat, tr$k))
  width <- max(1, diff(xr) / 40)
  breaks <- seq(xr[1] - width / 2, xr[2] + width, by = width)
  counts <- hist(d$k_hat, breaks = breaks, plot = FALSE)$counts
  rr <- merge(d[1, c("scenario", "option", "method")], range_tab)
  keep <- counts > 0
  data.frame(scenario = d$scenario[1], option = d$option[1], method = d$method[1],
             xmin = head(breaks, -1)[keep], xmax = tail(breaks, -1)[keep],
             ymin = rr$band_bottom,
             ymax = rr$band_bottom + (rr$band_top - rr$band_bottom) * counts[keep] / max(counts))
}))
band_lines <- merge(unique(hist_rects[, c("scenario", "option", "method")]), range_tab)

# ---- Panel labels ----
relabel <- function(df) {
  df$scenario_lab <- factor(scenario_labels[df$scenario], levels = scenario_labels[plot_scenarios])
  if (mode == "main") {
    lv <- as.vector(t(outer(scenario_labels[plot_scenarios], methods, paste, sep = ", ")))
    df$panel <- factor(paste(scenario_labels[df$scenario], df$method, sep = ", "), levels = lv)
  } else {
    lv <- c("IV-TPS, linear", "IV-GL, linear", "IV-TPS, nonlinear", "IV-GL, nonlinear")
    df$column <- factor(paste0(df$method, ", ", option_labels[df$option]), levels = lv)
  }
  df
}
traj <- relabel(traj); traj$rep <- factor(traj$rep)
selected_pts <- relabel(selected_pts); selected_pts$rep <- factor(selected_pts$rep)
hlines <- relabel(hlines)
hist_rects <- relabel(hist_rects)
band_lines <- relabel(band_lines)

base_size <- if (mode == "main") 10 else 9
pt_size <- if (mode == "main") 2.2 else 1.6
line_w <- if (mode == "main") 0.4 else 0.3

p <- ggplot() +
  geom_rect(data = hist_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = method),
            alpha = 0.9, inherit.aes = FALSE, show.legend = FALSE) +
  geom_hline(data = band_lines, aes(yintercept = band_bottom), colour = "grey60", linewidth = 0.3) +
  geom_hline(data = hlines, aes(yintercept = y, linetype = line), colour = ifelse(hlines$line == "truth", "grey30", "#D62728"),
             linewidth = 0.45, key_glyph = "path") +
  geom_line(data = traj, aes(k, psi, group = rep, colour = rep), alpha = 0.85, linewidth = line_w) +
  geom_point(data = selected_pts, aes(k, psi, colour = rep, shape = "selected"), size = pt_size) +
  scale_colour_manual(values = setNames(RColorBrewer::brewer.pal(5, "Set1"), 1:5), guide = "none") +
  scale_shape_manual(name = NULL, values = c(selected = 18),
                     labels = expression(paste("Selected ", hat(italic(k))))) +
  scale_linetype_manual(name = NULL, values = c(truth = "dotted", baseline = "dashed"),
                        breaks = c("truth", "baseline"),
                        labels = c(truth = expression(paste("True ", psi)), baseline = "Mean baseline")) +
  scale_fill_manual(name = expression(paste(hat(italic(k)), " across datasets:")), values = method_cols,
                    breaks = methods) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_y_continuous(n.breaks = 4) +
  guides(shape = guide_legend(order = 1, override.aes = list(size = 3, colour = "black")),
         linetype = guide_legend(order = 4, override.aes = list(colour = c("grey30", "#D62728"))),
         fill = guide_legend(order = 5, keywidth = unit(0.9, "lines"), keyheight = unit(0.6, "lines"))) +
  labs(x = expression(paste("Number of spatial basis functions used to approximate the instrumental variation, ", italic(k))),
       y = if (mode == "main") "Truncated exposure\neffect estimate" else "Truncated exposure effect estimate") +
  theme_classic(base_size = base_size) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8), strip.clip = "off",
        axis.line = element_line(linewidth = 0.4),
        legend.position = "top", legend.key.width = unit(2.2, "lines"),
        legend.text = element_text(size = 7.5), legend.title = element_text(size = 7.5),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        legend.spacing.x = unit(8, "pt"))

if (mode == "main") {
  p <- p + facet_wrap(~ panel, nrow = 1, scales = "free") +
    theme(panel.spacing.x = unit(1.2, "lines"), legend.box = "horizontal")
  width <- 6.5; height <- 3.0
} else {
  p <- p + ggh4x::facet_grid2(scenario_lab ~ column, scales = "free", independent = "x") +
    theme(panel.spacing.x = unit(0.8, "lines"), panel.spacing.y = unit(0.6, "lines"),
          axis.text = element_text(size = 6.5), legend.box = "horizontal")
  width <- 6.5; height <- 1.5 * length(plot_scenarios) + 0.8
}

dir.create(dirname(out_path), showWarnings = FALSE)
ggsave(out_path, p, width = width, height = height, device = cairo_pdf, bg = "white")
ggsave(sub("\\.pdf$", ".png", out_path), p, width = width, height = height, dpi = 200, bg = "white")
message("Wrote ", out_path)
