# Average ensemble weight by share of exposure variance in the adjustment
# (Figure S4).
# Usage: Rscript plot_weights.R

suppressMessages(library(ggplot2))

settings <- list(results = "results_final", alpha = "0.2",
                 scenarios = "LS,MS,twoU,coordnoise,stateJump", options = "linear,tanh",
                 out = "images/nngls_weights_print", bin = "0.025")
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(settings)) stop("Unknown argument: ", a)
  settings[[kv[1]]] <- kv[2]
}
alpha <- as.numeric(settings$alpha)
bin <- as.numeric(settings$bin)
scenario_levels <- strsplit(settings$scenarios, ",")[[1]]
option_levels <- strsplit(settings$options, ",")[[1]]

scenario_labels <- c(LS = "Mechanism 1", MS = "Mechanism 2", twoU = "Mechanism 3",
                     coordnoise = "Mechanism 4", stateJump = "Mechanism 5")
option_labels <- c(linear = "linear", tanh = "nonlinear")
basis_colours <- c("IV-TPS" = "#3182BD", "IV-GL" = "#E6550D")  # as in the other figures

files <- list.files(file.path(settings$results, "weights"), "\\.csv$", full.names = TRUE)
if (!length(files)) stop("No weight files in ", file.path(settings$results, "weights"))
w <- do.call(rbind, lapply(files, read.csv))
w <- w[abs(w$alpha - alpha) < 1e-9 & w$scenario %in% scenario_levels & w$option %in% option_levels, ]
if (!nrow(w)) stop("No weights for alpha = ", alpha)

# Bin centres; exposure R^2 at k_0 is just above 0.5, so it joins the top bin.
# (R^2 at n_ac = 1 is 0 up to rounding, so clamp at the first bin.)
w$xvar <- pmax(pmin(floor(w$exposure_R2 / bin), floor(0.5 / bin - 1e-9)), 0) * bin + bin / 2
n_data <- aggregate(rep ~ scenario + option + method, w, function(r) length(unique(r)))
names(n_data)[4] <- "n_datasets"
agg <- aggregate(weight ~ scenario + option + method + xvar, w, sum)
agg <- merge(agg, n_data)
agg$share <- agg$weight / agg$n_datasets

# Rows: mechanisms. Columns: method x outcome model, ordered as in the
# supplementary trajectory figure (IV-TPS linear, IV-GL linear, then nonlinear).
prep <- function(d) {
  d$scenario_lab <- factor(scenario_labels[d$scenario], levels = scenario_labels[scenario_levels])
  d$column <- factor(paste0(d$method, ", ", option_labels[d$option]),
                     levels = as.vector(outer(names(basis_colours), option_labels[option_levels], paste, sep = ", ")))
  d$method <- factor(d$method, levels = names(basis_colours))
  d
}
agg <- prep(agg)

base_size <- 10
p <- ggplot(agg, aes(xvar, share, fill = method)) +
  geom_col(width = 0.85 * bin) +
  facet_grid(scenario_lab ~ column) +
  scale_fill_manual(values = basis_colours, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(y = "Average ensemble weight") +
  theme_classic(base_size = base_size) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8),
        axis.text = element_text(size = 6.5), axis.line = element_line(linewidth = 0.4),
        panel.spacing.x = unit(0.8, "lines"), panel.spacing.y = unit(0.6, "lines"))
p <- p + geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  scale_x_reverse(limits = c(0.5 + bin, 0), breaks = c(0.5, 0.25, 0), labels = c("0.5", "0.25", "0")) +
  labs(x = expression("Share of exposure variance explained by the adjustment basis functions (" * k[0] * " at 0.5)"))

n_rows <- nlevels(droplevels(agg$scenario_lab))
height <- 1.5 * n_rows + 0.8                    # as in the supplementary trajectory figure
dir.create(dirname(settings$out), showWarnings = FALSE, recursive = TRUE)
stem <- settings$out
ggsave(paste0(stem, ".pdf"), p, width = 6.5, height = height, device = cairo_pdf, bg = "white")
ggsave(paste0(stem, ".png"), p, width = 6.5, height = height, dpi = 300, bg = "white")
message("Wrote ", stem, ".{pdf,png} (", paste(sprintf("%s %s %s: %d datasets", n_data$scenario, n_data$option,
                                                     n_data$method, n_data$n_datasets), collapse = "; "), ")")
