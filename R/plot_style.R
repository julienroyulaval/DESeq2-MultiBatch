# Shared look of every figure in the guides and the README.
#
#   colour          sex: XX orange, XY blue (genotype: c1 green, c2 purple)
#   filled symbol   batch A          open symbol   batch B
#   circle          XX               triangle      XY
#   black           a result over many genes, or an estimate
#
# Needs ggplot2 and patchwork. Source it from any script of this repository.

library(ggplot2)
library(patchwork)

sex_colours      <- c(XX = "#C8641B", XY = "#2F5D8A")
genotype_colours <- c(c1 = "#1B7F6B", c2 = "#8E4B9E")
warning_colour   <- "#B2182B"   # only to point at a problem

group_levels  <- c("XX, batch A", "XX, batch B", "XY, batch A", "XY, batch B")
group_colours <- setNames(rep(unname(sex_colours), each = 2), group_levels)
group_shapes  <- setNames(c(16, 1, 17, 2), group_levels)

theme_multibatch <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title       = element_text(size = base_size, margin = margin(b = 8)),
      plot.title.position = "plot",
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 2, colour = "grey20"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.4),
      strip.background = element_blank(),
      strip.text       = element_text(size = base_size, face = "bold", hjust = 0),
      strip.text.y     = element_text(angle = 0),
      panel.spacing    = unit(16, "pt"),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = base_size - 1))
}
theme_set(theme_multibatch())

fmt <- function(x, digits = 2) formatC(round(x, digits) + 0, format = "f", digits = digits)   # + 0: no "-0.00"

# One label per sample: "XX, batch A", and so on
sample_group <- function(coldata)
  factor(paste0(toupper(coldata$Sex), ", batch ", toupper(coldata$Batch)), group_levels)

scale_group <- function() list(
  scale_colour_manual(values = group_colours, drop = FALSE),
  scale_shape_manual(values = group_shapes, drop = FALSE))

# Spread the points of a group evenly, so that each one can be seen
spread <- function(group, step = 0.07)
  ave(seq_along(group), group, FUN = function(i) (seq_along(i) - (length(i) + 1) / 2) * step)

# PCA of the 500 most variable genes. `x` holds log-scale values (VST).
pca_scores <- function(x, coldata, ntop = 500) {
  v   <- apply(x, 1, var)
  top <- order(v, decreasing = TRUE)[seq_len(min(ntop, length(v)))]
  p   <- prcomp(t(x[top, ]))
  # fixed orientation (XY to the right, genotype c1 on top), so that panels can be compared
  s1 <- sign(mean(p$x[coldata$Sex == "xy", 1]))
  s2 <- sign(mean(p$x[coldata$Genotype == "c1", 2]))
  d <- data.frame(coldata, PC1 = s1 * p$x[, 1], PC2 = s2 * p$x[, 2], Group = sample_group(coldata))
  attr(d, "percent") <- round(100 * p$sdev^2 / sum(p$sdev^2))
  d
}

plot_pca <- function(x, coldata, title = NULL, limits = NULL) {
  d <- pca_scores(x, coldata)
  pct <- attr(d, "percent")
  ggplot(d, aes(PC1, PC2, colour = Group, shape = Group)) +
    geom_point(size = 2.6, stroke = 1.1) +
    scale_group() +
    coord_equal(xlim = limits, ylim = limits) +
    labs(title = title, x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)")) +
    theme(panel.grid.major.y = element_blank())
}

# Several panels in a row, with one legend
in_a_row <- function(...) wrap_plots(..., nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")

# One gene: every sample is a point, the bar and the number are the group mean.
#   x       label of the group on the x axis (a factor, one value per sample)
#   panel   optional panel (a factor)
plot_gene <- function(values, coldata, x, panel = NULL, title = NULL, digits = 0,
                      log_axis = TRUE, y = "Normalized count (log scale)") {
  d <- data.frame(value = as.numeric(values), x = droplevels(factor(x)), Group = sample_group(coldata))
  d$panel <- if (is.null(panel)) "" else panel
  cell <- paste(d$panel, d$x)
  d$pos <- as.numeric(d$x) + spread(cell)
  m <- aggregate(value ~ x + panel, d, mean)
  m$pos <- as.numeric(m$x)
  p <- ggplot(d, aes(pos, value)) +
    geom_segment(data = m, aes(x = pos - 0.28, xend = pos + 0.28, yend = value),
                 linewidth = 0.8, colour = "grey25") +
    geom_point(aes(colour = Group, shape = Group), size = 2.4, stroke = 1) +
    geom_text(data = m, aes(x = pos + 0.32, label = fmt(value, digits)), hjust = 0, size = 3.7) +
    scale_colour_manual(values = group_colours) + scale_shape_manual(values = group_shapes) +
    scale_x_continuous(breaks = seq_along(levels(d$x)), labels = levels(d$x),
                       limits = c(0.55, nlevels(d$x) + 0.7)) +
    labs(title = title, x = NULL, y = y)
  if (log_axis) p <- p + scale_y_log10()
  if (!is.null(panel)) p <- p + facet_wrap(~ panel)
  p
}

# The experiment: which plants are treated, in which batch, on which day
plot_design <- function() {
  d <- expand.grid(Sex = c("XX", "XY"), Batch = c("Batch A", "Batch B"), Day = c("Day 0", "Day 1"))
  treated <- d$Day == "Day 1" & (d$Sex == "XY") == (d$Batch == "Batch A")
  d$Status <- ifelse(treated, "treated", "control")
  d$label  <- paste0(d$Sex, "\n", d$Status, "\nn = 6")
  ggplot(d, aes(Sex, 1)) +
    geom_tile(aes(fill = Sex, alpha = Status), colour = "white", linewidth = 2) +
    geom_text(aes(label = label, colour = Status), size = 4, lineheight = 1.05) +
    facet_grid(Batch ~ Day, switch = "y") +
    scale_fill_manual(values = sex_colours) +
    scale_alpha_manual(values = c(control = 0.18, treated = 1)) +
    scale_colour_manual(values = c(control = "black", treated = "white")) +
    labs(x = NULL, y = NULL) +
    theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(),
          axis.line = element_blank(), panel.grid.major.y = element_blank(),
          strip.text = element_text(hjust = 0.5), strip.text.y.left = element_text(angle = 0))
}

# Estimates with their 95% confidence interval, one per row.
# `d` has the columns label, lfc and se. `expected` draws a dotted line at that value.
plot_estimates <- function(d, title = NULL, expected = NULL, x = "log2 fold change (bar: 95% confidence interval)") {
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  ggplot(d, aes(lfc, label)) +
    geom_vline(xintercept = 0, colour = "grey50", linetype = 2) +
    (if (!is.null(expected)) geom_vline(xintercept = expected, linetype = 3, linewidth = 0.8)) +
    geom_errorbar(aes(xmin = lfc - 1.96 * se, xmax = lfc + 1.96 * se), width = 0.15,
                  orientation = "y") +
    geom_point(size = 3) +
    geom_label(aes(label = fmt(lfc)), vjust = -0.45, size = 3.7, fill = "white", linewidth = 0,
               label.padding = unit(1.5, "pt")) +
    labs(title = title, x = x, y = NULL) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.4))
}

# The weights of one or more contrasts, as a table of tiles.
#   contrasts   named list of contrast vectors (all with the same coefficients)
#   leaks       coefficients that should have a weight of 0: outlined in red if they do not
#   panel       optional panel title for each contrast
plot_weights <- function(contrasts, coefficients, leaks = NULL, panel = NULL, title = NULL) {
  d <- do.call(rbind, lapply(seq_along(contrasts), function(i)
    data.frame(method = names(contrasts)[i], coef = coefficients, w = round(as.numeric(contrasts[[i]]), 3),
               panel = if (is.null(panel)) "" else panel[i])))
  d <- d[d$coef %in% unique(d$coef[d$w != 0]), ]
  d$coef   <- factor(d$coef, levels = rev(coefficients))
  d$method <- factor(d$method, levels = unique(d$method))
  d$panel  <- factor(d$panel, levels = unique(d$panel))
  p <- ggplot(d, aes(method, coef)) +
    geom_tile(aes(fill = abs(w)), colour = "white", linewidth = 1.5) +
    geom_tile(data = d[d$coef %in% leaks & d$w != 0, ], fill = NA, colour = warning_colour,
              linewidth = 1.1, width = 0.93, height = 0.9) +
    geom_text(aes(label = format(w, drop0trailing = TRUE, trim = TRUE), colour = abs(w) > 0.6), size = 4) +
    scale_fill_gradient(low = "grey96", high = "grey30", limits = c(0, 1), guide = "none") +
    scale_colour_manual(values = c("black", "white"), guide = "none") +
    labs(title = title, x = NULL, y = NULL) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid.major.y = element_blank())
  if (!is.null(panel)) p <- p + facet_wrap(~ panel)
  p
}
