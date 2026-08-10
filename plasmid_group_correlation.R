library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# ============================================================
# 1. Read input
# ============================================================

df <- read.delim(
  "plasmid_group_correlation.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# ============================================================
# 2. Parameters
# ============================================================

# Color grouping variable. Options: "group" or "ecosystem".
color_by <- "group"

# Continuous variables included in the matrix.
value_cols <- c(
  "log2_length",
  "IS_per_100K",
  "ARG_per_100K",
  "replicon_count"
)

label_map <- c(
  log2_length = "log2 length",
  IS_per_100K = "IS per 100 kb",
  ARG_per_100K = "ARG per 100 kb",
  replicon_count = "Replicon count",
  group = "Group"
)

var_label <- function(x) {
  if (x %in% names(label_map)) {
    label_map[[x]]
  } else {
    x
  }
}

# ============================================================
# 3. Data preparation
# ============================================================

df <- df %>%
  mutate(
    ecosystem = na_if(ecosystem, "NA"),
    plot_group = .data[[color_by]],
    plot_group = na_if(plot_group, "NA"),
    plot_group = factor(plot_group)
  ) %>%
  mutate(
    across(all_of(value_cols), as.numeric)
  ) %>%
  filter(!is.na(plot_group)) %>%
  filter(if_any(all_of(value_cols), ~ !is.na(.x)))

valid_value_cols <- value_cols[
  sapply(value_cols, function(x) {
    v <- df[[x]]
    v <- v[!is.na(v)]
    length(unique(v)) > 1
  })
]

if (length(valid_value_cols) < 2) {
  stop("Fewer than two continuous variables have enough variation for correlation analysis.")
}

plot_df <- df %>%
  select(all_of(valid_value_cols), plot_group) %>%
  rename(group = plot_group)

plot_df$group <- factor(plot_df$group)
group_levels <- levels(plot_df$group)

# ============================================================
# 4. Colors and theme
# ============================================================

base_colors <- c(
  "#4C6A9C",
  "#58B6C1",
  "#E69F00",
  "#00A087",
  "#D55E00",
  "#CC79A7",
  "#7E6148",
  "#B09C85",
  "#8DA0CB",
  "#A6D854"
)

if (length(group_levels) > length(base_colors)) {
  base_colors <- grDevices::rainbow(length(group_levels))
}

group_colors <- setNames(base_colors[seq_along(group_levels)], group_levels)

theme_matrix <- function(base_size = 6.5) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      plot.title = element_text(size = base_size + 0.2, face = "bold", hjust = 0.5),
      plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt")
    )
}

# ============================================================
# 5. Statistics helpers and source-data exports
# ============================================================

star_from_p <- function(p) {
  if (is.na(p)) {
    ""
  } else if (p < 0.001) {
    "***"
  } else if (p < 0.01) {
    "**"
  } else if (p < 0.05) {
    "*"
  } else {
    ""
  }
}

calc_spearman <- function(x, y) {
  ok <- complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]

  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) {
    return(data.frame(n = length(x), rho = NA_real_, p_value = NA_real_))
  }

  test <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))

  data.frame(
    n = length(x),
    rho = unname(test$estimate),
    p_value = test$p.value
  )
}

pair_list <- combn(valid_value_cols, 2, simplify = FALSE)
cor_rows <- list()

for (cohort in c("All", group_levels)) {
  if (cohort == "All") {
    sub_df <- plot_df
  } else {
    sub_df <- plot_df[plot_df$group == cohort, , drop = FALSE]
  }

  for (pair in pair_list) {
    out <- calc_spearman(sub_df[[pair[1]]], sub_df[[pair[2]]])
    cor_rows[[length(cor_rows) + 1]] <- data.frame(
      cohort = cohort,
      variable_x = pair[1],
      variable_y = pair[2],
      n = out$n,
      spearman_rho = out$rho,
      p_value = out$p_value,
      significance = star_from_p(out$p_value)
    )
  }
}

cor_stats <- do.call(rbind, cor_rows)

write.table(
  cor_stats,
  "plasmid_group_spearman_stats.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

summary_rows <- list()

for (cohort in c("All", group_levels)) {
  if (cohort == "All") {
    sub_df <- plot_df
  } else {
    sub_df <- plot_df[plot_df$group == cohort, , drop = FALSE]
  }

  for (var in valid_value_cols) {
    v <- sub_df[[var]]
    v <- v[!is.na(v)]
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      cohort = cohort,
      variable = var,
      n_nonmissing = length(v),
      mean = if (length(v) > 0) mean(v) else NA_real_,
      median = if (length(v) > 0) median(v) else NA_real_,
      q1 = if (length(v) > 0) unname(quantile(v, 0.25)) else NA_real_,
      q3 = if (length(v) > 0) unname(quantile(v, 0.75)) else NA_real_
    )
  }
}

variable_summary <- do.call(rbind, summary_rows)

write.table(
  variable_summary,
  "plasmid_group_variable_summary.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# 6. Panel functions
# ============================================================

cor_label_panel <- function(xvar, yvar) {
  x <- plot_df[[xvar]]
  y <- plot_df[[yvar]]

  overall <- calc_spearman(x, y)
  overall_label <- if (is.na(overall$rho)) {
    "All: NA"
  } else {
    paste0("All: ", sprintf("%.3f", overall$rho), star_from_p(overall$p_value))
  }

  labels <- lapply(group_levels, function(gr) {
    idx <- plot_df$group == gr
    out <- calc_spearman(x[idx], y[idx])
    if (is.na(out$rho)) {
      paste0(gr, ": NA")
    } else {
      paste0(gr, ": ", sprintf("%.3f", out$rho), star_from_p(out$p_value))
    }
  })

  label_df <- data.frame(
    label = c(overall_label, unlist(labels)),
    x = 0.04,
    y = seq(0.86, 0.16, length.out = length(group_levels) + 1),
    color = c("black", group_colors[group_levels]),
    fontface = c("plain", rep("bold", length(group_levels)))
  )

  ggplot(label_df, aes(x = x, y = y, label = label, color = color, fontface = fontface)) +
    geom_text(hjust = 0, size = 2.15, lineheight = 0.9, show.legend = FALSE) +
    scale_color_identity() +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"))
}

scatter_panel <- function(xvar, yvar) {
  ggplot(plot_df, aes(x = .data[[xvar]], y = .data[[yvar]], color = group, fill = group)) +
    geom_point(size = 0.22, alpha = 0.55, na.rm = TRUE) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.42,
      alpha = 0.12,
      na.rm = TRUE
    ) +
    scale_color_manual(values = group_colors) +
    scale_fill_manual(values = group_colors) +
    theme_matrix()
}

density_panel <- function(var) {
  ggplot(plot_df, aes(x = .data[[var]], color = group, fill = group)) +
    geom_density(alpha = 0.22, linewidth = 0.55, adjust = 1.1, na.rm = TRUE) +
    scale_color_manual(values = group_colors) +
    scale_fill_manual(values = group_colors) +
    theme_matrix()
}

box_panel <- function(var) {
  ggplot(plot_df, aes(x = group, y = .data[[var]], fill = group)) +
    geom_boxplot(
      width = 0.65,
      alpha = 0.85,
      outlier.shape = NA,
      na.rm = TRUE
    ) +
    scale_fill_manual(values = group_colors) +
    theme_matrix() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
}

hist_by_group_panel <- function(var) {
  ggplot(plot_df, aes(x = .data[[var]], fill = group)) +
    geom_histogram(bins = 25, alpha = 0.85, color = NA, na.rm = TRUE) +
    facet_grid(group ~ ., scales = "fixed", switch = "y") +
    scale_fill_manual(values = group_colors) +
    theme_matrix(base_size = 6) +
    theme(
      strip.background = element_blank(),
      strip.text.y.left = element_text(angle = 0, size = 5.5),
      axis.title = element_blank()
    )
}

group_bar_panel <- function() {
  ggplot(plot_df, aes(x = group, fill = group)) +
    geom_bar(alpha = 0.85, width = 0.75) +
    scale_fill_manual(values = group_colors) +
    theme_matrix() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
}

finalize_panel <- function(p, row_var, col_var, row_id, col_id, n_panels) {
  hide_x <- row_id != n_panels && col_var != "group"
  hide_y <- col_id != 1 && row_var != "group"

  p +
    labs(
      x = if (row_id == n_panels) var_label(col_var) else NULL,
      y = if (col_id == 1) var_label(row_var) else NULL,
      title = if (row_id == 1) var_label(col_var) else NULL
    ) +
    theme(
      plot.title = element_text(size = 6.8, face = "bold", hjust = 0.5),
      axis.text.x = if (hide_x) element_blank() else element_text(size = 5.5, angle = 45, hjust = 1),
      axis.ticks.x = if (hide_x) element_blank() else element_line(linewidth = 0.25),
      axis.text.y = if (hide_y) element_blank() else element_text(size = 5.5),
      axis.ticks.y = if (hide_y) element_blank() else element_line(linewidth = 0.25)
    )
}

# ============================================================
# 7. Draw the matrix
# ============================================================

matrix_vars <- c(valid_value_cols, "group")
n_panels <- length(matrix_vars)
panel_list <- list()

for (i in seq_along(matrix_vars)) {
  for (j in seq_along(matrix_vars)) {
    row_var <- matrix_vars[i]
    col_var <- matrix_vars[j]

    if (row_var == col_var) {
      panel <- if (row_var == "group") {
        group_bar_panel()
      } else {
        density_panel(row_var)
      }
    } else if (row_var != "group" && col_var != "group") {
      panel <- if (i > j) {
        scatter_panel(col_var, row_var)
      } else {
        cor_label_panel(col_var, row_var)
      }
    } else if (row_var == "group") {
      panel <- hist_by_group_panel(col_var)
    } else {
      panel <- box_panel(row_var)
    }

    panel_list[[length(panel_list) + 1]] <- finalize_panel(
      panel,
      row_var,
      col_var,
      i,
      j,
      n_panels
    )
  }
}

p <- wrap_plots(panel_list, ncol = n_panels) +
  plot_annotation(title = "Plasmid group correlation matrix")

# ============================================================
# 8. Save figure
# ============================================================

ggsave(
  "plasmid_group_correlation_matrix_new.pdf",
  p,
  width = 7.2,
  height = 7.2
)

ggsave(
  "plasmid_group_correlation_matrix_new.png",
  p,
  width = 7.2,
  height = 7.2,
  dpi = 600
)
