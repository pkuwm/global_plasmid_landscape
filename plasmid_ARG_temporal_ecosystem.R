library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(patchwork)

# ============================================================
# 1. Read data
# ============================================================

df <- read.delim(
  "plasmid_ARG_temporal_ecosystem.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

colnames(df) <- trimws(colnames(df))

df <- df[, !(is.na(colnames(df)) | colnames(df) == ""), drop = FALSE]

df <- df[, colSums(!is.na(df) & df != "") > 0, drop = FALSE]

print(colnames(df))

required_cols <- c(
  "PlasmidID",
  "date",
  "period",
  "ecosystem",
  "Rank_I_ARGs",
  "MRank_I_ARGs",
  "Rank_I_ARG_richness",
  "MRank_I_ARG_richness"
)

missing_cols <- setdiff(required_cols, colnames(df))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      paste(missing_cols, collapse = ", ")
    )
  )
}

# ============================================================
# 2. settings
# ============================================================

set.seed(123)

n_iter <- 999
min_n_required <- 5

rank_richness_col <- "Rank_I_ARG_richness"
mrank_richness_col <- "MRank_I_ARG_richness"

# ============================================================
# 3. period and ecosystem
# ============================================================

period_levels <- c(
  "before 2000",
  "Period A: 2001-2005",
  "Period B: 2006-2010",
  "Period C: 2011-2015",
  "Period D: 2016-2020",
  "Period E: 2021-2025"
)

ecosystem_levels <- c(
#  "Food",
#  "Livestock",
#  "Human",
#  "Plant",
#  "Natural Water",
#  "Wastewater",
#  "Wildlife",
#  "Soil",
#  "Extreme Env",
#  "Sediment"

"Human",
"Livestock",
"Food",
"Wastewater",
"Wildlife",
"Natural Water",
"Soil",
"Plant",
"Sediment",
"Extreme Env"
)

# ============================================================
# 4. colors
# ============================================================

arg_colors <- c(
  "Rank I ARGs" = "#C73745",
  "MRank I ARGs" = "#D98C2B"
)

period_colors <- c(
  "before 2000" = "#6FA8DC",
  "Period A: 2001-2005" = "#9FC5E8",
  "Period B: 2006-2010" = "#B4C7E7",
  "Period C: 2011-2015" = "#D9E2F3",
  "Period D: 2016-2020" = "#F4B6B6",
  "Period E: 2021-2025" = "#F8766D"
)

ecosystem_colors <- c(
  "Food" = "#4E79A7",
  "Livestock" = "#59A89C",
  "Human" = "#D73C4C",
  "Plant" = "#76B7B2",
  "Natural Water" = "#8FA6C1",
  "Wastewater" = "#B07AA1",
  "Wildlife" = "#EDC948",
  "Soil" = "#9C755F",
  "Extreme Env" = "#A0CBE8",
  "Sediment" = "#6B8E5A"
)

# ============================================================
# 5. Data
# ============================================================

df <- df %>%
  mutate(
    date = as.numeric(date),
    period = as.character(period),
    ecosystem = as.character(ecosystem),
    period = trimws(period),
    ecosystem = trimws(ecosystem),
    period = na_if(period, "NA"),
    ecosystem = na_if(ecosystem, "NA"),
    Rank_I_ARGs = as.numeric(Rank_I_ARGs),
    MRank_I_ARGs = as.numeric(MRank_I_ARGs),
    Rank_I_ARG_richness = as.numeric(Rank_I_ARG_richness),
    MRank_I_ARG_richness = as.numeric(MRank_I_ARG_richness)
  ) %>%
  filter(
    !is.na(date),
    !is.na(period),
    !is.na(ecosystem)
  ) %>%
  mutate(
    period = factor(period, levels = period_levels),
    ecosystem = factor(ecosystem, levels = ecosystem_levels)
  ) %>%
  filter(
    !is.na(period),
    !is.na(ecosystem)
  )

message("Remaining rows after filtering: ", nrow(df))

# ============================================================
# 6. copy_long
# ============================================================

copy_long <- df %>%
  select(
    PlasmidID,
    date,
    period,
    ecosystem,
    Rank_I_ARGs,
    MRank_I_ARGs
  ) %>%
  pivot_longer(
    cols = c(Rank_I_ARGs, MRank_I_ARGs),
    names_to = "ARG_type",
    values_to = "value"
  ) %>%
  mutate(
    ARG_type = recode(
      ARG_type,
      "Rank_I_ARGs" = "Rank I ARGs",
      "MRank_I_ARGs" = "MRank I ARGs"
    ),
    ARG_type = factor(ARG_type, levels = c("Rank I ARGs", "MRank I ARGs")),
    value = as.numeric(value)
  ) %>%
  filter(ARG_type %in% c("Rank I ARGs", "MRank I ARGs"))

# ============================================================
# 7. richness_long
# ============================================================

richness_long <- df %>%
  select(
    PlasmidID,
    date,
    period,
    ecosystem,
    all_of(rank_richness_col),
    all_of(mrank_richness_col)
  ) %>%
  rename(
    Rank_I_ARGs = all_of(rank_richness_col),
    MRank_I_ARGs = all_of(mrank_richness_col)
  ) %>%
  pivot_longer(
    cols = c(Rank_I_ARGs, MRank_I_ARGs),
    names_to = "ARG_type",
    values_to = "value"
  ) %>%
  mutate(
    ARG_type = recode(
      ARG_type,
      "Rank_I_ARGs" = "Rank I ARGs",
      "MRank_I_ARGs" = "MRank I ARGs"
    ),
    ARG_type = factor(ARG_type, levels = c("Rank I ARGs", "MRank I ARGs")),
    value = as.numeric(value)
  ) %>%
  filter(ARG_type %in% c("Rank I ARGs", "MRank I ARGs"))

print(table(copy_long$ARG_type, useNA = "ifany"))
print(table(richness_long$ARG_type, useNA = "ifany"))

# ============================================================
# 8. make_cor_label
# ============================================================

make_cor_label <- function(data, type_name) {
  
  tmp <- data %>%
    filter(ARG_type == type_name) %>%
    group_by(date) %>%
    summarise(
      mean_value = mean(value, na.rm = TRUE),
      .groups = "drop"
    )
  
  if (
    nrow(tmp) < 3 ||
    sd(tmp$date, na.rm = TRUE) == 0 ||
    sd(tmp$mean_value, na.rm = TRUE) == 0
  ) {
    return("r = NA   p = NA")
  }
  
  ct <- suppressWarnings(
    cor.test(tmp$date, tmp$mean_value, method = "pearson")
  )
  
  r <- unname(ct$estimate)
  p <- ct$p.value
  
  p_label <- ifelse(
    p < 0.001,
    "p < 0.001",
    paste0("p = ", signif(p, 2))
  )
  
  paste0("r = ", sprintf("%.2f", r), "   ", p_label)
}

# ============================================================
# 9. Panel a：mean copy number + MRank occurrence
# ============================================================

year_copy <- copy_long %>%
  group_by(date, ARG_type) %>%
  summarise(
    mean_value = mean(value, na.rm = TRUE),
    .groups = "drop"
  )

year_occurrence <- df %>%
  group_by(date) %>%
  summarise(
    occurrence = mean(MRank_I_ARGs > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  )

label_rank_copy <- make_cor_label(copy_long, "Rank I ARGs")
label_mrank_copy <- make_cor_label(copy_long, "MRank I ARGs")

label_occ <- {
  tmp <- year_occurrence
  
  if (
    nrow(tmp) < 3 ||
    sd(tmp$date, na.rm = TRUE) == 0 ||
    sd(tmp$occurrence, na.rm = TRUE) == 0
  ) {
    "r = NA   p = NA"
  } else {
    ct <- suppressWarnings(
      cor.test(tmp$date, tmp$occurrence, method = "pearson")
    )
    r <- unname(ct$estimate)
    p <- ct$p.value
    p_label <- ifelse(
      p < 0.001,
      "p < 0.001",
      paste0("p = ", signif(p, 2))
    )
    paste0("r = ", sprintf("%.2f", r), "   ", p_label)
  }
}

max_y_copy <- max(year_copy$mean_value, na.rm = TRUE)
if (!is.finite(max_y_copy) || max_y_copy == 0) max_y_copy <- 1

max_y_occ <- max(year_occurrence$occurrence, na.rm = TRUE)
if (!is.finite(max_y_occ) || max_y_occ == 0) max_y_occ <- 1

p_a1 <- ggplot(
  year_copy,
  aes(x = date, y = mean_value, color = ARG_type, fill = ARG_type)
) +
  geom_point(size = 2.0, alpha = 0.7, color = "grey55") +
  geom_smooth(
    method = "loess",
    se = TRUE,
    linewidth = 1.1,
    span = 0.75,
    alpha = 0.25
  ) +
  scale_color_manual(values = arg_colors) +
  scale_fill_manual(values = arg_colors) +
  annotate(
    "text",
    x = min(year_copy$date, na.rm = TRUE),
    y = max_y_copy * 0.95,
    label = label_rank_copy,
    color = arg_colors["Rank I ARGs"],
    hjust = 0,
    size = 4
  ) +
  annotate(
    "text",
    x = min(year_copy$date, na.rm = TRUE),
    y = max_y_copy * 0.78,
    label = label_mrank_copy,
    color = arg_colors["MRank I ARGs"],
    hjust = 0,
    size = 4
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.tag = element_text(face = "bold", size = 14)
  ) +
  labs(
    x = NULL,
    y = "Mean copy\nnumber",
    tag = "a"
  )

p_a2 <- ggplot(year_occurrence, aes(x = date, y = occurrence)) +
  geom_point(size = 2.0, alpha = 0.7, color = "grey55") +
  geom_smooth(
    method = "loess",
    se = TRUE,
    linewidth = 1.1,
    span = 0.75,
    color = arg_colors["Rank I ARGs"],
    fill = "grey70",
    alpha = 0.35
  ) +
  annotate(
    "text",
    x = min(year_occurrence$date, na.rm = TRUE),
    y = max_y_occ * 0.90,
    label = label_occ,
    color = arg_colors["Rank I ARGs"],
    hjust = 0,
    size = 4
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank()
  ) +
  labs(
    x = "Year",
    y = "Percentages\n(%)"
  )

# ============================================================
# 10. Panel b：year_richness
# ============================================================

year_richness <- richness_long %>%
  group_by(date, ARG_type) %>%
  summarise(
    mean_value = mean(value, na.rm = TRUE),
    .groups = "drop"
  )

label_rank_rich <- make_cor_label(richness_long, "Rank I ARGs")
label_mrank_rich <- make_cor_label(richness_long, "MRank I ARGs")

max_y_rich <- max(year_richness$mean_value, na.rm = TRUE)
if (!is.finite(max_y_rich) || max_y_rich == 0) max_y_rich <- 1

p_b <- ggplot(
  year_richness,
  aes(x = date, y = mean_value, color = ARG_type, fill = ARG_type)
) +
  geom_point(size = 2.0, alpha = 0.7) +
  geom_smooth(
    method = "loess",
    se = TRUE,
    linewidth = 1.1,
    span = 0.75,
    alpha = 0.25
  ) +
  scale_color_manual(values = arg_colors) +
  scale_fill_manual(values = arg_colors) +
  annotate(
    "text",
    x = min(year_richness$date, na.rm = TRUE),
    y = max_y_rich * 0.95,
    label = label_rank_rich,
    color = arg_colors["Rank I ARGs"],
    hjust = 0,
    size = 4
  ) +
  annotate(
    "text",
    x = min(year_richness$date, na.rm = TRUE),
    y = max_y_rich * 0.78,
    label = label_mrank_rich,
    color = arg_colors["MRank I ARGs"],
    hjust = 0,
    size = 4
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.tag = element_text(face = "bold", size = 14)
  ) +
  labs(
    x = "Year",
    y = "Richness",
    tag = "b"
  )

# ============================================================
# 11. random_sampling_summary
# ============================================================

random_sampling_summary <- function(data_long, n_iter = 999, min_n_required = 5) {
  
  count_df <- data_long %>%
    filter(!is.na(value)) %>%
    count(ecosystem, period, name = "n")
  
  valid_count_df <- count_df %>%
    filter(n >= min_n_required)
  
  if (nrow(valid_count_df) == 0) {
    stop("没有 ecosystem-period 组合达到 min_n_required。请降低 min_n_required。")
  }
  
  sample_n <- min(valid_count_df$n)
  message("Random sampling sample_n per ecosystem-period = ", sample_n)
  
  data_valid <- data_long %>%
    semi_join(valid_count_df, by = c("ecosystem", "period"))
  
  out <- map_dfr(seq_len(n_iter), function(i) {
    
    data_valid %>%
      group_by(ecosystem, period, ARG_type) %>%
      group_modify(~ {
        if (nrow(.x) >= sample_n) {
          slice_sample(.x, n = sample_n, replace = FALSE)
        } else {
          .x
        }
      }) %>%
      summarise(
        mean_value = mean(value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(iter = i)
  })
  
  out
}

# ============================================================
# 12. make_x_position
# ============================================================

make_x_position <- function(dat) {
  
  eco_levels <- ecosystem_levels[
    ecosystem_levels %in% unique(as.character(dat$ecosystem))
  ]
  
  period_levels2 <- period_levels[
    period_levels %in% unique(as.character(dat$period))
  ]
  
  pos_df <- expand.grid(
    ecosystem = eco_levels,
    period = period_levels2,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      ecosystem = factor(ecosystem, levels = eco_levels),
      period = factor(period, levels = period_levels2),
      eco_id = as.numeric(ecosystem),
      period_id = as.numeric(period),
      n_period = length(period_levels2),
      x = eco_id + (period_id - (n_period + 1) / 2) * 0.13
    )
  
  pos_df
}

# ============================================================
# 13. Panel c：ecosystem-period mean copy number
# ============================================================

copy_sampling <- random_sampling_summary(
  copy_long,
  n_iter = n_iter,
  min_n_required = min_n_required
)

copy_sampling <- copy_sampling %>%
  mutate(
    ARG_type = factor(ARG_type, levels = c("Rank I ARGs", "MRank I ARGs")),
    ecosystem = factor(ecosystem, levels = ecosystem_levels),
    period = factor(period, levels = period_levels)
  ) %>%
  filter(ARG_type %in% c("Rank I ARGs", "MRank I ARGs"))

pos_copy <- make_x_position(copy_sampling)

copy_sampling2 <- copy_sampling %>%
  left_join(pos_copy, by = c("ecosystem", "period"))

period_tile_copy <- pos_copy

y_min_copy <- min(copy_sampling2$mean_value, na.rm = TRUE)
y_max_copy <- max(copy_sampling2$mean_value, na.rm = TRUE)

if (!is.finite(y_min_copy)) y_min_copy <- 0
if (!is.finite(y_max_copy) || y_max_copy == 0) y_max_copy <- 1

tile_y_copy <- y_min_copy - 0.08 * (y_max_copy - y_min_copy + 1)
tile_h_copy <- 0.04 * (y_max_copy - y_min_copy + 1)

eco_labels_copy <- ecosystem_levels[
  ecosystem_levels %in% unique(as.character(copy_sampling2$ecosystem))
]

eco_breaks_copy <- seq_along(eco_labels_copy)

p_c <- ggplot(copy_sampling2, aes(x = x, y = mean_value)) +
  geom_boxplot(
    aes(group = interaction(ecosystem, period), color = ecosystem),
    width = 0.08,
    outlier.shape = NA,
    linewidth = 0.35,
    alpha = 0.7
  ) +
  geom_point(
    aes(color = ecosystem),
    size = 0.45,
    alpha = 0.35,
    position = position_jitter(width = 0.025, height = 0)
  ) +
  geom_tile(
    data = period_tile_copy,
    aes(x = x, y = tile_y_copy, fill = period),
    inherit.aes = FALSE,
    width = 0.11,
    height = tile_h_copy
  ) +
  facet_wrap(
    ~ ARG_type,
    scales = "free_y",
    nrow = 1
  ) +
  scale_color_manual(values = ecosystem_colors, na.value = "grey60") +
  scale_fill_manual(values = period_colors, na.value = "grey80") +
  scale_x_continuous(
    breaks = eco_breaks_copy,
    labels = eco_labels_copy
  ) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.margin = margin(5.5, 5.5, 30, 5.5),
    plot.tag = element_text(face = "bold", size = 14)
  ) +
  labs(
    x = NULL,
    y = "Mean copy number\n(per plasmid)",
    tag = "c"
  ) +
  guides(
    color = "none",
    fill = guide_legend(nrow = 2)
  )

# ============================================================
# 14. Panel d：ecosystem-period richness
# ============================================================

rich_sampling <- random_sampling_summary(
  richness_long,
  n_iter = n_iter,
  min_n_required = min_n_required
)

rich_sampling <- rich_sampling %>%
  mutate(
    ARG_type = factor(ARG_type, levels = c("Rank I ARGs", "MRank I ARGs")),
    ecosystem = factor(ecosystem, levels = ecosystem_levels),
    period = factor(period, levels = period_levels)
  ) %>%
  filter(ARG_type %in% c("Rank I ARGs", "MRank I ARGs"))

pos_rich <- make_x_position(rich_sampling)

rich_sampling2 <- rich_sampling %>%
  left_join(pos_rich, by = c("ecosystem", "period"))

period_tile_rich <- pos_rich

y_min_rich <- min(rich_sampling2$mean_value, na.rm = TRUE)
y_max_rich <- max(rich_sampling2$mean_value, na.rm = TRUE)

if (!is.finite(y_min_rich)) y_min_rich <- 0
if (!is.finite(y_max_rich) || y_max_rich == 0) y_max_rich <- 1

tile_y_rich <- y_min_rich - 0.08 * (y_max_rich - y_min_rich + 1)
tile_h_rich <- 0.04 * (y_max_rich - y_min_rich + 1)

eco_labels_rich <- ecosystem_levels[
  ecosystem_levels %in% unique(as.character(rich_sampling2$ecosystem))
]

eco_breaks_rich <- seq_along(eco_labels_rich)

p_d <- ggplot(rich_sampling2, aes(x = x, y = mean_value)) +
  geom_boxplot(
    aes(group = interaction(ecosystem, period), color = ecosystem),
    width = 0.08,
    outlier.shape = NA,
    linewidth = 0.35,
    alpha = 0.7
  ) +
  geom_point(
    aes(color = ecosystem),
    size = 0.45,
    alpha = 0.35,
    position = position_jitter(width = 0.025, height = 0)
  ) +
  geom_tile(
    data = period_tile_rich,
    aes(x = x, y = tile_y_rich, fill = period),
    inherit.aes = FALSE,
    width = 0.11,
    height = tile_h_rich
  ) +
  facet_wrap(
    ~ ARG_type,
    scales = "free_y",
    nrow = 1
  ) +
  scale_color_manual(values = ecosystem_colors, na.value = "grey60") +
  scale_fill_manual(values = period_colors, na.value = "grey80") +
  scale_x_continuous(
    breaks = eco_breaks_rich,
    labels = eco_labels_rich
  ) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    legend.title = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.margin = margin(5.5, 5.5, 30, 5.5),
    plot.tag = element_text(face = "bold", size = 14)
  ) +
  labs(
    x = NULL,
    y = "Richness\n(per plasmid)",
    tag = "d"
  )

# ============================================================
# 15. Merge
# ============================================================


left_part <- p_a1 / p_a2 / p_b +
  plot_layout(
    heights = c(1, 1, 1.1)
  )

right_part <- p_c / p_d +
  plot_layout(
    heights = c(1, 1)
  )

final_plot <- left_part | right_part

final_plot <- final_plot +
  plot_layout(
    widths = c(0.85, 1.75)
  )

print(final_plot)

# ============================================================
# 16. Save
# ============================================================

ggsave(
  "plasmid_ARG_temporal_ecosystem_figure_new.pdf",
  final_plot,
  width = 12,
  height = 8.5
)

ggsave(
  "plasmid_ARG_temporal_ecosystem_figure_new.png",
  final_plot,
  width = 12,
  height = 8.5,
  dpi = 600
)
