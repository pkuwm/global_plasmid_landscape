# =========================================================
# Plasmid element co-occurrence correlation heatmap
# Block-preserved, within-block clustered, lower-triangle version
#
# Input:
#   plasmid_elements.tsv
#
# Required columns:
#   Genus, CONJ2, MOB_type, T4SS_type, rep
#
# Main features:
#   1. Keep major blocks in fixed order:
#      Genus -> CONJ -> MOB -> T4SS -> Replicon
#   2. Cluster elements only within each block
#   3. Treat "-" as Absent for MOB, T4SS and Replicon
#   4. Keep IncA/C/B/O/K/Z as one complete replicon type
#   5. Plot lower-triangle heatmap only
#
# Output:
#   element_correlation_heatmap_block_clustered_lower.pdf
#   element_correlation_heatmap_block_clustered_lower.png
#   element_correlation_matrix.tsv
#   element_binary_matrix.tsv
#   element_block_clustered_order.tsv
#   element_frequency.tsv
#   element_correlation_cross_feature_pairs.tsv
# =========================================================

library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(ggplot2)
library(patchwork)
library(grid)

write_tsv_simple <- function(x, path) {
  write.table(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

# =========================
# 1. Read input data
# =========================

df <- read.delim(
  "Figure2_plasmid_elements.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# =========================
# 2. Rename columns
# =========================

df <- df %>%
  rename(
    Genus = Genus,
    Conjugation = CONJ2,
    MOB = MOB_type,
    T4SS = T4SS_type,
    Replicon = rep
  )

# =========================
# 3. Define category orders
# =========================

genus_order <- c(
  "Escherichia",
  "Klebsiella",
  "Enterococcus",
  "Salmonella",
  "Staphylococcus",
  "Acinetobacter",
  "Enterobacter",
  "Bacillus",
  "Citrobacter",
  "Lactiplantibacillus",
  "Others"
)

conj_order <- c(
  "C",
  "C-lost",
  "M",
  "N"
)

mob_order <- c(
  "MOBC",
  "MOBP1",
  "MOBT",
  "MOBQ",
  "MOBF",
  "comb",
  "MOBV",
  "MOBB",
  "MOBP2",
  "MOBP3",
  "MOBH",
  "Absent"
)

t4ss_order <- c(
  "T",
  "FATA",
  "B",
  "FA",
  "I",
  "F",
  "G",
  "C",
  "Absent"
)

feature_block_order <- c(
  "Genus",
  "Conjugation",
  "MOB",
  "T4SS",
  "Replicon"
)

# =========================
# 4. Clean values
# =========================

df <- df %>%
  mutate(
    across(
      everything(),
      ~ trimws(as.character(.x))
    )
  ) %>%
  mutate(
    across(
      everything(),
      ~ ifelse(is.na(.x) | .x == "" | .x == "NA", "-", .x)
    )
  ) %>%
  mutate(
    Genus = ifelse(Genus %in% genus_order, Genus, "Others"),
    Conjugation = ifelse(Conjugation %in% conj_order, Conjugation, "Unknown"),
    MOB = ifelse(MOB == "-", "Absent", MOB),
    T4SS = ifelse(T4SS == "-", "Absent", T4SS),
    Replicon = ifelse(Replicon == "-", "Absent", Replicon)
  ) %>%
  mutate(
    MOB = ifelse(MOB %in% mob_order, MOB, "Other_MOB"),
    T4SS = ifelse(T4SS %in% t4ss_order, T4SS, "Other_T4SS")
  )

# =========================
# 5. Add plasmid ID
# =========================

df <- df %>%
  mutate(plasmid_id = row_number())

# =========================
# 6. Split multiple replicons
# =========================
# Important:
#   Do NOT split by "/", because replicon names such as
#   IncA/C/B/O/K/Z should be treated as one complete replicon type.
#
# Supported separators:
#   IncFII;IncFIB
#   IncFII,IncR
#   FII+FIA

df_replicon_long <- df %>%
  select(plasmid_id, Replicon) %>%
  mutate(
    Replicon = str_replace_all(Replicon, "\\s+", "")
  ) %>%
  separate_rows(Replicon, sep = ";|,|\\+") %>%
  mutate(
    Replicon = trimws(Replicon),
    Replicon = ifelse(Replicon == "" | is.na(Replicon), "Absent", Replicon),
    Replicon = case_when(
      Replicon %in% c("A/C", "IncA/C") ~ "IncA/C",
      Replicon %in% c("A/C2", "IncA/C2") ~ "IncA/C2",
      Replicon %in% c("A/C/B/O/K/Z", "IncA/C/B/O/K/Z") ~ "IncA/C/B/O/K/Z",
      TRUE ~ Replicon
    )
  )

# =========================
# 7. Convert features to long format
# =========================

df_feature_long <- df %>%
  select(plasmid_id, Genus, Conjugation, MOB, T4SS) %>%
  pivot_longer(
    cols = c(Genus, Conjugation, MOB, T4SS),
    names_to = "feature_type",
    values_to = "element_raw"
  ) %>%
  mutate(
    element = case_when(
      feature_type == "Genus" ~ paste0("Genus: ", element_raw),
      feature_type == "Conjugation" ~ paste0("CONJ: ", element_raw),
      feature_type == "MOB" ~ paste0("MOB: ", element_raw),
      feature_type == "T4SS" ~ paste0("T4SS: ", element_raw),
      TRUE ~ element_raw
    )
  ) %>%
  select(plasmid_id, feature_type, element)

df_rep_long <- df_replicon_long %>%
  mutate(
    feature_type = "Replicon",
    element = paste0("Rep: ", Replicon)
  ) %>%
  select(plasmid_id, feature_type, element)

df_long <- bind_rows(
  df_feature_long,
  df_rep_long
)

# =========================
# 8. Convert to binary matrix
# =========================

binary_mat <- df_long %>%
  mutate(value = 1) %>%
  distinct(plasmid_id, element, .keep_all = TRUE) %>%
  select(plasmid_id, element, value) %>%
  pivot_wider(
    names_from = element,
    values_from = value,
    values_fill = 0
  ) %>%
  column_to_rownames("plasmid_id") %>%
  as.matrix()

write_tsv_simple(
  as.data.frame(binary_mat) %>%
    rownames_to_column("plasmid_id"),
  "element_binary_matrix.tsv"
)

# =========================
# 9. Filter rare elements
# =========================
# For n = 54,210, min_count = 50 is permissive enough to retain
# uncommon but interpretable elements while removing very sparse noise.

min_count <- 50

element_count <- colSums(binary_mat)

binary_mat <- binary_mat[, element_count >= min_count, drop = FALSE]

# Remove zero-variance elements
element_sd <- apply(binary_mat, 2, sd)
binary_mat <- binary_mat[, element_sd > 0, drop = FALSE]

element_frequency <- data.frame(
  element = names(element_count),
  count = as.integer(element_count),
  retained_for_correlation = names(element_count) %in% colnames(binary_mat)
) %>%
  arrange(desc(count), element)

write_tsv_simple(
  element_frequency,
  "element_frequency.tsv"
)

# =========================
# 10. Calculate Phi correlation
# =========================
# Pearson correlation for binary variables is equivalent to Phi correlation.

cor_mat_full <- cor(binary_mat, method = "pearson")

diag(cor_mat_full) <- NA

write_tsv_simple(
  as.data.frame(cor_mat_full) %>%
    rownames_to_column("Element"),
  "element_correlation_matrix.tsv"
)

# =========================
# 11. Define feature type for each element
# =========================

element_names <- colnames(cor_mat_full)

feature_type <- case_when(
  str_detect(element_names, "^Genus:") ~ "Genus",
  str_detect(element_names, "^CONJ:") ~ "Conjugation",
  str_detect(element_names, "^MOB:") ~ "MOB",
  str_detect(element_names, "^T4SS:") ~ "T4SS",
  str_detect(element_names, "^Rep:") ~ "Replicon",
  TRUE ~ "Other"
)

annotation_df <- data.frame(
  Feature = feature_type
)

rownames(annotation_df) <- element_names

pair_index <- which(lower.tri(cor_mat_full), arr.ind = TRUE)
cross_feature_pairs <- data.frame(
  element_1 = rownames(cor_mat_full)[pair_index[, 1]],
  element_2 = colnames(cor_mat_full)[pair_index[, 2]],
  feature_1 = feature_type[pair_index[, 1]],
  feature_2 = feature_type[pair_index[, 2]],
  phi = cor_mat_full[pair_index]
) %>%
  filter(!is.na(phi), feature_1 != feature_2) %>%
  arrange(desc(abs(phi)))

write_tsv_simple(
  cross_feature_pairs,
  "element_correlation_cross_feature_pairs.tsv"
)

# =========================
# 12. Remove within-feature correlations for plotting
# =========================
# Recommended for the main figure.
# This removes Genus-vs-Genus, CONJ-vs-CONJ, MOB-vs-MOB, etc.
# The clustering order is still calculated using the full correlation matrix.

remove_within_feature <- TRUE

cor_mat_plot <- cor_mat_full

if (remove_within_feature) {
  for (i in seq_along(feature_type)) {
    for (j in seq_along(feature_type)) {
      if (feature_type[i] == feature_type[j]) {
        cor_mat_plot[i, j] <- NA
      }
    }
  }
}

# =========================
# 13. Function: cluster within each feature block
# =========================
# This function preserves the order of feature blocks but clusters
# elements inside each block using their correlation profiles.

cluster_within_block <- function(cor_full, annotation_df, block_order) {
  ordered_elements <- c()

  for (block in block_order) {
    block_elements <- rownames(annotation_df)[annotation_df$Feature == block]
    block_elements <- block_elements[block_elements %in% rownames(cor_full)]

    if (length(block_elements) == 0) {
      next
    }

    if (length(block_elements) == 1) {
      ordered_elements <- c(ordered_elements, block_elements)
      next
    }

    block_profile <- cor_full[block_elements, , drop = FALSE]
    block_profile[is.na(block_profile)] <- 0

    col_sd <- apply(block_profile, 2, sd)
    block_profile <- block_profile[, col_sd > 0, drop = FALSE]

    if (ncol(block_profile) < 2) {
      ordered_elements <- c(ordered_elements, block_elements)
      next
    }

    hc_block <- hclust(
      dist(block_profile),
      method = "complete"
    )

    block_ordered <- block_elements[hc_block$order]
    ordered_elements <- c(ordered_elements, block_ordered)
  }

  ordered_elements
}

ordered_elements <- cluster_within_block(
  cor_full = cor_mat_full,
  annotation_df = annotation_df,
  block_order = feature_block_order
)

# Make sure all elements are included.
remaining_elements <- setdiff(rownames(cor_mat_full), ordered_elements)
ordered_elements <- c(ordered_elements, remaining_elements)

# Apply block-preserved, within-block clustered order.
cor_mat_plot <- cor_mat_plot[
  ordered_elements,
  ordered_elements,
  drop = FALSE
]

annotation_df_ordered <- annotation_df[
  ordered_elements,
  ,
  drop = FALSE
]

# =========================
# 14. Save final element order
# =========================

order_df <- data.frame(
  order = seq_along(ordered_elements),
  element = ordered_elements,
  feature = annotation_df_ordered$Feature
)

write_tsv_simple(
  order_df,
  "element_block_clustered_order.tsv"
)

# =========================
# 15. Clip correlation range for plotting
# =========================
# Clipping improves visual contrast.
# The original correlation matrix has already been saved.

cor_mat_plot_clip <- cor_mat_plot
cor_mat_plot_clip[cor_mat_plot_clip > 0.6] <- 0.6
cor_mat_plot_clip[cor_mat_plot_clip < -0.6] <- -0.6

# =========================
# 16. Keep only lower triangle
# =========================
# Upper triangle and diagonal are set to NA and shown as white.

cor_mat_lower <- cor_mat_plot_clip
cor_mat_lower[upper.tri(cor_mat_lower, diag = TRUE)] <- NA

# =========================
# 17. Plot lower-triangle heatmap
# =========================

feature_colors <- c(
  Genus = "#8E5A63",
  Conjugation = "#D6A66F",
  MOB = "#8FB59B",
  T4SS = "#7FB6B2",
  Replicon = "#5B6F8C",
  Other = "#C9C9C9"
)

heat_colors <- c(
  "#5E7387",
  "#F6F1E8",
  "#B56B5F"
)

heat_df <- as.data.frame(as.table(cor_mat_lower), stringsAsFactors = FALSE)
colnames(heat_df) <- c("row_element", "col_element", "phi")
heat_df$row_element <- factor(heat_df$row_element, levels = rev(ordered_elements))
heat_df$col_element <- factor(heat_df$col_element, levels = ordered_elements)

annotation_plot_df <- data.frame(
  element = ordered_elements,
  Feature = annotation_df_ordered$Feature
)

annotation_plot_df$element_x <- factor(annotation_plot_df$element, levels = ordered_elements)
annotation_plot_df$element_y <- factor(annotation_plot_df$element, levels = rev(ordered_elements))

block_runs <- rle(as.character(annotation_df_ordered$Feature))
block_ends <- cumsum(block_runs$lengths)
block_breaks <- block_ends[-length(block_ends)] + 0.5
row_block_breaks <- length(ordered_elements) - block_ends[-length(block_ends)] + 0.5

p_heat <- ggplot(heat_df, aes(x = col_element, y = row_element, fill = phi)) +
  geom_tile(color = NA) +
  geom_vline(xintercept = block_breaks, color = "white", linewidth = 0.35) +
  geom_hline(yintercept = row_block_breaks, color = "white", linewidth = 0.35) +
  scale_fill_gradientn(
    colors = heat_colors,
    limits = c(-0.6, 0.6),
    na.value = "white",
    name = "Phi"
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      barheight = unit(32, "mm"),
      barwidth = unit(4, "mm")
    )
  ) +
  coord_fixed(expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.8),
    axis.text.y = element_text(size = 4.8),
    legend.position = "right",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 5.8),
    plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt")
  )

p_top <- ggplot(annotation_plot_df, aes(x = element_x, y = 1, fill = Feature)) +
  geom_tile(color = NA) +
  scale_fill_manual(values = feature_colors) +
  coord_cartesian(expand = FALSE) +
  theme_void() +
  theme(legend.position = "none", plot.margin = margin(0, 1.5, 0, 1.5, "pt"))

p_left <- ggplot(annotation_plot_df, aes(x = 1, y = element_y, fill = Feature)) +
  geom_tile(color = NA) +
  scale_fill_manual(values = feature_colors) +
  coord_cartesian(expand = FALSE) +
  theme_void() +
  theme(legend.position = "none", plot.margin = margin(1.5, 0, 1.5, 0, "pt"))

layout_design <- "
AB
CD
"

fig <- plot_spacer() + p_top + p_left + p_heat +
  plot_layout(
    design = layout_design,
    widths = c(0.18, 10),
    heights = c(0.18, 10)
  ) +
  plot_annotation(title = "Plasmid element co-occurrence correlation") &
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  "element_correlation_heatmap_block_clustered_lower.pdf",
  fig,
  width = 11,
  height = 10,
  device = grDevices::cairo_pdf
)

ggsave(
  "element_correlation_heatmap_block_clustered_lower.png",
  fig,
  width = 11,
  height = 10,
  dpi = 600,
  device = ragg::agg_png
)