# ============================================================
# DTP HSC-focused DEG analysis + dot plots
# Project: Debanjan ELF-153 diMF_DTP HSC analysis
#
# Comparisons:
#   1. diMF_DTP HSC vs NT HSC
#   2. diMF_DTP HSC vs all other cells
#
# Run for:
#   - All cells
#   - G1
#   - S
#   - G2M
#
# Outputs:
#   - DEG tables for each comparison and phase
#   - Combined DEG table
#   - Ranked HSC DEG gene list
#   - Dot plots:
#       a. Both comparisons together
#       b. DTP_HSC vs NT_HSC only
#       c. DTP_HSC vs all other cells only
#
# Input object:
#   C:/Users/user/Documents/Seurat Objects/Debanjan_analysis_13.05.2026/obj_dtp_gene_named_oldUMAP.rds
# ============================================================


# ============================================================
# 0. Load packages
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})


# ============================================================
# 1. Paths
# ============================================================

base_dir <- "C:/Users/user/Documents/Seurat Objects/Debanjan_analysis_13.05.2026"

fig_dir_hsc_deg <- file.path(
  base_dir,
  "Nature_style_figures",
  "DTP_HSC_DEG_global_and_cell_cycle"
)

fig_dir_hsc_plots <- file.path(
  base_dir,
  "Nature_style_figures",
  "DTP_HSC_DEG_plots"
)

dir.create(fig_dir_hsc_deg, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir_hsc_plots, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 2. Load DTP Seurat object
# ============================================================

obj_dtp <- readRDS(
  file.path(base_dir, "obj_dtp_gene_named_oldUMAP.rds")
)

message("Loaded object:")
print(obj_dtp)


# ============================================================
# 3. Prepare object
# ============================================================

DefaultAssay(obj_dtp) <- "RNA"

# Join layers if Seurat v5 multilayer object.
# This is wrapped in try() so the script still runs in Seurat v4 or already-joined objects.
try({
  obj_dtp <- JoinLayers(obj_dtp, assay = "RNA")
}, silent = TRUE)

message("Assays:")
print(Assays(obj_dtp))

message("Reductions:")
print(Reductions(obj_dtp))

message("Does umap_old exist?")
print("umap_old" %in% Reductions(obj_dtp))

message("Example genes:")
print(head(rownames(obj_dtp), 20))

message("Key gene check:")
print(c("ERG", "HLF", "GATA2", "RUNX1", "ALCAM", "CD109") %in% rownames(obj_dtp))


# ============================================================
# 4. Define metadata columns
# ============================================================

annotation_col <- "predicted.celltype.l2"
treatment_col  <- "Treatment"
phase_col      <- "Phase"

required_cols <- c(annotation_col, treatment_col, phase_col)
missing_cols <- setdiff(required_cols, colnames(obj_dtp@meta.data))

if (length(missing_cols) > 0) {
  stop("Missing required metadata columns: ", paste(missing_cols, collapse = ", "))
}

message("BM annotation labels:")
print(table(obj_dtp@meta.data[[annotation_col]]))

message("Treatment labels:")
print(table(obj_dtp@meta.data[[treatment_col]]))

message("Phase labels:")
print(table(obj_dtp@meta.data[[phase_col]]))


# ============================================================
# 5. Create HSC DEG groups
# ============================================================
# Use direct @meta.data assignment to avoid metadata overlap errors.

obj_dtp@meta.data$BM_label <- as.character(obj_dtp@meta.data[[annotation_col]])
obj_dtp@meta.data$Treatment_clean <- as.character(obj_dtp@meta.data[[treatment_col]])
obj_dtp@meta.data$Phase_clean <- as.character(obj_dtp@meta.data[[phase_col]])

obj_dtp@meta.data$Treatment_clean <- case_when(
  obj_dtp@meta.data$Treatment_clean %in% c("NT", "Control") ~ "NT",
  obj_dtp@meta.data$Treatment_clean %in% c("diMF_DTP", "diMF DTP", "DTP") ~ "diMF_DTP",
  TRUE ~ obj_dtp@meta.data$Treatment_clean
)

obj_dtp@meta.data$DTP_HSC_state <- case_when(
  obj_dtp@meta.data$Treatment_clean == "diMF_DTP" &
    obj_dtp@meta.data$BM_label == "HSC" ~ "DTP_HSC",

  obj_dtp@meta.data$Treatment_clean == "NT" &
    obj_dtp@meta.data$BM_label == "HSC" ~ "NT_HSC",

  obj_dtp@meta.data$Treatment_clean == "diMF_DTP" &
    obj_dtp@meta.data$BM_label != "HSC" ~ "DTP_non_HSC",

  obj_dtp@meta.data$Treatment_clean == "NT" &
    obj_dtp@meta.data$BM_label != "HSC" ~ "NT_non_HSC",

  TRUE ~ "Other"
)

obj_dtp@meta.data$DTP_HSC_vs_all_group <- ifelse(
  obj_dtp@meta.data$DTP_HSC_state == "DTP_HSC",
  "DTP_HSC",
  "All_other_cells"
)


# ============================================================
# 6. Check cell numbers
# ============================================================

message("Treatment_clean counts:")
print(table(obj_dtp@meta.data$Treatment_clean))

message("BM_label counts:")
print(table(obj_dtp@meta.data$BM_label))

message("Phase_clean counts:")
print(table(obj_dtp@meta.data$Phase_clean))

message("DTP_HSC_state counts:")
print(table(obj_dtp@meta.data$DTP_HSC_state))

message("DTP_HSC_state by Phase:")
print(table(
  obj_dtp@meta.data$DTP_HSC_state,
  obj_dtp@meta.data$Phase_clean
))

message("DTP_HSC_vs_all_group by Phase:")
print(table(
  obj_dtp@meta.data$DTP_HSC_vs_all_group,
  obj_dtp@meta.data$Phase_clean
))


# ============================================================
# 7. DEG function
# ============================================================

run_deg_safe <- function(
    obj,
    group_col,
    ident1,
    ident2,
    comparison_name,
    phase_label,
    file_prefix,
    out_dir,
    min_cells = 20
) {

  Idents(obj) <- group_col

  group_counts <- table(Idents(obj))

  message("\n==============================")
  message("Comparison: ", comparison_name)
  message("Phase: ", phase_label)
  print(group_counts)

  if (!all(c(ident1, ident2) %in% names(group_counts))) {
    message("Skipping: missing one group.")
    return(NULL)
  }

  if (any(group_counts[c(ident1, ident2)] < min_cells)) {
    message("Skipping: fewer than ", min_cells, " cells in one group.")
    return(NULL)
  }

  deg <- FindMarkers(
    obj,
    ident.1 = ident1,
    ident.2 = ident2,
    assay = "RNA",
    test.use = "wilcox",
    min.pct = 0.05,
    logfc.threshold = 0
  ) %>%
    rownames_to_column("gene") %>%
    mutate(
      comparison = comparison_name,
      phase = phase_label,
      ident1 = ident1,
      ident2 = ident2,
      direction = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0 ~ paste0("up_in_", ident1),
        p_val_adj < 0.05 & avg_log2FC < 0 ~ paste0("up_in_", ident2),
        TRUE ~ "not_significant"
      )
    ) %>%
    arrange(p_val_adj, desc(abs(avg_log2FC)))

  write.csv(
    deg,
    file.path(out_dir, paste0(file_prefix, "_", phase_label, "_ALL_DEG.csv")),
    row.names = FALSE
  )

  deg_sig <- deg %>%
    filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.25)

  write.csv(
    deg_sig,
    file.path(out_dir, paste0(file_prefix, "_", phase_label, "_SIGNIFICANT_log2FC025_padj005.csv")),
    row.names = FALSE
  )

  deg_up_ident1 <- deg_sig %>%
    filter(avg_log2FC > 0) %>%
    arrange(desc(avg_log2FC))

  write.csv(
    deg_up_ident1,
    file.path(out_dir, paste0(file_prefix, "_", phase_label, "_UP_in_", ident1, ".csv")),
    row.names = FALSE
  )

  return(deg)
}


# ============================================================
# 8. Run all-cell DEG comparisons
# ============================================================

deg_DTP_HSC_vs_NT_HSC_all <- run_deg_safe(
  obj = obj_dtp,
  group_col = "DTP_HSC_state",
  ident1 = "DTP_HSC",
  ident2 = "NT_HSC",
  comparison_name = "diMF_DTP HSC vs NT HSC",
  phase_label = "All_cells",
  file_prefix = "DTP_HSC_vs_NT_HSC",
  out_dir = fig_dir_hsc_deg
)

deg_DTP_HSC_vs_all_other_all <- run_deg_safe(
  obj = obj_dtp,
  group_col = "DTP_HSC_vs_all_group",
  ident1 = "DTP_HSC",
  ident2 = "All_other_cells",
  comparison_name = "diMF_DTP HSC vs all other cells",
  phase_label = "All_cells",
  file_prefix = "DTP_HSC_vs_all_other_cells",
  out_dir = fig_dir_hsc_deg
)


# ============================================================
# 9. Run G1/S/G2M DEG comparisons
# ============================================================

phases_use <- c("G1", "S", "G2M")

deg_phase_DTP_HSC_vs_NT_HSC <- list()
deg_phase_DTP_HSC_vs_all_other <- list()

for (ph in phases_use) {

  message("\n\n################################")
  message("Running phase: ", ph)
  message("################################")

  cells_phase <- rownames(obj_dtp@meta.data)[
    obj_dtp@meta.data$Phase_clean == ph
  ]

  obj_phase <- subset(obj_dtp, cells = cells_phase)

  deg_phase_DTP_HSC_vs_NT_HSC[[ph]] <- run_deg_safe(
    obj = obj_phase,
    group_col = "DTP_HSC_state",
    ident1 = "DTP_HSC",
    ident2 = "NT_HSC",
    comparison_name = "diMF_DTP HSC vs NT HSC",
    phase_label = ph,
    file_prefix = "DTP_HSC_vs_NT_HSC",
    out_dir = fig_dir_hsc_deg
  )

  deg_phase_DTP_HSC_vs_all_other[[ph]] <- run_deg_safe(
    obj = obj_phase,
    group_col = "DTP_HSC_vs_all_group",
    ident1 = "DTP_HSC",
    ident2 = "All_other_cells",
    comparison_name = "diMF_DTP HSC vs all other cells",
    phase_label = ph,
    file_prefix = "DTP_HSC_vs_all_other_cells",
    out_dir = fig_dir_hsc_deg
  )
}


# ============================================================
# 10. Combine all DEG results
# ============================================================

all_DTP_HSC_DEG <- bind_rows(
  deg_DTP_HSC_vs_NT_HSC_all,
  deg_DTP_HSC_vs_all_other_all,
  bind_rows(deg_phase_DTP_HSC_vs_NT_HSC),
  bind_rows(deg_phase_DTP_HSC_vs_all_other)
)

write.csv(
  all_DTP_HSC_DEG,
  file.path(fig_dir_hsc_deg, "ALL_DTP_HSC_global_and_phase_DEG_results.csv"),
  row.names = FALSE
)

message("Combined DEG table dimensions:")
print(dim(all_DTP_HSC_DEG))


# ============================================================
# 11. Make ranked gene list for plotting
# ============================================================

ranked_DTP_HSC_genes_for_plotting <- all_DTP_HSC_DEG %>%
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 0.25
  ) %>%
  group_by(gene) %>%
  summarise(
    n_comparisons_up = n_distinct(paste(comparison, phase, sep = " | ")),
    max_log2FC = max(avg_log2FC, na.rm = TRUE),
    mean_log2FC = mean(avg_log2FC, na.rm = TRUE),
    min_padj = min(p_val_adj, na.rm = TRUE),
    comparisons = paste(
      unique(paste(comparison, phase, sep = " | ")),
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  arrange(desc(n_comparisons_up), desc(mean_log2FC), min_padj)

write.csv(
  ranked_DTP_HSC_genes_for_plotting,
  file.path(fig_dir_hsc_deg, "Ranked_DTP_HSC_genes_for_plotting_global_and_phase.csv"),
  row.names = FALSE
)

top_30_DTP_HSC_genes <- ranked_DTP_HSC_genes_for_plotting %>%
  slice_head(n = 30) %>%
  pull(gene)

writeLines(
  top_30_DTP_HSC_genes,
  file.path(fig_dir_hsc_deg, "Top_30_DTP_HSC_genes_for_dotplot.txt")
)

message("Top genes for plotting:")
print(top_30_DTP_HSC_genes)


# ============================================================
# 12. Plot helpers
# ============================================================

make_star <- function(padj) {
  case_when(
    is.na(padj) ~ "",
    padj < 0.001 ~ "***",
    padj < 0.01 ~ "**",
    padj < 0.05 ~ "*",
    TRUE ~ ""
  )
}

plot_hsc_deg_dotplot <- function(deg_df, gene_order, title_text) {

  plot_df <- deg_df %>%
    filter(gene %in% gene_order) %>%
    mutate(
      star = make_star(p_val_adj),
      pct_DTP_HSC = pct.1 * 100,
      row_label = paste(comparison, phase, sep = " | ")
    )

  row_levels <- c(
    "diMF_DTP HSC vs all other cells | G2M",
    "diMF_DTP HSC vs all other cells | S",
    "diMF_DTP HSC vs all other cells | G1",
    "diMF_DTP HSC vs all other cells | All_cells",
    "diMF_DTP HSC vs NT HSC | G2M",
    "diMF_DTP HSC vs NT HSC | S",
    "diMF_DTP HSC vs NT HSC | G1",
    "diMF_DTP HSC vs NT HSC | All_cells"
  )

  plot_df <- plot_df %>%
    mutate(
      gene = factor(gene, levels = gene_order),
      row_label = factor(row_label, levels = row_levels)
    )

  fc_lim <- max(abs(plot_df$avg_log2FC), na.rm = TRUE)
  fc_lim <- ceiling(fc_lim)

  ggplot(plot_df, aes(x = gene, y = row_label)) +
    geom_point(
      aes(size = pct_DTP_HSC, color = avg_log2FC),
      alpha = 0.95
    ) +
    geom_text(
      aes(label = star),
      vjust = 1.9,
      size = 4.3,
      fontface = "bold",
      color = "black"
    ) +
    scale_color_gradientn(
      colors = c("#3B0F70", "#8C2981", "#DE4968", "#FCA636", "#F0F921"),
      limits = c(-fc_lim, fc_lim),
      name = "avg log2FC"
    ) +
    scale_size(
      range = c(1.5, 9),
      limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100),
      name = "% DTP_HSC\nexpressing"
    ) +
    guides(
      color = guide_colorbar(
        order = 1,
        title.position = "top",
        title.hjust = 0.5
      ),
      size = guide_legend(
        order = 2,
        title.position = "top",
        title.hjust = 0.5
      )
    ) +
    labs(
      title = title_text,
      subtitle = "Significance: * adjusted p < 0.05; ** adjusted p < 0.01; *** adjusted p < 0.001",
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
      plot.subtitle = element_text(hjust = 0.5, size = 12),
      axis.text.x = element_text(angle = 55, hjust = 1, face = "bold", color = "black"),
      axis.text.y = element_text(face = "bold", color = "black", size = 13),
      legend.title = element_text(face = "bold"),
      legend.position = "right"
    )
}


# ============================================================
# 13. Full dot plot: both comparisons together
# ============================================================

top_hsc_genes <- ranked_DTP_HSC_genes_for_plotting %>%
  slice_head(n = 25) %>%
  pull(gene)

p_DTP_HSC_DEG_dotplot <- plot_hsc_deg_dotplot(
  deg_df = all_DTP_HSC_DEG,
  gene_order = top_hsc_genes,
  title_text = "DTP HSC-focused DEG signatures"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_DEG_global_and_phase_dotplot_top25.png"),
  p_DTP_HSC_DEG_dotplot,
  width = 15,
  height = 8,
  dpi = 1200,
  bg = "white"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_DEG_global_and_phase_dotplot_top25.pdf"),
  p_DTP_HSC_DEG_dotplot,
  width = 15,
  height = 8,
  bg = "white"
)

writeLines(
  top_hsc_genes,
  file.path(fig_dir_hsc_plots, "Genes_plotted_full_DTP_HSC_DEG_dotplot_top25.txt")
)


# ============================================================
# 14. Separate plot: DTP HSC vs NT HSC
# ============================================================

deg_DTP_vs_NT_HSC_only <- all_DTP_HSC_DEG %>%
  filter(comparison == "diMF_DTP HSC vs NT HSC")

genes_DTP_vs_NT_HSC <- deg_DTP_vs_NT_HSC_only %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>%
  group_by(gene) %>%
  summarise(
    n_phases = n_distinct(phase),
    mean_log2FC = mean(avg_log2FC),
    min_padj = min(p_val_adj),
    .groups = "drop"
  ) %>%
  arrange(desc(n_phases), desc(mean_log2FC), min_padj) %>%
  slice_head(n = 20) %>%
  pull(gene)

p_DTP_vs_NT_HSC_dotplot <- plot_hsc_deg_dotplot(
  deg_df = deg_DTP_vs_NT_HSC_only,
  gene_order = genes_DTP_vs_NT_HSC,
  title_text = "diMF_DTP HSC vs NT HSC"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_vs_NT_HSC_global_and_phase_dotplot_top20.png"),
  p_DTP_vs_NT_HSC_dotplot,
  width = 12,
  height = 5.5,
  dpi = 1200,
  bg = "white"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_vs_NT_HSC_global_and_phase_dotplot_top20.pdf"),
  p_DTP_vs_NT_HSC_dotplot,
  width = 12,
  height = 5.5,
  bg = "white"
)

writeLines(
  genes_DTP_vs_NT_HSC,
  file.path(fig_dir_hsc_plots, "Genes_plotted_DTP_HSC_vs_NT_HSC_top20.txt")
)


# ============================================================
# 15. Separate plot: DTP HSC vs all other cells
# ============================================================

deg_DTP_HSC_vs_all_only <- all_DTP_HSC_DEG %>%
  filter(comparison == "diMF_DTP HSC vs all other cells")

genes_DTP_HSC_vs_all <- deg_DTP_HSC_vs_all_only %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>%
  group_by(gene) %>%
  summarise(
    n_phases = n_distinct(phase),
    mean_log2FC = mean(avg_log2FC),
    min_padj = min(p_val_adj),
    .groups = "drop"
  ) %>%
  arrange(desc(n_phases), desc(mean_log2FC), min_padj) %>%
  slice_head(n = 20) %>%
  pull(gene)

p_DTP_HSC_vs_all_dotplot <- plot_hsc_deg_dotplot(
  deg_df = deg_DTP_HSC_vs_all_only,
  gene_order = genes_DTP_HSC_vs_all,
  title_text = "diMF_DTP HSC vs all other cells"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_vs_all_other_global_and_phase_dotplot_top20.png"),
  p_DTP_HSC_vs_all_dotplot,
  width = 12,
  height = 5.5,
  dpi = 1200,
  bg = "white"
)

ggsave(
  file.path(fig_dir_hsc_plots, "DTP_HSC_vs_all_other_global_and_phase_dotplot_top20.pdf"),
  p_DTP_HSC_vs_all_dotplot,
  width = 12,
  height = 5.5,
  bg = "white"
)

writeLines(
  genes_DTP_HSC_vs_all,
  file.path(fig_dir_hsc_plots, "Genes_plotted_DTP_HSC_vs_all_other_top20.txt")
)


# ============================================================
# 16. Final saved file list
# ============================================================

message("DEG outputs saved in:")
message(fig_dir_hsc_deg)
print(list.files(fig_dir_hsc_deg, full.names = TRUE))

message("Plot outputs saved in:")
message(fig_dir_hsc_plots)
print(list.files(fig_dir_hsc_plots, full.names = TRUE))

message("Done.")
