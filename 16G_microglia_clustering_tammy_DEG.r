############################################################
## MICROGLIA: AFFECTED vs WT
##
## Outputs:
##   1. Existing/global UMAP coordinates, microglia only
##   2. Microglia-only re-embedded UMAP
##   3. Split affected vs WT UMAP
##   4. Full affected-vs-WT pseudobulk DESeq2 results
##   5. Significant DEG tables
##   6. Volcano plot
##
## IMPORTANT:
##   - UMAP = single-cell Seurat object
##   - DEG = previously LOCKED pseudobulk DESeq2 statistics
##   - Existing objects are READ ONLY
############################################################

rm(list = ls())
gc()

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

set.seed(132)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

############################################################
## 1. PATHS
############################################################

objects_dir <- paste0(
  "/vast0/home/gdbradburylab/lab/jessica-meng/",
  "Jessica/final_analysis/objects"
)

analysis_dir <- paste0(
  "/vast0/home/gdbradburylab/lab/jessica-meng/",
  "Jessica/final_analysis/manual_annot"
)

outdir <- file.path(
  analysis_dir,
  "16G_microglia_affected_vs_WT"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

############################################################
## 2. LOAD SINGLE-CELL OBJECT
############################################################

seurat_file <- file.path(
  objects_dir,
  "all_p_final_manual.qs"
)

if (!file.exists(seurat_file)) {
  stop("Cannot find Seurat object: ", seurat_file)
}

all_p <- qs::qread(seurat_file)

cat("\nLoaded Seurat object.\n")
cat("Cells:", ncol(all_p), "\n")

############################################################
## 3. IDENTIFY AFFECTED + WT MICROGLIA
############################################################

meta <- all_p[[]]

required_columns <- c(
  "auto_celltype_named",
  "group"
)

missing_columns <- setdiff(
  required_columns,
  colnames(meta)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

## Use all annotations containing the word microglia.
## This avoids problems with capitalization or hyphenation.
is_microglia <- grepl(
  "microglia",
  as.character(meta$auto_celltype_named),
  ignore.case = TRUE
)

is_group <- as.character(meta$group) %in% c(
  "WT",
  "affected"
)

keep <- is_microglia & is_group

## Match your downstream analysis convention:
## remove animals marked Found Dead if status is available.
if ("status" %in% colnames(meta)) {

  keep <- keep & (
    is.na(meta$status) |
      as.character(meta$status) == "Alive"
  )
}

cells_keep <- rownames(meta)[keep]

if (length(cells_keep) == 0) {
  stop("No affected/WT microglia were identified.")
}

mg <- subset(
  all_p,
  cells = cells_keep
)

mg$group <- factor(
  as.character(mg$group),
  levels = c("WT", "affected")
)

cat("\nMicroglia annotation labels retained:\n")
print(
  table(mg$auto_celltype_named)
)

cat("\nCells per group:\n")
print(
  table(mg$group)
)

if ("orig.ident" %in% colnames(mg[[]])) {

  cat("\nCells per animal and group:\n")

  print(
    table(
      mg$group,
      mg$orig.ident
    )
  )

  animal_summary <- mg[[]] %>%
    tibble::rownames_to_column("cell") %>%
    dplyr::count(
      group,
      orig.ident,
      name = "n_cells"
    )

  readr::write_csv(
    animal_summary,
    file.path(
      outdir,
      "microglia_cell_counts_by_animal.csv"
    )
  )
}

############################################################
## 4. UMAP #1
## EXISTING GLOBAL EMBEDDING, MICROGLIA ONLY
############################################################

group_colors <- c(
  "WT" = "#666666",
  "affected" = "#D73027"
)

if ("umap" %in% Reductions(mg)) {

  p_global <- DimPlot(
    mg,
    reduction = "umap",
    group.by = "group",
    cols = group_colors,
    pt.size = 0.35
  ) +
    ggtitle(
      "Microglia: Affected vs WT\nGlobal UMAP embedding"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )

  ggsave(
    file.path(
      outdir,
      "UMAP_microglia_affected_vs_WT_global.pdf"
    ),
    p_global,
    width = 7,
    height = 6
  )

  ggsave(
    file.path(
      outdir,
      "UMAP_microglia_affected_vs_WT_global.png"
    ),
    p_global,
    width = 7,
    height = 6,
    dpi = 300
  )

} else {

  message(
    "Existing UMAP reduction not present; ",
    "skipping global-coordinate UMAP."
  )
}

############################################################
## 5. MICROGLIA-ONLY RE-EMBEDDING
############################################################

mg_reembed <- mg

DefaultAssay(mg_reembed) <- "RNA"

## Normalize from the RNA assay after subsetting.
## This creates an embedding specifically optimized for
## affected + WT microglia.

mg_reembed <- NormalizeData(
  mg_reembed,
  verbose = FALSE
)

mg_reembed <- FindVariableFeatures(
  mg_reembed,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

mg_reembed <- ScaleData(
  mg_reembed,
  features = VariableFeatures(mg_reembed),
  verbose = FALSE
)

mg_reembed <- RunPCA(
  mg_reembed,
  features = VariableFeatures(mg_reembed),
  npcs = 30,
  verbose = FALSE
)

mg_reembed <- FindNeighbors(
  mg_reembed,
  dims = 1:20,
  verbose = FALSE
)

## Subclusters are useful for determining whether disease
## preferentially occupies particular microglial states.
mg_reembed <- FindClusters(
  mg_reembed,
  resolution = 0.4,
  verbose = FALSE
)

mg_reembed <- RunUMAP(
  mg_reembed,
  dims = 1:20,
  metric = "euclidean",
  seed.use = 132,
  verbose = FALSE
)

############################################################
## 6. UMAP #2
## MICROGLIA-ONLY, COLORED BY DISEASE GROUP
############################################################

p_mg <- DimPlot(
  mg_reembed,
  reduction = "umap",
  group.by = "group",
  cols = group_colors,
  pt.size = 0.4,
  shuffle = TRUE
) +
  ggtitle(
    "Microglia: Affected vs WT"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_affected_vs_WT.pdf"
  ),
  p_mg,
  width = 7,
  height = 6
)

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_affected_vs_WT.png"
  ),
  p_mg,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## 7. UMAP #3
## SAME EMBEDDING, SPLIT WT AND AFFECTED
############################################################

p_split <- DimPlot(
  mg_reembed,
  reduction = "umap",
  group.by = "group",
  split.by = "group",
  cols = group_colors,
  pt.size = 0.4
) +
  ggtitle(
    "Microglia: WT and Affected"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_SPLIT_affected_vs_WT.pdf"
  ),
  p_split,
  width = 11,
  height = 5.5
)

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_SPLIT_affected_vs_WT.png"
  ),
  p_split,
  width = 11,
  height = 5.5,
  dpi = 300
)

############################################################
## 8. UMAP #4
## MICROGLIAL SUBCLUSTERS
############################################################

p_cluster <- DimPlot(
  mg_reembed,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.4
) +
  ggtitle(
    "Microglial subclusters: Affected + WT"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_clusters.pdf"
  ),
  p_cluster,
  width = 7,
  height = 6
)

ggsave(
  file.path(
    outdir,
    "UMAP_microglia_reembedded_clusters.png"
  ),
  p_cluster,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## 9. SAVE UMAP COORDINATES
############################################################

umap_coordinates <- Embeddings(
  mg_reembed,
  reduction = "umap"
) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell")

umap_metadata <- mg_reembed[[]] %>%
  tibble::rownames_to_column("cell")

umap_export <- dplyr::left_join(
  umap_coordinates,
  umap_metadata,
  by = "cell"
)

readr::write_csv(
  umap_export,
  file.path(
    outdir,
    "microglia_affected_vs_WT_UMAP_coordinates.csv"
  )
)

############################################################
## 10. DIFFERENTIAL GENE EXPRESSION
##
## DO NOT RUN FindMarkers().
##
## Reuse the locked pseudobulk DESeq2 model from the
## target-gene analysis.
############################################################

locked_file <- file.path(
  analysis_dir,
  "16F_microglia_Tammy_gene_panel_LOCKED",
  "LOCKED_pan_microglia_pairwise_DESeq2_v1.rds"
)

if (!file.exists(locked_file)) {
  stop(
    "Locked DESeq2 file not found: ",
    locked_file
  )
}

locked_bundle <- readRDS(
  locked_file
)

all_gene_results <- locked_bundle$all_gene_results

############################################################
## 11. EXTRACT AFFECTED vs WT ONLY
############################################################

deg <- all_gene_results %>%
  dplyr::filter(
    contrast == "affected_vs_WT"
  )

if (nrow(deg) == 0) {
  stop(
    "affected_vs_WT was not found in locked results."
  )
}

## Positive log2FC = higher in affected
## Negative log2FC = lower in affected

deg <- deg %>%
  mutate(
    FDR_significant =
      !is.na(padj) &
      padj <= 0.05,

    DEG_0.5 =
      !is.na(padj) &
      padj <= 0.05 &
      abs(log2FoldChange) >= 0.5,

    direction = case_when(
      !is.na(padj) &
        padj <= 0.05 &
        log2FoldChange > 0 ~
        "Higher in affected",

      !is.na(padj) &
        padj <= 0.05 &
        log2FoldChange < 0 ~
        "Lower in affected",

      TRUE ~
        "Not significant"
    )
  ) %>%
  arrange(
    padj,
    desc(abs(log2FoldChange))
  )

############################################################
## 12. EXPORT FULL DEG TABLE
############################################################

readr::write_csv(
  deg,
  file.path(
    outdir,
    "Microglia_ALL_GENES_affected_vs_WT_DESeq2.csv"
  ),
  na = "NA"
)

############################################################
## 13. SIGNIFICANT GENES
## padj <= 0.05
############################################################

deg_sig <- deg %>%
  filter(
    !is.na(padj),
    padj <= 0.05
  )

readr::write_csv(
  deg_sig,
  file.path(
    outdir,
    "Microglia_SIGNIFICANT_DEGs_affected_vs_WT_FDR0.05.csv"
  ),
  na = "NA"
)

############################################################
## 14. SIGNIFICANT + >= 0.5 ABSOLUTE log2FC
############################################################

deg_sig_lfc <- deg %>%
  filter(
    !is.na(padj),
    padj <= 0.05,
    abs(log2FoldChange) >= 0.5
  )

readr::write_csv(
  deg_sig_lfc,
  file.path(
    outdir,
    paste0(
      "Microglia_SIGNIFICANT_DEGs_affected_vs_WT_",
      "FDR0.05_absLFC0.5.csv"
    )
  ),
  na = "NA"
)

############################################################
## 15. UPREGULATED IN AFFECTED
############################################################

deg_up <- deg_sig %>%
  filter(
    log2FoldChange > 0
  ) %>%
  arrange(
    padj,
    desc(log2FoldChange)
  )

readr::write_csv(
  deg_up,
  file.path(
    outdir,
    "Microglia_DEGs_HIGHER_in_affected.csv"
  ),
  na = "NA"
)

############################################################
## 16. DOWNREGULATED IN AFFECTED
############################################################

deg_down <- deg_sig %>%
  filter(
    log2FoldChange < 0
  ) %>%
  arrange(
    padj,
    log2FoldChange
  )

readr::write_csv(
  deg_down,
  file.path(
    outdir,
    "Microglia_DEGs_LOWER_in_affected.csv"
  ),
  na = "NA"
)

############################################################
## 17. VOLCANO PLOT
############################################################

volcano_df <- deg %>%
  filter(
    passes_min_total_count,
    !is.na(log2FoldChange),
    !is.na(pvalue)
  ) %>%
  mutate(
    minus_log10_padj = ifelse(
      !is.na(padj) & padj > 0,
      -log10(padj),
      NA_real_
    ),

    volcano_group = case_when(
      !is.na(padj) &
        padj <= 0.05 &
        log2FoldChange >= 0.5 ~
        "Higher in affected",

      !is.na(padj) &
        padj <= 0.05 &
        log2FoldChange <= -0.5 ~
        "Lower in affected",

      TRUE ~
        "Not significant"
    )
  )

p_volcano <- ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj,
    color = volcano_group
  )
) +
  geom_point(
    alpha = 0.65,
    size = 1.5
  ) +
  geom_vline(
    xintercept = c(-0.5, 0.5),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  scale_color_manual(
    values = c(
      "Higher in affected" = "#B2182B",
      "Lower in affected" = "#2166AC",
      "Not significant" = "grey75"
    )
  ) +
  labs(
    title = "Microglia Differential Gene Expression",
    subtitle = "Affected vs WT",
    x = "log2 fold change\n(positive = higher in affected)",
    y = expression(-log[10]("adjusted P-value")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    outdir,
    "Volcano_microglia_affected_vs_WT.pdf"
  ),
  p_volcano,
  width = 7,
  height = 6
)

ggsave(
  file.path(
    outdir,
    "Volcano_microglia_affected_vs_WT.png"
  ),
  p_volcano,
  width = 7,
  height = 6,
  dpi = 300
)

############################################################
## 18. TOP 25 HIGHER + LOWER GENES
############################################################

top_up <- deg_up %>%
  slice_head(n = 25)

top_down <- deg_down %>%
  slice_head(n = 25)

top_DEGs <- bind_rows(
  top_up %>%
    mutate(DEG_class = "Higher in affected"),

  top_down %>%
    mutate(DEG_class = "Lower in affected")
)

readr::write_csv(
  top_DEGs,
  file.path(
    outdir,
    "Microglia_TOP25_UP_DOWN_affected_vs_WT.csv"
  ),
  na = "NA"
)

############################################################
## 19. CONSOLE SUMMARY
############################################################

cat("\n========================================\n")
cat("MICROGLIA AFFECTED vs WT SUMMARY\n")
cat("========================================\n")

cat(
  "\nTotal genes represented in result table:",
  nrow(deg),
  "\n"
)

cat(
  "Genes tested by DESeq2:",
  sum(
    deg$passes_min_total_count &
      !is.na(deg$log2FoldChange)
  ),
  "\n"
)

cat(
  "FDR-significant genes:",
  nrow(deg_sig),
  "\n"
)

cat(
  "Higher in affected:",
  nrow(deg_up),
  "\n"
)

cat(
  "Lower in affected:",
  nrow(deg_down),
  "\n"
)

cat(
  "FDR <= 0.05 AND |log2FC| >= 0.5:",
  nrow(deg_sig_lfc),
  "\n"
)

cat("\nTop genes higher in affected:\n")

print(
  deg_up %>%
    select(
      feature_id,
      baseMean,
      log2FoldChange,
      padj
    ) %>%
    slice_head(n = 20),
  n = 20
)

cat("\nTop genes lower in affected:\n")

print(
  deg_down %>%
    select(
      feature_id,
      baseMean,
      log2FoldChange,
      padj
    ) %>%
    slice_head(n = 20),
  n = 20
)

############################################################
## 20. SAVE MICROGLIA-ONLY SEURAT OBJECT
############################################################

## This is a NEW object.
## It does NOT overwrite all_p_final_manual.qs.

qs::qsave(
  mg_reembed,
  file.path(
    outdir,
    "microglia_affected_vs_WT_reembedded.qs"
  )
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    outdir,
    "sessionInfo_microglia_affected_vs_WT.txt"
  )
)

cat(
  "\nAnalysis complete.\nOutputs saved to:\n",
  normalizePath(outdir),
  "\n",
  sep = ""
)