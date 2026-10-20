
############################################################
## ALL ANNOTATED CNS CELL TYPES: AFFECTED vs WT
##
## Input: all_p_final_manual.qs
##
## Outputs:
## 1. UMAP colored by annotated cell type
## 2. UMAP colored by affected vs WT
## 3. Cell-type counts by group
## 4. UMAP coordinates with metadata
## 5. Session information
##
## Original Seurat object file is READ ONLY.
############################################################

## =========================================================
## 0. Setup
## =========================================================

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

## =========================================================
## 1. Directories
## =========================================================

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
  "16H_all_celltypes_affected_vs_WT_UMAP"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

## =========================================================
## 2. Load final annotated Seurat object
## =========================================================

all_p <- qs::qread(
  file.path(
    objects_dir,
    "all_p_final_manual.qs"
  )
)

cat("\nTotal cells loaded:", ncol(all_p), "\n")

cat("\nAvailable annotation labels:\n")
print(sort(unique(all_p$auto_celltype_named)))

cat("\nAvailable groups:\n")
print(table(all_p$group, useNA = "ifany"))

## =========================================================
## 3. Keep only affected and WT
## =========================================================

meta <- all_p[[]]

required_columns <- c(
  "group",
  "auto_celltype_named"
)

stopifnot(
  all(required_columns %in% colnames(meta))
)

keep <- as.character(meta$group) %in% c(
  "WT",
  "affected"
)

# Exclude missing annotations
keep <- keep &
  !is.na(meta$auto_celltype_named) &
  trimws(as.character(meta$auto_celltype_named)) != ""

# Retain alive-only convention when status exists
if ("status" %in% colnames(meta)) {
  keep <- keep &
    !is.na(meta$status) &
    as.character(meta$status) == "Alive"
}

cells_keep <- rownames(meta)[keep]

if (length(cells_keep) == 0) {
  stop("No WT or affected cells retained.")
}

aw <- subset(
  all_p,
  cells = cells_keep
)

aw$group <- factor(
  as.character(aw$group),
  levels = c("WT", "affected")
)

aw$celltype_plot <- factor(
  as.character(aw$auto_celltype_named),
  levels = sort(
    unique(as.character(aw$auto_celltype_named))
  )
)

cat("\nRemaining cells by group:\n")
print(table(aw$group))

cat("\nCell types retained:\n")
print(table(aw$celltype_plot))

## =========================================================
## 4. Confirm original UMAP
## =========================================================

if (!"umap" %in% Reductions(aw)) {
  stop("Original UMAP not found.")
}

## =========================================================
## 5. Colors
## =========================================================

group_colors <- c(
  "WT" = "#444444",
  "affected" = "#D62828"
)

celltypes <- levels(aw$celltype_plot)

# Consistent named palette for cell types
celltype_colors <- setNames(
  grDevices::hcl.colors(
    length(celltypes),
    palette = "Dynamic"
  ),
  celltypes
)

## =========================================================
## 6. UMAP #1: Colored by annotated cell type
## =========================================================

p_celltypes <- DimPlot(
  aw,
  reduction = "umap",
  group.by = "celltype_plot",
  cols = celltype_colors,
  label = FALSE,
  pt.size = 0.4,
  raster = FALSE,
  shuffle = TRUE
) +
  ggtitle(
    "Annotated CNS Cell Populations: Affected + WT"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5
    ),
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  guides(
    color = guide_legend(
      title = "Cell Type",
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

print(p_celltypes)

ggsave(
  filename = file.path(
    outdir,
    "UMAP_ALL_celltypes_annotated_legend.png"
  ),
  plot = p_celltypes,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

## =========================================================
## 7. UMAP #2: Colored by affected vs WT
## =========================================================

p_group <- DimPlot(
  aw,
  reduction = "umap",
  group.by = "group",
  cols = group_colors,
  label = FALSE,
  pt.size = 0.4,
  raster = FALSE,
  shuffle = TRUE
) +
  ggtitle(
    "Annotated CNS Cell Populations: Affected + WT"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5
    ),
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 11)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

print(p_group)

ggsave(
  filename = file.path(
    outdir,
    "UMAP_ALL_celltypes_affected_plus_WT.png"
  ),
  plot = p_group,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

## =========================================================
## 8. Export cell-type counts
## =========================================================

celltype_counts <- aw[[]] %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::count(
    group,
    celltype_plot,
    name = "n_cells"
  ) %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(
    percent = 100 * n_cells / sum(n_cells)
  ) %>%
  dplyr::ungroup()

readr::write_csv(
  celltype_counts,
  file.path(
    outdir,
    "Celltype_counts_affected_vs_WT.csv"
  )
)

## =========================================================
## 9. Export UMAP coordinates
## =========================================================

umap_coords <- as.data.frame(
  Embeddings(
    aw,
    reduction = "umap"
  )
) %>%
  tibble::rownames_to_column("cell")

cell_metadata <- aw[[]] %>%
  tibble::rownames_to_column("cell")

umap_export <- dplyr::left_join(
  umap_coords,
  cell_metadata,
  by = "cell"
)

readr::write_csv(
  umap_export,
  file.path(
    outdir,
    "ALL_celltypes_affected_vs_WT_UMAP_coordinates.csv"
  )
)

## =========================================================
## 10. Session information
## =========================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    outdir,
    "sessionInfo_ALL_celltypes_UMAP.txt"
  )
)

## =========================================================
## 11. Completion
## =========================================================

cat("\nAnalysis complete.\n")
cat(
  "Outputs saved to:\n",
  normalizePath(outdir),
  "\n"
)

cat("\nGenerated plots:\n")
print(list.files(
  outdir,
  pattern = "\\.png$"
))
