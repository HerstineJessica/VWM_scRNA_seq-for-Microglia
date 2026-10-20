############################################################
## Run on the HPC from your local terminal:
ssh jah043@r1pl-hpcf-log01
srun --pty --nodes=1 --ntasks=1 --partition=himem --cpus-per-task=8 --mem=500G --time=08:00:00 bash
R
############################################################
## REPRODUCIBLE LOCKED PAN-MICROGLIA TARGET-GENE ANALYSIS
##
## This is the merged replacement for the original heatmap
## workflow plus the locked-analysis workflow.
##
## Contrasts, in this exact order:
##   1. affected vs WT
##   2. gfa1405 vs affected
##   3. CAG vs affected
##   4. gfaABC1D vs affected
##
## Core safeguards:
##   - pb_obj is READ ONLY; this script never qsave()s over it.
##   - DESeq2 is fit on the full pan-microglia gene matrix.
##   - The target gene panel is used only AFTER model fitting.
##   - Raw counts are never rounded or overwritten.
##   - The first fit is saved as a locked result.
##   - Later gene-list edits reuse the locked statistics.
############################################################

## HPC commands:
## ssh jah043@r1pl-hpcf-log01
## srun --pty --nodes=1 --ntasks=1 --partition=himem \
##   --cpus-per-task=8 --mem=500G --time=08:00:00 bash
## R

## =========================================================
## 0) Start clean and control numerical threading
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

required_packages <- c(
  "qs",
  "Matrix",
  "DESeq2",
  "dplyr",
  "tibble",
  "readr",
  "ComplexHeatmap",
  "circlize",
  "grid"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before continuing: ",
    paste(missing_packages, collapse = ", ")
  )
}

## =========================================================
## 1) Fixed paths and analysis settings
## =========================================================
objects_dir <- paste0(
  "/vast0/home/gdbradburylab/lab/jessica-meng/",
  "Jessica/final_analysis/objects"
)

analysis_dir <- paste0(
  "/vast0/home/gdbradburylab/lab/jessica-meng/",
  "Jessica/final_analysis/manual_annot"
)

## A new folder is used so old results are not overwritten.
outdir <- file.path(
  analysis_dir,
  "16F_microglia_Tammy_gene_panel_LOCKED"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

object_file <- file.path(
  objects_dir,
  "pseudobulk_counts_primary_EIF_with_meta.qs"
)

celltype_name <- "pan-microglia"

groups_keep <- c(
  "WT",
  "affected",
  "gfa1405",
  "CAG",
  "gfaABC1D"
)

## Positive log2FC means higher in the numerator.
contrast_tbl <- tibble::tribble(
  ~contrast,                ~numerator, ~denominator, ~pretty_label,
  "affected_vs_WT",         "affected", "WT",         "Affected vs WT",
  "gfa1405_vs_affected",    "gfa1405",  "affected",   "gfa1405 vs affected",
  "CAG_vs_affected",        "CAG",      "affected",   "CAG vs affected",
  "gfaABC1D_vs_affected",   "gfaABC1D", "affected",   "gfaABC(1)D vs affected"
)

contrast_order <- contrast_tbl$contrast

## These settings are saved with the locked analysis.
min_total_count <- 10L
alpha <- 0.05
use_independent_filtering <- TRUE
lfc_cap <- 4

## Increment this only when intentionally creating a genuinely
## new statistical analysis. Do not change it for a new gene list.
analysis_version <- "v1"

locked_file <- file.path(
  outdir,
  paste0(
    "LOCKED_pan_microglia_pairwise_DESeq2_",
    analysis_version,
    ".rds"
  )
)

group_colors <- c(
  "WT" = "white",
  "affected" = "#D73027",
  "gfa1405" = "#FFD92F",
  "CAG" = "#33A02C",
  "gfaABC1D" = "#1F78B4"
)

## =========================================================
## 2) Load the saved pseudobulk object READ ONLY
## =========================================================
if (!file.exists(object_file)) {
  stop("The pseudobulk object was not found: ", object_file)
}

## This reads the file into memory. No qsave() call is used anywhere
## in this script, so the saved .qs object cannot be overwritten here.
pb_obj <- qs::qread(object_file)

if (!all(c("counts", "meta") %in% names(pb_obj))) {
  stop("pb_obj must contain components named 'counts' and 'meta'.")
}

pb_counts_source <- pb_obj$counts
pb_meta <- as.data.frame(pb_obj$meta)

if (
  is.null(rownames(pb_counts_source)) ||
  is.null(colnames(pb_counts_source))
) {
  stop(
    "pb_obj$counts must have feature row names and ",
    "pseudobulk sample column names."
  )
}

if (anyDuplicated(rownames(pb_counts_source)) > 0L) {
  stop("Duplicated feature names were found in pb_obj$counts.")
}

if (anyDuplicated(colnames(pb_counts_source)) > 0L) {
  stop("Duplicated sample columns were found in pb_obj$counts.")
}

required_meta_columns <- c("celltype", "group")

missing_meta_columns <- setdiff(
  required_meta_columns,
  colnames(pb_meta)
)

if (length(missing_meta_columns) > 0L) {
  stop(
    "Metadata are missing these required columns: ",
    paste(missing_meta_columns, collapse = ", ")
  )
}

## Find the metadata column that actually matches count-matrix columns.
candidate_sample_columns <- c(
  "sample",
  "sample_id",
  "sampleID",
  "library",
  "lib",
  "pb_sample",
  "colname"
)

sample_column <- NA_character_

for (candidate in candidate_sample_columns) {
  if (candidate %in% colnames(pb_meta)) {
    candidate_values <- as.character(pb_meta[[candidate]])

    if (all(colnames(pb_counts_source) %in% candidate_values)) {
      sample_column <- candidate
      break
    }
  }
}

if (is.na(sample_column)) {
  if (
    !is.null(rownames(pb_meta)) &&
    all(colnames(pb_counts_source) %in% rownames(pb_meta))
  ) {
    pb_meta$sample_from_rownames <- rownames(pb_meta)
    sample_column <- "sample_from_rownames"
  } else {
    stop(
      "No metadata column could be matched unambiguously to ",
      "colnames(pb_obj$counts)."
    )
  }
}

pb_meta$sample <- as.character(pb_meta[[sample_column]])
pb_meta$celltype <- as.character(pb_meta$celltype)
pb_meta$group <- as.character(pb_meta$group)

pb_meta <- dplyr::filter(
  pb_meta,
  sample %in% colnames(pb_counts_source)
)

pb_meta <- dplyr::distinct(
  pb_meta,
  sample,
  .keep_all = TRUE
)

cat("\nAvailable cell types:\n")
print(sort(unique(pb_meta$celltype)))

cat("\nAvailable groups:\n")
print(sort(unique(pb_meta$group)))

## =========================================================
## 3) Isolate a fixed pan-microglia sample set
## =========================================================
if (!(celltype_name %in% pb_meta$celltype)) {
  stop(
    "The requested cell type '",
    celltype_name,
    "' was not found."
  )
}

meta_mg <- dplyr::filter(
  pb_meta,
  celltype == celltype_name,
  group %in% groups_keep
)

meta_mg <- dplyr::distinct(
  meta_mg,
  sample,
  .keep_all = TRUE
)

missing_groups <- setdiff(
  groups_keep,
  unique(meta_mg$group)
)

if (length(missing_groups) > 0L) {
  stop(
    "These required groups are absent from pan-microglia: ",
    paste(missing_groups, collapse = ", ")
  )
}

meta_mg$group <- factor(
  meta_mg$group,
  levels = groups_keep
)

## Fixed and explicit sample order.
meta_mg <- dplyr::arrange(
  meta_mg,
  group,
  sample
)

rownames(meta_mg) <- meta_mg$sample

counts_mg <- pb_counts_source[
  ,
  meta_mg$sample,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(counts_mg),
    rownames(meta_mg)
  )
)

if (any(Matrix::colSums(counts_mg) <= 0)) {
  stop(
    "At least one pan-microglia pseudobulk sample ",
    "has a zero-count library."
  )
}

sample_summary <- dplyr::count(
  meta_mg,
  group,
  name = "n_pseudobulk_samples"
)

sample_summary <- dplyr::arrange(
  sample_summary,
  factor(group, levels = groups_keep)
)

cat("\nPan-microglia pseudobulk samples per group:\n")
print(sample_summary)

if (any(sample_summary$n_pseudobulk_samples < 2L)) {
  warning(
    "At least one group has fewer than two biological ",
    "pseudobulk samples."
  )
}

sample_manifest <- data.frame(
  sample = colnames(counts_mg),
  group = as.character(
    meta_mg[colnames(counts_mg), "group"]
  ),
  library_size = as.numeric(
    Matrix::colSums(counts_mg)
  ),
  stringsAsFactors = FALSE
)

readr::write_csv(
  sample_manifest,
  file.path(
    outdir,
    "LOCKED_pan_microglia_sample_manifest.csv"
  )
)

## =========================================================
## 4) Verify that no raw values need to be altered
## =========================================================
get_stored_values <- function(x) {
  if (inherits(x, "sparseMatrix")) {
    return(x@x)
  }

  as.numeric(x)
}

stored_values <- get_stored_values(counts_mg)

if (any(!is.finite(stored_values))) {
  stop("Non-finite values were found in counts_mg.")
}

if (any(stored_values < 0)) {
  stop("Negative values were found in counts_mg.")
}

fractional_part <- stored_values - floor(stored_values)

if (any(fractional_part > 1e-8)) {
  stop(
    "counts_mg contains non-integer values. ",
    "This script will not round or alter them. ",
    "Confirm that pb_obj$counts contains raw counts."
  )
}

## Hash the source file. The object file and sample manifest are also
## stored in the lock so a later run cannot silently use different input.
object_md5 <- unname(
  tools::md5sum(object_file)
)

input_signature <- list(
  object_file = normalizePath(object_file),
  object_md5 = object_md5,
  count_dimensions = dim(counts_mg),
  feature_names = rownames(counts_mg),
  sample_manifest = sample_manifest
)

## =========================================================
## 5) Fit each pairwise DESeq2 comparison
## =========================================================
run_pairwise_deseq_locked <- function(
  counts_all,
  meta_all,
  numerator,
  denominator,
  contrast_name,
  min_total_count,
  alpha,
  use_independent_filtering
) {
  meta_ab <- dplyr::filter(
    meta_all,
    group %in% c(denominator, numerator)
  )

  meta_ab <- dplyr::distinct(
    meta_ab,
    sample,
    .keep_all = TRUE
  )

  meta_ab$group <- factor(
    as.character(meta_ab$group),
    levels = c(denominator, numerator)
  )

  meta_ab <- dplyr::arrange(
    meta_ab,
    group,
    sample
  )

  rownames(meta_ab) <- meta_ab$sample

  counts_ab <- counts_all[
    ,
    meta_ab$sample,
    drop = FALSE
  ]

  stopifnot(
    identical(
      colnames(counts_ab),
      rownames(meta_ab)
    )
  )

  ## A local base matrix is required by DESeq2.
  ## Values were verified as integer-valued above.
  ## No round() operation is performed.
  count_matrix <- as.matrix(counts_ab)
  storage.mode(count_matrix) <- "integer"

  if (any(count_matrix < 0L)) {
    stop(
      "Negative values were found for contrast ",
      contrast_name,
      "."
    )
  }

  total_count_all <- rowSums(count_matrix)
  n_samples_count_ge_1 <- rowSums(count_matrix >= 1L)
  n_samples_count_ge_10 <- rowSums(count_matrix >= 10L)

  keep <- total_count_all >= min_total_count

  if (sum(keep) < 2L) {
    stop(
      "Too few genes pass min_total_count = ",
      min_total_count,
      " for ",
      contrast_name,
      "."
    )
  }

  n_by_group <- table(meta_ab$group)

  if (any(n_by_group < 2L)) {
    warning(
      contrast_name,
      " has fewer than two samples in at least one group: ",
      paste(
        names(n_by_group),
        n_by_group,
        sep = "=",
        collapse = ", "
      )
    )
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_matrix[
      keep,
      ,
      drop = FALSE
    ],
    colData = meta_ab,
    design = ~ group
  )

  dds <- DESeq2::DESeq(
    dds,
    quiet = TRUE
  )

  res <- DESeq2::results(
    dds,
    contrast = c(
      "group",
      numerator,
      denominator
    ),
    alpha = alpha,
    independentFiltering = use_independent_filtering
  )

  tested_results <- as.data.frame(res)
  tested_results$feature_id <- rownames(tested_results)

  tested_results <- tested_results[
    ,
    c(
      "feature_id",
      "baseMean",
      "log2FoldChange",
      "lfcSE",
      "stat",
      "pvalue",
      "padj"
    ),
    drop = FALSE
  ]

  filter_status <- data.frame(
    feature_id = rownames(count_matrix),
    total_count_in_contrast = as.numeric(total_count_all),
    n_samples_count_ge_1 = as.integer(n_samples_count_ge_1),
    n_samples_count_ge_10 = as.integer(n_samples_count_ge_10),
    passes_min_total_count = as.logical(keep),
    stringsAsFactors = FALSE
  )

  full_results <- dplyr::left_join(
    filter_status,
    tested_results,
    by = "feature_id"
  )

  full_results$contrast <- contrast_name
  full_results$numerator <- numerator
  full_results$denominator <- denominator
  full_results$n_numerator <- unname(
    as.integer(n_by_group[numerator])
  )
  full_results$n_denominator <- unname(
    as.integer(n_by_group[denominator])
  )

  size_factor_table <- data.frame(
    contrast = contrast_name,
    sample = colnames(dds),
    group = as.character(
      meta_ab[colnames(dds), "group"]
    ),
    size_factor = DESeq2::sizeFactors(dds),
    stringsAsFactors = FALSE
  )

  list(
    results = full_results,
    size_factors = size_factor_table,
    sample_manifest = data.frame(
      sample = meta_ab$sample,
      group = as.character(meta_ab$group),
      stringsAsFactors = FALSE
    )
  )
}

## =========================================================
## 6) Create the lock once, then reuse it
## =========================================================
if (file.exists(locked_file)) {
  cat(
    "\nLocked DESeq2 results already exist. ",
    "Loading without refitting:\n",
    locked_file,
    "\n",
    sep = ""
  )

  locked_bundle <- readRDS(locked_file)

  if (
    !identical(
      locked_bundle$input_signature$object_md5,
      input_signature$object_md5
    )
  ) {
    stop(
      "The .qs object file differs from the file used for ",
      "the locked analysis."
    )
  }

  if (
    !identical(
      locked_bundle$input_signature$count_dimensions,
      input_signature$count_dimensions
    )
  ) {
    stop(
      "The pan-microglia count dimensions differ from ",
      "the locked analysis."
    )
  }

  if (
    !identical(
      locked_bundle$input_signature$feature_names,
      input_signature$feature_names
    )
  ) {
    stop(
      "The feature names/order differ from the locked analysis."
    )
  }

  if (
    !identical(
      locked_bundle$input_signature$sample_manifest,
      input_signature$sample_manifest
    )
  ) {
    stop(
      "The pan-microglia samples, groups, or library sizes ",
      "differ from the locked analysis."
    )
  }

  if (
    !identical(
      locked_bundle$settings$min_total_count,
      min_total_count
    ) ||
    !identical(
      locked_bundle$settings$alpha,
      alpha
    ) ||
    !identical(
      locked_bundle$settings$use_independent_filtering,
      use_independent_filtering
    ) ||
    !identical(
      locked_bundle$settings$contrast_tbl,
      contrast_tbl
    )
  ) {
    stop(
      "The statistical settings differ from the locked ",
      "analysis. Increase analysis_version only when ",
      "intentionally starting a new model."
    )
  }

} else {
  cat(
    "\nNo locked model exists for ",
    analysis_version,
    ". Fitting DESeq2 once.\n",
    sep = ""
  )

  pairwise_results <- vector(
    "list",
    length(contrast_order)
  )

  names(pairwise_results) <- contrast_order

  for (i in seq_len(nrow(contrast_tbl))) {
    contrast_name <- contrast_tbl$contrast[i]
    numerator <- contrast_tbl$numerator[i]
    denominator <- contrast_tbl$denominator[i]

    message(
      "Fitting ",
      contrast_name,
      " (",
      numerator,
      " vs ",
      denominator,
      ")"
    )

    pairwise_results[[contrast_name]] <-
      run_pairwise_deseq_locked(
        counts_all = counts_mg,
        meta_all = meta_mg,
        numerator = numerator,
        denominator = denominator,
        contrast_name = contrast_name,
        min_total_count = min_total_count,
        alpha = alpha,
        use_independent_filtering =
          use_independent_filtering
      )
  }

  all_gene_results <- dplyr::bind_rows(
    lapply(
      pairwise_results,
      function(x) x$results
    )
  )

  all_size_factors <- dplyr::bind_rows(
    lapply(
      pairwise_results,
      function(x) x$size_factors
    )
  )

  locked_bundle <- list(
    analysis_version = analysis_version,
    created = as.character(Sys.time()),
    input_signature = input_signature,
    settings = list(
      celltype_name = celltype_name,
      groups_keep = groups_keep,
      contrast_tbl = contrast_tbl,
      contrast_order = contrast_order,
      min_total_count = min_total_count,
      alpha = alpha,
      use_independent_filtering =
        use_independent_filtering,
      DESeq2_version = as.character(
        utils::packageVersion("DESeq2")
      )
    ),
    all_gene_results = all_gene_results,
    all_size_factors = all_size_factors
  )

  saveRDS(
    locked_bundle,
    locked_file
  )

  cat(
    "\nCreated locked model:\n",
    locked_file,
    "\n",
    sep = ""
  )
}

all_gene_results <- locked_bundle$all_gene_results
all_size_factors <- locked_bundle$all_size_factors

readr::write_csv(
  all_gene_results,
  file.path(
    outdir,
    paste0(
      "LOCKED_pan_microglia_all_gene_DESeq2_results_",
      analysis_version,
      ".csv"
    )
  ),
  na = "NA"
)

readr::write_csv(
  all_size_factors,
  file.path(
    outdir,
    paste0(
      "LOCKED_pan_microglia_size_factors_",
      analysis_version,
      ".csv"
    )
  ),
  na = "NA"
)

## =========================================================
## 7) EDIT ONLY THIS TARGET-GENE PANEL
## =========================================================
## Editing this block does not refit DESeq2 after the lock exists.
## Add aliases separated by semicolons when needed.

gene_panel_requested <- tibble::tribble(
  ~requested_gene, ~ensembl_id,            ~alias_symbol,             ~category,
  "Abca1",         NA_character_,          NA_character_,             "microglia",
  "Abcd1",         NA_character_,          NA_character_,             "peroxisome",
  "Apoe",          NA_character_,          NA_character_,             "microglia",
  "Asc",           "ENSMUSG00000030793",  "Pycard",                  "microglia",
  "Atf3",          "ENSMUSG00000026628",  NA_character_,             "ISR",
  "Atf4",          "ENSMUSG00000042406",  NA_character_,             "ISR",
  "Atf5",          "ENSMUSG00000038539",  NA_character_,             "ISR",
  "Atg7",          NA_character_,          NA_character_,             "microglia",
  "C1qa",          "ENSMUSG00000036887",  NA_character_,             "cytokines",
  "C1qb",          NA_character_,          NA_character_,             "cytokines",
  "C1qc",          NA_character_,          NA_character_,             "cytokines",
  "Ccl1",          "ENSMUSG00000000982",  "CCL1;CCl1",               "cytokines",
  "CCN1",          NA_character_,          "Ccn1;Cyr61;CYR61",       "microglia",
  "Cd63",          NA_character_,          NA_character_,             "microglia",
  "Eif2a",         "ENSMUSG00000027810",  NA_character_,             "VWM",
  "Eif2b5",        "ENSMUSG00000003235",  NA_character_,             "VWM",
  "Eif4A1",        "ENSMUSG00000059796",  "Eif4a1",                  "Stress granules",
  "Eif4e",         "ENSMUSG00000028156",  NA_character_,             "Stress granules",
  "Eif4ebp1",      "ENSMUSG00000031490",  NA_character_,             "ISR",
  "Eif4g1",        "ENSMUSG00000045983",  NA_character_,             "Stress granules",
  "Eif4g2",        NA_character_,          NA_character_,             "Uncategorized",
  "Eif4g3",        NA_character_,          NA_character_,             "Uncategorized",
  "FGF21",         NA_character_,          "Fgf21",                   "ISR",
  "G3bp1",         "ENSMUSG00000018583",  NA_character_,             "Stress granules",
  "G3bp2",         "ENSMUSG00000029405",  NA_character_,             "Stress granules",
  "GDF15",         NA_character_,          "Gdf15",                   "ISR",
  "Il1a",          "ENSMUSG00000027399",  NA_character_,             "cytokines",
  "Il1b",          "ENSMUSG00000027398",  NA_character_,             "cytokines",
  "Il6",           "ENSMUSG00000025746",  NA_character_,             "cytokines",
  "Itgax",         NA_character_,          NA_character_,             "microglia",
  "Mtor",          "ENSMUSG00000028991",  NA_character_,             "Stress granules",
  "Nfkb1",         "ENSMUSG00000028163",  NA_character_,             "cytokines",
  "Nfkb2",         NA_character_,          NA_character_,             "cytokines",
  "P2ry12",        NA_character_,          "P2RY12;P2Ry12",          "microglia",
  "Pex1",          NA_character_,          NA_character_,             "peroxisome",
  "Pex3",          NA_character_,          NA_character_,             "peroxisome",
  "Pex6",          NA_character_,          NA_character_,             "peroxisome",
  "Plp1",          "ENSMUSG00000031425",  "PLP1",                    "myelin",
  "Pparg",         NA_character_,          NA_character_,             "microglia",
  "Ppp1r15a",      "ENSMUSG00000040435",  NA_character_,             "ISR",
  "SDC4",          NA_character_,          "Sdc4",                    "microglia",
  "Slc7a5",        "ENSMUSG00000040010",  NA_character_,             "ISR",
  "Srebf2",        "ENSMUSG00000022463",  NA_character_,             "ISR",
  "Stau1",         "ENSMUSG00000039536",  NA_character_,             "Stress granules",
  "Stau2",         "ENSMUSG00000025920",  NA_character_,             "Stress granules",
  "Tgfb1",         NA_character_,          NA_character_,             "microglia/cytokines",
  "Tia1",          "ENSMUSG00000071337",  NA_character_,             "Stress granules",
  "Tial1",         "ENSMUSG00000030846",  NA_character_,             "Stress granules",
  "Tmem119",       "ENSMUSG00000054675",  NA_character_,             "microglia",
  "Tnf",           NA_character_,          NA_character_,             "cytokines",
  "Tnfaip8l2",     NA_character_,          NA_character_,             "Uncategorized",
  "Trem2",         NA_character_,          NA_character_,             "microglia",
  "Trib3",         "ENSMUSG00000032715",  NA_character_,             "ISR",
  "Ubap2l",        "ENSMUSG00000042520",  NA_character_,             "Stress granules"
)

gene_panel_requested$panel_id <- sprintf(
  "gene_%03d",
  seq_len(nrow(gene_panel_requested))
)

gene_panel_requested$category[
  is.na(gene_panel_requested$category) |
    trimws(gene_panel_requested$category) == ""
] <- "Uncategorized"

## =========================================================
## 8) Resolve gene symbols against the LOCKED feature universe
## =========================================================
split_aliases <- function(alias_symbol) {
  if (
    is.na(alias_symbol) ||
    trimws(alias_symbol) == ""
  ) {
    return(character(0))
  }

  trimws(
    strsplit(
      alias_symbol,
      ";",
      fixed = TRUE
    )[[1]]
  )
}

resolve_feature <- function(
  requested_gene,
  alias_symbol,
  ensembl_id,
  feature_names
) {
  candidates <- unique(
    c(
      requested_gene,
      split_aliases(alias_symbol),
      ensembl_id
    )
  )

  candidates <- candidates[
    !is.na(candidates) &
      trimws(candidates) != ""
  ]

  exact_index <- match(
    candidates,
    feature_names,
    nomatch = 0L
  )

  exact_index <- exact_index[
    exact_index > 0L
  ]

  if (length(exact_index) > 0L) {
    return(
      list(
        feature_id = feature_names[exact_index[1]],
        match_method = "exact"
      )
    )
  }

  case_index <- match(
    tolower(candidates),
    tolower(feature_names),
    nomatch = 0L
  )

  case_index <- case_index[
    case_index > 0L
  ]

  if (length(case_index) > 0L) {
    return(
      list(
        feature_id = feature_names[case_index[1]],
        match_method = "case-insensitive"
      )
    )
  }

  candidates_no_version <- sub(
    "\\.[0-9]+$",
    "",
    candidates
  )

  features_no_version <- sub(
    "\\.[0-9]+$",
    "",
    feature_names
  )

  ensembl_index <- match(
    candidates_no_version,
    features_no_version,
    nomatch = 0L
  )

  ensembl_index <- ensembl_index[
    ensembl_index > 0L
  ]

  if (length(ensembl_index) > 0L) {
    return(
      list(
        feature_id = feature_names[ensembl_index[1]],
        match_method = "Ensembl/version-normalized"
      )
    )
  }

  list(
    feature_id = NA_character_,
    match_method = "not found"
  )
}

feature_names <- unique(
  all_gene_results$feature_id
)

resolved_list <- lapply(
  seq_len(nrow(gene_panel_requested)),
  function(i) {
    resolve_feature(
      requested_gene =
        gene_panel_requested$requested_gene[i],
      alias_symbol =
        gene_panel_requested$alias_symbol[i],
      ensembl_id =
        gene_panel_requested$ensembl_id[i],
      feature_names = feature_names
    )
  }
)

gene_panel <- gene_panel_requested

gene_panel$feature_id <- vapply(
  resolved_list,
  function(x) x$feature_id,
  character(1)
)

gene_panel$match_method <- vapply(
  resolved_list,
  function(x) x$match_method,
  character(1)
)

gene_panel$display_gene <- ifelse(
  is.na(gene_panel$feature_id),
  paste0(
    gene_panel$requested_gene,
    " [not found]"
  ),
  ifelse(
    tolower(gene_panel$requested_gene) ==
      tolower(gene_panel$feature_id),
    gene_panel$requested_gene,
    paste0(
      gene_panel$requested_gene,
      " (",
      gene_panel$feature_id,
      ")"
    )
  )
)

category_levels <- unique(
  gene_panel$category
)

gene_panel$category <- factor(
  gene_panel$category,
  levels = category_levels
)

cat("\nGene matching summary:\n")
print(
  table(
    gene_panel$match_method,
    useNA = "ifany"
  )
)

cat("\nGenes not found:\n")
print(
  dplyr::select(
    dplyr::filter(
      gene_panel,
      is.na(feature_id)
    ),
    requested_gene,
    ensembl_id,
    category
  )
)

readr::write_csv(
  gene_panel,
  file.path(
    outdir,
    "microglia_target_gene_matching.csv"
  ),
  na = "NA"
)

## =========================================================
## 9) Extract locked target-gene statistics
## =========================================================
target_results <- dplyr::left_join(
  gene_panel,
  all_gene_results,
  by = "feature_id"
)

target_results <- dplyr::left_join(
  target_results,
  dplyr::select(
    contrast_tbl,
    contrast,
    pretty_label
  ),
  by = "contrast"
)

target_results$feature_found <-
  !is.na(target_results$feature_id)

target_results$tested_by_deseq2 <-
  target_results$passes_min_total_count &
  !is.na(target_results$log2FoldChange)

target_results$stars <- dplyr::case_when(
  !is.na(target_results$padj) &
    target_results$padj <= 0.0001 ~ "****",
  !is.na(target_results$padj) &
    target_results$padj <= 0.001 ~ "***",
  !is.na(target_results$padj) &
    target_results$padj <= 0.01 ~ "**",
  !is.na(target_results$padj) &
    target_results$padj <= alpha ~ "*",
  TRUE ~ ""
)

target_results$result_status <- dplyr::case_when(
  !target_results$feature_found ~
    "feature not found in source matrix",
  !target_results$passes_min_total_count ~
    paste0(
      "below min_total_count (",
      min_total_count,
      ")"
    ),
  is.na(target_results$log2FoldChange) ~
    "DESeq2 log2FC unavailable",
  is.na(target_results$padj) ~
    "log2FC estimated; padj unavailable/filtered",
  target_results$padj <= alpha ~
    "significant",
  TRUE ~
    "not significant"
)

target_results$contrast <- factor(
  target_results$contrast,
  levels = contrast_order
)

target_results <- dplyr::arrange(
  target_results,
  panel_id,
  contrast
)

readr::write_csv(
  target_results,
  file.path(
    outdir,
    "microglia_target_gene_LOCKED_DESeq2_results.csv"
  ),
  na = "NA"
)

## =========================================================
## 10) Export raw, unchanged counts for every target gene
## =========================================================
raw_expression_list <- lapply(
  seq_len(nrow(gene_panel)),
  function(i) {
    requested <- gene_panel$requested_gene[i]
    feature <- gene_panel$feature_id[i]
    category <- as.character(
      gene_panel$category[i]
    )

    if (is.na(feature)) {
      tibble::tibble(
        requested_gene = requested,
        feature_id = NA_character_,
        category = category,
        sample = colnames(counts_mg),
        raw_count = NA_real_
      )
    } else {
      tibble::tibble(
        requested_gene = requested,
        feature_id = feature,
        category = category,
        sample = colnames(counts_mg),
        raw_count = as.numeric(
          counts_mg[
            feature,
            ,
            drop = TRUE
          ]
        )
      )
    }
  }
)

raw_expression_long <- dplyr::bind_rows(
  raw_expression_list
)

raw_expression_long <- dplyr::left_join(
  raw_expression_long,
  sample_manifest,
  by = "sample"
)

raw_expression_long$group <- factor(
  raw_expression_long$group,
  levels = groups_keep
)

raw_expression_long$counts_per_million <-
  ifelse(
    !is.na(raw_expression_long$raw_count) &
      raw_expression_long$library_size > 0,
    raw_expression_long$raw_count /
      raw_expression_long$library_size * 1e6,
    NA_real_
  )

raw_expression_long <- dplyr::arrange(
  raw_expression_long,
  factor(
    requested_gene,
    levels = gene_panel$requested_gene
  ),
  group,
  sample
)

readr::write_csv(
  raw_expression_long,
  file.path(
    outdir,
    "microglia_target_gene_RAW_counts_by_sample.csv"
  ),
  na = "NA"
)

raw_group_summary <- dplyr::group_by(
  raw_expression_long,
  requested_gene,
  feature_id,
  category,
  group
)

raw_group_summary <- dplyr::summarise(
  raw_group_summary,
  n_pseudobulk_samples = dplyr::n(),
  n_nonzero_samples = if (
    all(is.na(raw_count))
  ) {
    NA_integer_
  } else {
    sum(raw_count > 0, na.rm = TRUE)
  },
  total_raw_count = if (
    all(is.na(raw_count))
  ) {
    NA_real_
  } else {
    sum(raw_count, na.rm = TRUE)
  },
  mean_raw_count = if (
    all(is.na(raw_count))
  ) {
    NA_real_
  } else {
    mean(raw_count, na.rm = TRUE)
  },
  median_raw_count = if (
    all(is.na(raw_count))
  ) {
    NA_real_
  } else {
    stats::median(
      raw_count,
      na.rm = TRUE
    )
  },
  mean_CPM = if (
    all(is.na(counts_per_million))
  ) {
    NA_real_
  } else {
    mean(
      counts_per_million,
      na.rm = TRUE
    )
  },
  median_CPM = if (
    all(is.na(counts_per_million))
  ) {
    NA_real_
  } else {
    stats::median(
      counts_per_million,
      na.rm = TRUE
    )
  },
  .groups = "drop"
)

raw_group_summary$group <- factor(
  raw_group_summary$group,
  levels = groups_keep
)

raw_group_summary <- dplyr::arrange(
  raw_group_summary,
  factor(
    requested_gene,
    levels = gene_panel$requested_gene
  ),
  group
)

readr::write_csv(
  raw_group_summary,
  file.path(
    outdir,
    "microglia_target_gene_RAW_group_summary.csv"
  ),
  na = "NA"
)

## =========================================================
## 11) Build plotting matrices from LOCKED results
## =========================================================
make_numeric_matrix <- function(
  results_df,
  value_column,
  contrasts_show
) {
  output <- matrix(
    NA_real_,
    nrow = nrow(gene_panel),
    ncol = length(contrasts_show),
    dimnames = list(
      gene_panel$panel_id,
      contrasts_show
    )
  )

  for (i in seq_len(nrow(results_df))) {
    row_name <- results_df$panel_id[i]
    column_name <- as.character(
      results_df$contrast[i]
    )

    if (
      !is.na(column_name) &&
      row_name %in% rownames(output) &&
      column_name %in% colnames(output)
    ) {
      output[
        row_name,
        column_name
      ] <- results_df[[value_column]][i]
    }
  }

  output
}

make_character_matrix <- function(
  results_df,
  value_column,
  contrasts_show
) {
  output <- matrix(
    "",
    nrow = nrow(gene_panel),
    ncol = length(contrasts_show),
    dimnames = list(
      gene_panel$panel_id,
      contrasts_show
    )
  )

  for (i in seq_len(nrow(results_df))) {
    row_name <- results_df$panel_id[i]
    column_name <- as.character(
      results_df$contrast[i]
    )

    if (
      !is.na(column_name) &&
      row_name %in% rownames(output) &&
      column_name %in% colnames(output)
    ) {
      value <- results_df[[value_column]][i]

      output[
        row_name,
        column_name
      ] <- ifelse(
        is.na(value),
        "",
        as.character(value)
      )
    }
  }

  output
}

lfc_matrix_all <- make_numeric_matrix(
  results_df = target_results,
  value_column = "log2FoldChange",
  contrasts_show = contrast_order
)

padj_matrix_all <- make_numeric_matrix(
  results_df = target_results,
  value_column = "padj",
  contrasts_show = contrast_order
)

star_matrix_all <- make_character_matrix(
  results_df = target_results,
  value_column = "stars",
  contrasts_show = contrast_order
)

matrix_metadata <- data.frame(
  panel_id = gene_panel$panel_id,
  requested_gene = gene_panel$requested_gene,
  display_gene = gene_panel$display_gene,
  feature_id = gene_panel$feature_id,
  category = as.character(gene_panel$category),
  match_method = gene_panel$match_method,
  stringsAsFactors = FALSE
)

readr::write_csv(
  cbind(
    matrix_metadata,
    as.data.frame(
      lfc_matrix_all,
      check.names = FALSE
    )
  ),
  file.path(
    outdir,
    "microglia_target_gene_LOCKED_log2FC_matrix.csv"
  ),
  na = "NA"
)

readr::write_csv(
  cbind(
    matrix_metadata,
    as.data.frame(
      padj_matrix_all,
      check.names = FALSE
    )
  ),
  file.path(
    outdir,
    "microglia_target_gene_LOCKED_padj_matrix.csv"
  ),
  na = "NA"
)

## =========================================================
## =========================================================
## 12) Updated heatmap function
## =========================================================
make_target_gene_heatmap <- function(
  lfc_matrix,
  star_matrix,
  contrasts_show,
  title,
  output_stem,
  width,
  height,
  annotation_mode = c("none", "treatment"),
  negative_label,
  positive_label
) {

  annotation_mode <- match.arg(annotation_mode)

  lfc_matrix <- lfc_matrix[
    ,
    contrasts_show,
    drop = FALSE
  ]

  star_matrix <- star_matrix[
    ,
    contrasts_show,
    drop = FALSE
  ]

  if (!identical(dim(lfc_matrix), dim(star_matrix))) {
    stop(
      "The log2FC and significance matrices ",
      "have different dimensions."
    )
  }

  if (!any(is.finite(lfc_matrix))) {
    stop(
      "No finite log2 fold changes are available ",
      "for this heatmap."
    )
  }

  ## Cap values only for the heatmap color display.
  ## The original log2FC values remain unchanged.
  plot_matrix <- pmax(
    pmin(lfc_matrix, lfc_cap),
    -lfc_cap
  )

  contrast_information <- dplyr::filter(
    contrast_tbl,
    contrast %in% contrasts_show
  )

  contrast_information$contrast <- factor(
    contrast_information$contrast,
    levels = contrasts_show
  )

  contrast_information <- dplyr::arrange(
    contrast_information,
    contrast
  )

  ## -------------------------------------------------------
  ## Optional treatment annotation
  ## -------------------------------------------------------
  if (annotation_mode == "treatment") {

    treatment_annotation <- factor(
      contrast_information$numerator,
      levels = names(group_colors)
    )

    top_annotation <- ComplexHeatmap::HeatmapAnnotation(
      Treatment = treatment_annotation,
      col = list(
        Treatment = group_colors
      ),
      border = TRUE,
      show_legend = FALSE,
      annotation_name_gp = grid::gpar(
        fontsize = 9,
        fontface = "bold"
      ),
      simple_anno_size = grid::unit(5, "mm")
    )

  } else {

    ## No numerator or denominator annotation for affected vs WT
    top_annotation <- NULL
  }

  category_factor <- factor(
    as.character(gene_panel$category),
    levels = category_levels
  )

  color_function <- circlize::colorRamp2(
    c(-lfc_cap, 0, lfc_cap),
    c("#2166AC", "white", "#B2182B")
  )

  build_heatmap <- function() {

    ComplexHeatmap::Heatmap(
      plot_matrix,

      name = "log2FC",

      col = color_function,

      na_col = "#E6E6E6",

      rect_gp = grid::gpar(
        col = "grey85",
        lwd = 0.5
      ),

      top_annotation = top_annotation,

      column_title = title,

      column_title_gp = grid::gpar(
        fontsize = 13,
        fontface = "bold"
      ),

      cluster_rows = FALSE,
      cluster_columns = FALSE,

      show_row_dend = FALSE,
      show_column_dend = FALSE,

      row_split = category_factor,
      cluster_row_slices = FALSE,

      row_gap = grid::unit(2, "mm"),

      row_title_rot = 0,

      row_title_gp = grid::gpar(
        fontsize = 9,
        fontface = "bold"
      ),

      row_labels = gene_panel$display_gene,

      column_labels = contrast_information$pretty_label,

      show_row_names = TRUE,
      show_column_names = TRUE,

      row_names_side = "left",

      row_names_gp = grid::gpar(
        fontsize = 7.5
      ),

      row_names_max_width = grid::unit(
        5.5,
        "cm"
      ),

      column_names_gp = grid::gpar(
        fontsize = 9
      ),

      column_names_rot = 35,

      width = grid::unit(
        max(
          24,
          28 * ncol(plot_matrix)
        ),
        "mm"
      ),

      ## Custom labels at the bottom and top of the color scale
      heatmap_legend_param = list(
        title = "log2FC",
        at = c(
          -lfc_cap,
          0,
          lfc_cap
        ),
        labels = c(
          paste0(
            "-",
            lfc_cap,
            "\n(",
            negative_label,
            ")"
          ),
          "0",
          paste0(
            "+",
            lfc_cap,
            "\n(",
            positive_label,
            ")"
          )
        ),
        labels_gp = grid::gpar(
          fontsize = 8
        ),
        title_gp = grid::gpar(
          fontsize = 9,
          fontface = "bold"
        ),
        legend_height = grid::unit(
          45,
          "mm"
        )
      ),

      cell_fun = function(
        j,
        i,
        x,
        y,
        width,
        height,
        fill
      ) {

        significance_label <- star_matrix[i, j]
        raw_lfc <- lfc_matrix[i, j]

        if (
          !is.na(raw_lfc) &&
          is.finite(raw_lfc) &&
          nzchar(significance_label)
        ) {

          text_color <- ifelse(
            abs(plot_matrix[i, j]) >=
              lfc_cap * 0.60,
            "white",
            "black"
          )

          grid::grid.text(
            significance_label,
            x = x,
            y = y,
            gp = grid::gpar(
              fontsize = 8,
              fontface = "bold",
              col = text_color
            )
          )
        }
      }
    )
  }

  significance_note <- paste0(
    "DESeq2 Benjamini-Hochberg adjusted P-values: ",
    "**** ≤ 0.0001; *** ≤ 0.001; ",
    "** ≤ 0.01; * ≤ 0.05; ",
    "gray = feature absent or result unavailable"
  )

  pdf_file <- file.path(
    outdir,
    paste0(output_stem, ".pdf")
  )

  png_file <- file.path(
    outdir,
    paste0(output_stem, ".png")
  )

  ## -------------------------------------------------------
  ## Save PDF
  ## -------------------------------------------------------
  grDevices::pdf(
    pdf_file,
    width = width,
    height = height,
    useDingbats = FALSE,
    onefile = FALSE
  )

  ComplexHeatmap::draw(
    build_heatmap(),
    heatmap_legend_side = "right",
    padding = grid::unit(
      c(12, 16, 14, 12),
      "mm"
    )
  )

  grid::grid.text(
    significance_note,
    x = grid::unit(0.5, "npc"),
    y = grid::unit(2.5, "mm"),
    gp = grid::gpar(
      fontsize = 7.5
    )
  )

  grDevices::dev.off()

  ## -------------------------------------------------------
  ## Save PNG
  ## -------------------------------------------------------
  grDevices::png(
    png_file,
    width = width,
    height = height,
    units = "in",
    res = 300
  )

  ComplexHeatmap::draw(
    build_heatmap(),
    heatmap_legend_side = "right",
    padding = grid::unit(
      c(12, 16, 14, 12),
      "mm"
    )
  )

  grid::grid.text(
    significance_note,
    x = grid::unit(0.5, "npc"),
    y = grid::unit(2.5, "mm"),
    gp = grid::gpar(
      fontsize = 7.5
    )
  )

  grDevices::dev.off()

  invisible(
    list(
      pdf = pdf_file,
      png = png_file
    )
  )
}


## =========================================================
## 13) Create the updated heatmaps
## =========================================================

## ---------------------------------------------------------
## Affected versus WT heatmap
## No numerator or denominator color annotation
## ---------------------------------------------------------
disease_outputs <- make_target_gene_heatmap(
  lfc_matrix = lfc_matrix_all,
  star_matrix = star_matrix_all,

  contrasts_show = c(
    "affected_vs_WT"
  ),

  title = paste0(
    "Targeted Gene Expression Changes in Microglia"
  ),

  output_stem = paste0(
    "Heatmap_Targeted_Gene_Expression_Changes_",
    "in_Microglia_affected_vs_WT"
  ),

  width = 8.5,

  height = max(
    10,
    0.24 * nrow(gene_panel) + 3
  ),

  annotation_mode = "none",

  negative_label = "lower in affected",
  positive_label = "higher in affected"
)


## ---------------------------------------------------------
## Treatment heatmap
## Only treatment-versus-affected comparisons are displayed
## Only the numerator colors are shown and labeled Treatment
## ---------------------------------------------------------
treatment_contrasts <- c(
  "gfa1405_vs_affected",
  "CAG_vs_affected",
  "gfaABC1D_vs_affected"
)

treatment_outputs <- make_target_gene_heatmap(
  lfc_matrix = lfc_matrix_all,
  star_matrix = star_matrix_all,

  contrasts_show = treatment_contrasts,

  title = paste0(
    "Targeted Gene Expression Changes in Microglia ",
    "After Treatment"
  ),

  output_stem = paste0(
    "Heatmap_Targeted_Gene_Expression_Changes_",
    "in_Microglia_After_Treatment"
  ),

  width = 11,

  height = max(
    10,
    0.24 * nrow(gene_panel) + 3
  ),

  annotation_mode = "treatment",

  negative_label = "lower after treatment",
  positive_label = "higher after treatment"
)


## ---------------------------------------------------------
## all heatmap
## ---------------------------------------------------------
treatment_contrasts2 <- c(
    "affected_vs_WT",
  "gfa1405_vs_affected",
  "CAG_vs_affected",
  "gfaABC1D_vs_affected"
)

treatment_outputs <- make_target_gene_heatmap(
  lfc_matrix = lfc_matrix_all,
  star_matrix = star_matrix_all,

  contrasts_show = treatment_contrasts2,

  title = paste0(
    "Targeted Gene Expression Changes in Microglia ",
    "After Treatment"
  ),

  output_stem = paste0(
    "Heatmap_Targeted_Gene_Expression_Changes_",
    "in_Microglia_all"
  ),

  width = 11,

  height = max(
    10,
    0.24 * nrow(gene_panel) + 3
  ),

  annotation_mode = "treatment",

  negative_label = "lower after treatment",
  positive_label = "higher after treatment"
)

## =========================================================
## 14) PLP1 audit
## =========================================================
plp1_results <- dplyr::filter(
  target_results,
  requested_gene == "Plp1"
)

plp1_raw <- dplyr::filter(
  raw_expression_long,
  requested_gene == "Plp1"
)

readr::write_csv(
  plp1_results,
  file.path(
    outdir,
    "PLP1_LOCKED_DESeq2_statistics.csv"
  ),
  na = "NA"
)

readr::write_csv(
  plp1_raw,
  file.path(
    outdir,
    "PLP1_RAW_counts_by_sample.csv"
  ),
  na = "NA"
)

cat("\nPLP1 locked DESeq2 results:\n")
print(
  dplyr::select(
    plp1_results,
    pretty_label,
    baseMean,
    log2FoldChange,
    pvalue,
    padj,
    total_count_in_contrast,
    passes_min_total_count,
    result_status
  ),
  n = Inf
)


A tibble: 4 × 8
  pretty_label    baseMean log2FoldChange  pvalue    padj total_count_in_contr…¹
  <chr>              <dbl>          <dbl>   <dbl>   <dbl>                  <dbl>
1 Affected vs WT      473.         -2.02  4.30e-6 8.57e-5                   1911
2 gfa1405 vs aff…     254.         -0.727 2.28e-3 1.44e-1                   1254
3 CAG vs affected     428.          0.544 3.63e-1 7.66e-1                   2195
4 gfaABC(1)D vs …     561.          0.799 2.33e-7 2.34e-5                   2991


## =========================================================
## 15) Significant-gene summary and session information
## =========================================================
significant_observed <- dplyr::filter(
  target_results,
  !is.na(padj),
  padj <= alpha
)

significant_observed$contrast <- as.character(
  significant_observed$contrast
)

significant_summary <- dplyr::summarise(
  dplyr::group_by(
    significant_observed,
    contrast
  ),
  n_significant = dplyr::n(),
  significant_genes = paste(
    display_gene,
    collapse = ", "
  ),
  .groups = "drop"
)

significant_summary <- dplyr::left_join(
  dplyr::select(
    contrast_tbl,
    contrast
  ),
  significant_summary,
  by = "contrast"
)

significant_summary$n_significant <- dplyr::coalesce(
  significant_summary$n_significant,
  0L
)

significant_summary$significant_genes <-
  dplyr::coalesce(
    significant_summary$significant_genes,
    "None"
  )

significant_summary$contrast <- factor(
  significant_summary$contrast,
  levels = contrast_order
)

significant_summary <- dplyr::arrange(
  significant_summary,
  contrast
)

readr::write_csv(
  significant_summary,
  file.path(
    outdir,
    "microglia_target_gene_significant_summary.csv"
  )
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(
    outdir,
    "sessionInfo_microglia_LOCKED_analysis.txt"
  )
)

cat("\nAnalysis complete.\n")
cat("Saved source object was read only and was not overwritten.\n")
cat("Locked statistics file:\n", locked_file, "\n", sep = "")
cat("Output directory:\n", normalizePath(outdir), "\n", sep = "")
cat("\nHeatmaps:\n")
cat(disease_outputs$pdf, "\n")
cat(disease_outputs$png, "\n")
cat(all_outputs$pdf, "\n")
cat(all_outputs$png, "\n")



##for legend:
### Heatmap colors represent DESeq2 log2 fold changes and are capped at ±4 for visualization; uncapped values are reported in the accompanying results table.