############################################################
## 16F–16H: CLEAN DATA REANALYSIS / LOCKED DESEQ2 v2
## Reconstructed from the supplied console transcript.
## Run the entire script using source() or Rscript; do not
## paste individual commands into the interactive console.
## Original inputs and v1 output directories are read-only.
############################################################
(function() {
old_options <- options(warn = 1)
on.exit(options(old_options), add = TRUE)
run_start <- Sys.time()
base_dir <- "/vast0/home/gdbradburylab/lab/jessica-meng/Jessica/final_analysis"
inputs <- file.path(base_dir, "objects", c(
  "pseudobulk_counts_primary_EIF_with_meta.qs", "all_p_final_manual.qs"))
if (!all(file.exists(inputs))) stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
input_md5 <- tools::md5sum(inputs)
root <- file.path(base_dir, "manual_annot")
folders <- file.path(root, c("16F_microglia_Tammy_gene_panel_LOCKED_v2",
 "16G_microglia_affected_vs_WT_v2", "16H_all_celltypes_affected_vs_WT_UMAP_v2"))
lock <- file.path(folders[1], "LOCKED_pan_microglia_pairwise_DESeq2_v2.rds")
prior_lock <- if (file.exists(lock)) tools::md5sum(lock) else NULL
old_lock <- file.path(root, "16F_microglia_Tammy_gene_panel_LOCKED", "LOCKED_pan_microglia_pairwise_DESeq2_v1.rds")
old_md5 <- if (file.exists(old_lock)) tools::md5sum(old_lock) else NULL
cat("Starting 16F: locked DESeq2 and target gene analysis\n")
local({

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
  "16F_microglia_Tammy_gene_panel_LOCKED_v2"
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
analysis_version <- "v2"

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

  if (file.exists(locked_file)) stop("Lock appeared during fitting; do not overwrite.")
  tmp_lock <- tempfile(pattern = "new_lock_", tmpdir = dirname(locked_file))
  saveRDS(locked_bundle, tmp_lock)
  if (!file.link(tmp_lock, locked_file)) {
    unlink(tmp_lock)
    stop("Could not create the new lock without overwriting an existing file.")
  }
  unlink(tmp_lock)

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

all_outputs <- make_target_gene_heatmap(
  lfc_matrix = lfc_matrix_all,
  star_matrix = star_matrix_all,

  contrasts_show = treatment_contrasts2,

  title = paste0(
    "Targeted Gene Expression Changes in Microglia ",
    "Across All Contrasts"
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

  annotation_mode = "none",

  negative_label = "lower in numerator",
  positive_label = "higher in numerator"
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
############################################################
## Export raw pan-microglia pseudobulk counts for:
## FGF21, Ccl1, CCN1/Cyr61, and P2ry12
##
## Run this block after the main analysis has created:
##   counts_mg, meta_mg, groups_keep, and outdir
##
## This version explicitly namespaces dplyr/tidyr functions
## to prevent select(), count(), and other masking conflicts.
############################################################

## =========================================================
## 0) Confirm required objects and packages
## =========================================================
required_objects <- c("counts_mg", "meta_mg", "groups_keep", "outdir")

missing_objects <- required_objects[
  !vapply(
    required_objects,
    function(x) exists(x, inherits = TRUE),
    logical(1)
  )
]

if (length(missing_objects) > 0L) {
  stop(
    "Run the main microglia pseudobulk script through Section 6 first. ",
    "Missing objects: ",
    paste(missing_objects, collapse = ", ")
  )
}

required_packages <- c("dplyr", "tidyr", "tibble", "readr", "Matrix")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before continuing: ",
    paste(missing_packages, collapse = ", ")
  )
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## =========================================================
## 1) Define requested genes and aliases
## =========================================================
gene_lookup <- tibble::tibble(
  requested_gene = c("FGF21", "Ccl1", "CCN1", "P2ry12"),
  candidates = list(
    c("FGF21", "Fgf21"),
    c("Ccl1", "CCL1", "CCl1"),
    c("CCN1", "Ccn1", "Cyr61", "CYR61"),
    c("P2ry12", "P2RY12", "P2Ry12")
  )
)

resolve_symbol <- function(candidates, feature_names) {

  ## Exact match first
  exact_idx <- match(candidates, feature_names, nomatch = 0L)
  exact_idx <- exact_idx[exact_idx > 0L]

  if (length(exact_idx) > 0L) {
    return(feature_names[exact_idx[1]])
  }

  ## Case-insensitive match second
  ci_idx <- match(
    tolower(candidates),
    tolower(feature_names),
    nomatch = 0L
  )
  ci_idx <- ci_idx[ci_idx > 0L]

  if (length(ci_idx) > 0L) {
    return(feature_names[ci_idx[1]])
  }

  NA_character_
}

feature_names <- rownames(counts_mg)

if (is.null(feature_names)) {
  stop("counts_mg does not have row names.")
}

gene_matching <- dplyr::mutate(
  gene_lookup,
  feature_id = vapply(
    candidates,
    resolve_symbol,
    FUN.VALUE = character(1),
    feature_names = feature_names
  ),
  feature_found = !is.na(feature_id),
  candidates_searched = vapply(
    candidates,
    paste,
    collapse = "; ",
    FUN.VALUE = character(1)
  )
)

gene_matching <- dplyr::select(
  gene_matching,
  requested_gene,
  feature_id,
  feature_found,
  candidates_searched
)

cat("\nSelected-gene matching results:\n")
print(gene_matching, n = Inf)

## =========================================================
## 2) Prepare sample metadata and library sizes
## =========================================================
sample_information <- as.data.frame(meta_mg)

## Recover sample names from row names if needed
if (!("sample" %in% colnames(sample_information))) {
  sample_information$sample <- rownames(sample_information)
}

if (!("group" %in% colnames(sample_information))) {
  stop("meta_mg must contain a column named 'group'.")
}

sample_information$sample <- as.character(sample_information$sample)
sample_information$group <- factor(
  as.character(sample_information$group),
  levels = groups_keep
)

## Keep one metadata row per pseudobulk sample
sample_information <- dplyr::distinct(
  sample_information,
  sample,
  .keep_all = TRUE
)

## Confirm every count-matrix column has metadata
missing_metadata <- setdiff(
  colnames(counts_mg),
  sample_information$sample
)

if (length(missing_metadata) > 0L) {
  stop(
    "Metadata are missing for these count-matrix columns: ",
    paste(missing_metadata, collapse = ", ")
  )
}

## Reorder metadata to match the count matrix
sample_information <- sample_information[
  match(colnames(counts_mg), sample_information$sample),
  ,
  drop = FALSE
]

## Calculate total pan-microglia pseudobulk library size per sample
library_sizes <- as.numeric(Matrix::colSums(counts_mg))
names(library_sizes) <- colnames(counts_mg)

sample_information$library_size <- unname(
  library_sizes[sample_information$sample]
)

## Put the most useful columns first
preferred_columns <- c("sample", "group", "library_size")
remaining_columns <- setdiff(
  colnames(sample_information),
  preferred_columns
)

sample_information <- sample_information[
  ,
  c(preferred_columns, remaining_columns),
  drop = FALSE
]

cat("\nSamples included in the export:\n")
print(
  sample_information[, c("sample", "group", "library_size")],
  row.names = FALSE
)

## =========================================================
## 3) Extract raw sample-level counts
## =========================================================
raw_expression_list <- lapply(
  seq_len(nrow(gene_matching)),
  function(i) {

    requested <- gene_matching$requested_gene[i]
    feature <- gene_matching$feature_id[i]

    if (is.na(feature)) {

      ## Keep the requested gene in the output, but mark values NA
      tibble::tibble(
        requested_gene = requested,
        feature_id = NA_character_,
        sample = colnames(counts_mg),
        raw_count = NA_real_
      )

    } else {

      tibble::tibble(
        requested_gene = requested,
        feature_id = feature,
        sample = colnames(counts_mg),
        raw_count = as.numeric(
          counts_mg[feature, , drop = TRUE]
        )
      )
    }
  }
)

raw_expression_long <- dplyr::bind_rows(raw_expression_list)

raw_expression_long <- dplyr::left_join(
  raw_expression_long,
  sample_information[, c("sample", "group", "library_size"), drop = FALSE],
  by = "sample"
)

raw_expression_long <- dplyr::mutate(
  raw_expression_long,
  requested_gene = factor(
    requested_gene,
    levels = gene_lookup$requested_gene
  ),
  group = factor(
    as.character(group),
    levels = groups_keep
  ),
  counts_per_million = ifelse(
    !is.na(raw_count) &
      !is.na(library_size) &
      library_size > 0,
    raw_count / library_size * 1e6,
    NA_real_
  )
)

raw_expression_long <- dplyr::arrange(
  raw_expression_long,
  requested_gene,
  group,
  sample
)

## Convert requested_gene back to text for clean CSV output
raw_expression_long$requested_gene <- as.character(
  raw_expression_long$requested_gene
)

## =========================================================
## 4) Write long-format sample-level CSV
## =========================================================
long_file <- file.path(
  outdir,
  "pan_microglia_FGF21_Ccl1_CCN1_P2ry12_raw_expression_by_sample.csv"
)

readr::write_csv(
  raw_expression_long,
  long_file,
  na = "NA"
)
  
## =========================================================
## 5) Write wide-format sample-level CSV
## =========================================================
raw_expression_wide <- dplyr::select(
  raw_expression_long,
  sample,
  group,
  requested_gene,
  raw_count
)

raw_expression_wide <- tidyr::pivot_wider(
  raw_expression_wide,
  names_from = requested_gene,
  values_from = raw_count,
  names_glue = "raw_{requested_gene}"
)

raw_expression_wide <- dplyr::mutate(
  raw_expression_wide,
  group = factor(
    as.character(group),
    levels = groups_keep
  )
)

raw_expression_wide <- dplyr::arrange(
  raw_expression_wide,
  group,
  sample
)

wide_file <- file.path(
  outdir,
  "pan_microglia_FGF21_Ccl1_CCN1_P2ry12_raw_expression_wide.csv"
)

readr::write_csv(
  raw_expression_wide,
  wide_file,
  na = "NA"
)
  
## =========================================================
## 6) Create group-level descriptive summary
## =========================================================
group_summary <- dplyr::group_by(
  raw_expression_long,
  requested_gene,
  feature_id,
  group
)

group_summary <- dplyr::summarise(
  group_summary,
  n_pseudobulk_samples = dplyr::n(),
  n_nonzero_samples = if (all(is.na(raw_count))) {
    NA_integer_
  } else {
    sum(raw_count > 0, na.rm = TRUE)
  },
  total_raw_count = if (all(is.na(raw_count))) {
    NA_real_
  } else {
    sum(raw_count, na.rm = TRUE)
  },
  mean_raw_count = if (all(is.na(raw_count))) {
    NA_real_
  } else {
    mean(raw_count, na.rm = TRUE)
  },
  median_raw_count = if (all(is.na(raw_count))) {
    NA_real_
  } else {
    stats::median(raw_count, na.rm = TRUE)
  },
  min_raw_count = if (all(is.na(raw_count))) {
    NA_real_
  } else {
    min(raw_count, na.rm = TRUE)
  },
  max_raw_count = if (all(is.na(raw_count))) {
    NA_real_
  } else {
    max(raw_count, na.rm = TRUE)
  },
  mean_CPM = if (all(is.na(counts_per_million))) {
    NA_real_
  } else {
    mean(counts_per_million, na.rm = TRUE)
  },
  median_CPM = if (all(is.na(counts_per_million))) {
    NA_real_
  } else {
    stats::median(counts_per_million, na.rm = TRUE)
  },
  .groups = "drop"
)

group_summary <- dplyr::mutate(
  group_summary,
  requested_gene = factor(
    requested_gene,
    levels = gene_lookup$requested_gene
  ),
  group = factor(
    as.character(group),
    levels = groups_keep
  )
)

group_summary <- dplyr::arrange(
  group_summary,
  requested_gene,
  group
)

group_summary$requested_gene <- as.character(
  group_summary$requested_gene
)

summary_file <- file.path(
  outdir,
  "pan_microglia_FGF21_Ccl1_CCN1_P2ry12_group_summary.csv"
)

readr::write_csv(
  group_summary,
  summary_file,
  na = "NA"
)
  
## =========================================================
## 7) Write gene-matching audit CSV
## =========================================================
matching_file <- file.path(
  outdir,
  "pan_microglia_FGF21_Ccl1_CCN1_P2ry12_gene_matching.csv"
)

readr::write_csv(
  gene_matching,
  matching_file,
  na = "NA"
)
  
## =========================================================
## 8) Report results
## =========================================================
cat("\nCreated files:\n")
cat("1. Sample-level long table: ", long_file, "\n", sep = "")
cat("2. Sample-level wide table: ", wide_file, "\n", sep = "")
cat("3. Group summary:           ", summary_file, "\n", sep = "")
cat("4. Gene matching audit:     ", matching_file, "\n", sep = "")

cat("\nPreview of sample-level raw values:\n")
print(raw_expression_long, n = Inf)

cat("\nPreview of group-level summary:\n")
print(group_summary, n = Inf)

not_found <- gene_matching$requested_gene[
  !gene_matching$feature_found
]

if (length(not_found) > 0L) {
  warning(
    "The following requested genes were not found and contain NA values: ",
    paste(not_found, collapse = ", ")
  )
}

})
gc()
if (!file.exists(lock)) stop("16F did not create a lock.")
lock_md5 <- tools::md5sum(lock)
if (!is.null(prior_lock)) stopifnot(identical(prior_lock, lock_md5))
cat("Starting 16G: microglial UMAPs and locked DEG exports\n")
local({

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
  "16G_microglia_affected_vs_WT_v2"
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
  "16F_microglia_Tammy_gene_panel_LOCKED_v2",
  "LOCKED_pan_microglia_pairwise_DESeq2_v2.rds"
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

stopifnot(identical(locked_bundle$analysis_version, "v2"))
stopifnot(identical(locked_bundle$input_signature$object_md5,
  unname(tools::md5sum(file.path(objects_dir,
    "pseudobulk_counts_primary_EIF_with_meta.qs")))))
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
    !is.na(pvalue),
    !is.na(padj)
  ) %>%
  mutate(
    minus_log10_padj = ifelse(
      !is.na(padj) & padj >= 0,
      -log10(pmax(padj, .Machine$double.xmin)),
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
  tibble::as_tibble(deg_up) %>%
    dplyr::select(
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
  tibble::as_tibble(deg_down) %>%
    dplyr::select(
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


})
gc()
stopifnot(identical(lock_md5, tools::md5sum(lock)))
cat("Starting 16H: all-cell-type UMAPs\n")
local({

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
  "16H_all_celltypes_affected_vs_WT_UMAP_v2"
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

})
gc()
stopifnot(identical(lock_md5, tools::md5sum(lock)))
stopifnot(identical(input_md5, tools::md5sum(inputs)))
if (!is.null(old_md5)) stopifnot(identical(old_md5, tools::md5sum(old_lock)))
audit_dir <- file.path(root, "16I_microglia_reanalysis_v2")
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
files <- unlist(lapply(folders, list.files, recursive = TRUE, full.names = TRUE))
info <- file.info(files)
audit <- data.frame(file = files, bytes = info$size, modified = info$mtime,
  updated_this_run = !is.na(info$mtime) & info$mtime >= run_start)
audit$status <- ifelse(audit$file == lock & !is.null(prior_lock), "PRESERVED_LOCK",
  ifelse(is.na(audit$bytes) | audit$bytes == 0, "MISSING_OR_EMPTY",
    ifelse(audit$updated_this_run, "UPDATED", "NOT_UPDATED")))
write.csv(audit, file.path(audit_dir, "Output_file_audit.csv"), row.names = FALSE)
print(table(audit$status))
bundle <- readRDS(lock)
r <- bundle$all_gene_results
summary <- do.call(rbind, lapply(split(r, r$contrast), function(x) {
 sig <- !is.na(x$padj) & x$padj <= 0.05
 data.frame(contrast = x$contrast[1], tested = sum(!is.na(x$pvalue)),
 significant = sum(sig), up = sum(sig & x$log2FoldChange > 0, na.rm = TRUE),
 down = sum(sig & x$log2FoldChange < 0, na.rm = TRUE))
}))
write.csv(summary, file.path(audit_dir, "MASTER_LOCKED_DEG_summary_v2.csv"), row.names = FALSE)
print(summary)
write.csv(data.frame(file = c(inputs, lock), md5 = unname(c(input_md5, lock_md5))),
 file.path(audit_dir, "Input_and_lock_checksums.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(audit_dir, "sessionInfo.txt"))
expected <- c(file.path(folders[1], paste0("Heatmap_Targeted_Gene_Expression_Changes_in_Microglia_", rep(c("affected_vs_WT", "After_Treatment", "all"), each=2), rep(c(".pdf", ".png"), 3))),
 file.path(folders[2], "Microglia_ALL_GENES_affected_vs_WT_DESeq2.csv"),
 file.path(folders[3], c("UMAP_ALL_celltypes_affected_plus_WT.png", "UMAP_ALL_celltypes_annotated_legend.png", "UMAP_ALL_celltypes_colored_by_group.png")))
e <- file.info(expected)
failed <- expected[is.na(e$size) | e$size == 0 | is.na(e$mtime) | e$mtime < run_start]
if (length(failed)) stop("Expected outputs missing, empty or stale: ", paste(failed, collapse = "; "))
cat("\nALL SECTIONS COMPLETED. Locked v2 statistics verified.\nAudit: ", audit_dir, "\n", sep="")
})()
