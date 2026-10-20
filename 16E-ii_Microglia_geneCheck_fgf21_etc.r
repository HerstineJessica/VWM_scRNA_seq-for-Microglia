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
    function(x) exists(x, envir = .GlobalEnv, inherits = TRUE),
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