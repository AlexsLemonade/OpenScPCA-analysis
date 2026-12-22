#!/usr/bin/env Rscript
#
# Create a harmonized, aggregated OsteoCAR reference for SingleR
#
# This script takes the primary and metastasis OsteoCAR references (SCE objects)
# and creates a single harmonized reference with one level of annotation:
# - Tumor and Mesenchymal labels come from Ann_Level1
# - All other (normal) cell type labels come from Ann_Level2
# Labels are harmonized across both references, so e.g. tumor cells in the
# primary and metastasis references receive the same label.
#
# --aggregation sets how cells are grouped for SingleR::aggregateReference():
# - "sample" (default): by cell type label and sample, so each label gets
#   profiles from each sample; the sample is kept in the `sample_id` column
# - "label": by cell type label only
# - "subtype": Tumor and Mesenchymal cells by their Ann_Level2 subtype, all
#   other cells by their label
# In all cases, `label` in the output holds the cell type label, and the
# aggregation group of each profile is kept in the `aggr_group` column.
#
# sets limit to 48 GB, needed for reading in the large SCE files
mem.maxVSize(48000)

library(optparse)

option_list <- list(
  make_option(
    opt_str = c("--prim_sce_file"),
    type = "character",
    help = "Path to RDS file with the SCE version of the primary OsteoCAR reference"
  ),
  make_option(
    opt_str = c("--mets_sce_file"),
    type = "character",
    help = "Path to RDS file with the SCE version of the metastasis OsteoCAR reference"
  ),
  make_option(
    opt_str = c("--output_ref_file"),
    type = "character",
    help = "Path to output RDS file to hold the harmonized, aggregated reference"
  ),
  make_option(
    opt_str = c("--ntop"),
    type = "integer",
    default = 2000,
    help = "Number of top genes to use for PCA in SingleR::aggregateReference()"
  ),
  make_option(
    opt_str = c("--threads"),
    type = "integer",
    default = 4,
    help = "Number of threads to use"
  ),
  make_option(
    opt_str = c("--seed"),
    type = "integer",
    default = 2025,
    help = "Random seed, used for the clustering in SingleR::aggregateReference()"
  ),
  make_option(
    opt_str = c("--aggregation"),
    type = "character",
    default = "sample",
    help = "How to group cells for SingleR::aggregateReference(): 'sample' (by label and sample), 'label', or 'subtype' (Tumor and Mesenchymal by Ann_Level2 subtype). Default: %default"
  ),
  make_option(
    opt_str = c("--sample_col"),
    type = "character",
    default = "sample_name",
    help = "Column in the reference colData with the sample IDs, used with --aggregation sample"
  )
)

# Parse options and check arguments
opts <- parse_args(OptionParser(option_list = option_list))

stopifnot(
  "prim_sce_file does not exist" = !is.null(opts$prim_sce_file) && file.exists(opts$prim_sce_file),
  "mets_sce_file does not exist" = !is.null(opts$mets_sce_file) && file.exists(opts$mets_sce_file),
  "output_ref_file is required" = !is.null(opts$output_ref_file),
  "aggregation must be one of 'sample', 'label', or 'subtype'" =
    opts$aggregation %in% c("sample", "label", "subtype")
)

# load the bigger libraries after passing checks
suppressPackageStartupMessages({
  library(SingleCellExperiment)
})

set.seed(opts$seed)

if (opts$threads > 1) {
  bp_param <- BiocParallel::MulticoreParam(opts$threads)
} else {
  bp_param <- BiocParallel::SerialParam()
}

# Ann_Level1 labels to use directly; all other cells use their Ann_Level2 label
level1_labels <- c("Tumor", "Mesenchymal")
# Separator used in the aggregation groups; must not be found in any label or sample ID
group_sep <- "|"


# Helper functions -------------------------------------------------------------

# Read in an SCE reference, keep only what is needed, and add `combined_label`
# and the aggregation group `aggr_group`
prepare_ref <- function(sce_file, level1_labels, aggregation, sample_col, group_sep = "|") {
  sce <- readr::read_rds(sce_file)

  required_cols <- c("Ann_Level1", "Ann_Level2")
  if (aggregation == "sample") {
    required_cols <- c(required_cols, sample_col)
  }
  stopifnot(
    "logcounts assay is missing from the reference" = "logcounts" %in% assayNames(sce),
    "Ann_Level1, Ann_Level2 (and sample_col with --aggregation sample) must be present in colData" =
      all(required_cols %in% colnames(colData(sce)))
  )

  # only logcounts are needed for aggregation, so drop other assays to save memory
  assays(sce) <- assays(sce)["logcounts"]

  ann_level1 <- as.character(sce$Ann_Level1)
  ann_level2 <- as.character(sce$Ann_Level2)
  is_level1 <- ann_level1 %in% level1_labels
  sample_ids <- if (aggregation == "sample") as.character(sce[[sample_col]])

  stopifnot(
    "group_sep is found in some labels or sample IDs" =
      !any(grepl(group_sep, c(ann_level1, ann_level2, sample_ids), fixed = TRUE))
  )

  sce$combined_label <- ifelse(
    is_level1, ann_level1, ann_level2
  )
  # Aggregation groups start with the cell type label, so it can be recovered after
  # aggregation: "<label>|<sample>" for samples, and "Tumor|<subtype>" for subtypes
  # (Tumor and Mesenchymal cells without a subtype keep their Ann_Level1 label)
  sce$aggr_group <- switch(aggregation,
    sample = paste(sce$combined_label, sample_ids, sep = group_sep),
    label = sce$combined_label,
    subtype = ifelse(
      is_level1 & !is.na(ann_level2),
      paste(ann_level1, ann_level2, sep = group_sep),
      sce$combined_label
    )
  )

  # remove any cells without a label (or without a sample ID when aggregating by sample)
  keep_cells <- !is.na(sce$combined_label)
  if (aggregation == "sample") {
    keep_cells <- keep_cells & !is.na(sample_ids)
  }
  sce[, keep_cells]
}

# Read and prepare references --------------------------------------------------

prim_sce <- prepare_ref(
  opts$prim_sce_file, level1_labels, opts$aggregation, opts$sample_col, group_sep
)
mets_sce <- prepare_ref(
  opts$mets_sce_file, level1_labels, opts$aggregation, opts$sample_col, group_sep
)

# Report any labels found in only one reference.
# These may be real biological differences, but they could also be naming
# inconsistencies that need to be fixed so labels match across references.
prim_labels <- unique(prim_sce$combined_label)
mets_labels <- unique(mets_sce$combined_label)
prim_only <- setdiff(prim_labels, mets_labels)
mets_only <- setdiff(mets_labels, prim_labels)

if (length(prim_only) > 0) {
  message("Labels only in the primary reference: ", paste(prim_only, collapse = ", "))
}
if (length(mets_only) > 0) {
  message("Labels only in the metastasis reference: ", paste(mets_only, collapse = ", "))
}


# Subset to shared genes -------------------------------------------------------

shared_genes <- intersect(rownames(prim_sce), rownames(mets_sce))
message("Number of shared genes: ", length(shared_genes))

prim_sce <- prim_sce[shared_genes, ]
mets_sce <- mets_sce[shared_genes, ]
gc()


# Aggregate each reference separately ------------------------------------------

sce_list <- list(
  "prim" = prim_sce,
  "mets" = mets_sce
)
rm(prim_sce, mets_sce)

aggr_refs <- sce_list |>
  purrr::map(\(sce) {
    SingleR::aggregateReference(
      ref = sce,
      labels = sce$aggr_group,
      ntop = opts$ntop,
      BPPARAM = bp_param
    )
  })
rm(sce_list)
gc()


# Combine the aggregated references --------------------------------------------

stopifnot(
  "Gene order differs between aggregated references" =
    identical(rownames(aggr_refs$prim), rownames(aggr_refs$mets))
)

harmonized_ref <- cbind(aggr_refs$prim, aggr_refs$mets)

# aggregateReference() stores the aggregation group in `label`, so we keep it in
# `aggr_group` and set `label` to the part before group_sep (the cell type label)
harmonized_ref$aggr_group <- harmonized_ref$label
harmonized_ref$label <- stringr::word(
  harmonized_ref$aggr_group,
  start = 1,
  sep = stringr::fixed(group_sep)
)
# with sample aggregation, keep the sample of each profile (the part after group_sep)
if (opts$aggregation == "sample") {
  harmonized_ref$sample_id <- stringr::word(
    harmonized_ref$aggr_group,
    start = 2,
    sep = stringr::fixed(group_sep)
  )
}

message(
  "Number of aggregated profiles per label: ",
  paste(names(table(harmonized_ref$label)), table(harmonized_ref$label), sep = " = ", collapse = ", ")
)

# Export the aggregated reference; use `harmonized_ref$label` as labels in SingleR
readr::write_rds(
  harmonized_ref,
  opts$output_ref_file,
  compress = "gz"
)
