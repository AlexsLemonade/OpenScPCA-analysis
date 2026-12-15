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
# sets limit to 48 GB, needed for reading in the large SCE files
#
# With --aggregate_subtypes, Tumor and Mesenchymal cells are aggregated by their
# Ann_Level2 subtype, so each subtype gets its own profiles, and the labels are
# changed back to Ann_Level1 afterwards. The aggregation group of each profile is
# kept in the `aggr_group` column of the output.
#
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
    opt_str = c("--aggregate_subtypes"),
    action = "store_true",
    default = FALSE,
    help = "Aggregate Tumor and Mesenchymal cells by their Ann_Level2 subtype, then change the labels back to Ann_Level1"
  )
)

# Parse options and check arguments
opts <- parse_args(OptionParser(option_list = option_list))

stopifnot(
  "prim_sce_file does not exist" = !is.null(opts$prim_sce_file) && file.exists(opts$prim_sce_file),
  "mets_sce_file does not exist" = !is.null(opts$mets_sce_file) && file.exists(opts$mets_sce_file),
  "output_ref_file is required" = !is.null(opts$output_ref_file)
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
# Separator between the Ann_Level1 label and its subtype in the aggregation groups
group_sep <- "|"


# Helper functions -------------------------------------------------------------

# Read in an SCE reference, keep only what is needed, add `combined_label`
# and `aggr_group` for aggregation groups if `aggregate_subtypes` is TRUE
prepare_ref <- function(sce_file, level1_labels, aggregate_subtypes = FALSE, group_sep = "|") {
  sce <- readr::read_rds(sce_file)

  stopifnot(
    "logcounts assay is missing from the reference" = "logcounts" %in% assayNames(sce),
    "Ann_Level1 and Ann_Level2 must be present in colData" =
      all(c("Ann_Level1", "Ann_Level2") %in% colnames(colData(sce)))
  )

  # only logcounts are needed for aggregation, so drop other assays to save memory
  assays(sce) <- assays(sce)["logcounts"]

  ann_level1 <- as.character(sce$Ann_Level1)
  ann_level2 <- as.character(sce$Ann_Level2)
  is_level1 <- ann_level1 %in% level1_labels

    stopifnot(
    "group_sep is found in some Ann_Level1 or Ann_Level2 labels" =
      !any(grepl(group_sep, c(ann_level1, ann_level2), fixed = TRUE))
  )

  sce$combined_label <- ifelse(
    is_level1, ann_level1, ann_level2
  )
  # With subtypes, Tumor and Mesenchymal cells are grouped as e.g. "Tumor|<subtype>";
  # cells without a subtype keep their Ann_Level1 label
  if (aggregate_subtypes) {
    sce$aggr_group <- ifelse(
      is_level1 & !is.na(ann_level2),
      paste(ann_level1, ann_level2, sep = group_sep),
      sce$combined_label
    )
  } else {
    sce$aggr_group <- sce$combined_label
  }

  # remove any cells without a label if any
  sce[, !is.na(sce$combined_label)]
}


# Read and prepare references --------------------------------------------------

prim_sce <- prepare_ref(opts$prim_sce_file, level1_labels, opts$aggregate_subtypes, group_sep)
mets_sce <- prepare_ref(opts$mets_sce_file, level1_labels, opts$aggregate_subtypes, group_sep)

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
# `aggr_group` and set `label` to the part before group_sep (the Ann_Level1 label
# for subtypes, or the unchanged label otherwise)
harmonized_ref$aggr_group <- harmonized_ref$label
harmonized_ref$label <- stringr::str_split_fixed(
  harmonized_ref$aggr_group,
  stringr::fixed(group_sep),
  n = 2
)[, 1]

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
