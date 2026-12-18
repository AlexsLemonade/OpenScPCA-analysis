# Utility functions shared by the notebooks that evaluate the trained SingleR model:
#   05-evaluate-singler-osteocar-samples.Rmd
#   06-evaluate-singler-independent-samples.Rmd
#
# The plotting functions expect ggplot2 to be loaded, and plot_jaccard_paired()
# expects plot_jaccard_heatmap() from exploratory-utils.Rmd to be loaded.

# Fixed colors for each label, so the same cell type has the same color in every
# plot, sample and version. The colors were chosen to be easy to tell apart, including
# for the pairs of labels we compare most often (Tumor and Mesenchymal, Tumor and TAMs,
# TAMs and Alv_Macrophages, T_cells and NK_cells) under common types of color blindness.
label_colors <- c(
  Tumor = "#2F7AB8",
  Mesenchymal = "#BC73A9",
  TAMs = "#5CBBB4",
  T_cells = "#FB354A",
  DC = "#F0C90F",
  Alv_Macrophages = "#FA8A00",
  Epithelial_cells = "#FF9CA7",
  NK_cells = "#73D664",
  Mast = "#A67355",
  Endothelial_cells = "#3EA538",
  Monocytes = "#79706E",
  B_cells = "#8FCDF4",
  Unknown = "#D7D7D7"
)

# Names of the two versions of the labels, in the order they are shown in plots and tables
version_levels <- c("With fine-tuning", "Without fine-tuning")


# Annotate one sample with the trained SingleR model, with and without fine-tuning.
# Reads one processed SCE, converts gene IDs to symbols the same way as the training script,
# and returns only what we need downstream, so we don't keep all SCEs in memory.
annotate_sample <- function(rds_file, model, markers, bp_param) {
  sce <- readr::read_rds(rds_file) |>
    rOpenScPCA::sce_to_symbols(reference = "10x2020")

  # Expression of the curated marker genes, one row per cell
  present_markers <- intersect(unique(markers$gene_symbol), rownames(sce))
  marker_expr <- SingleCellExperiment::logcounts(sce)[present_markers, , drop = FALSE] |>
    as.matrix() |>
    t() |>
    as.data.frame() |>
    tibble::rownames_to_column("barcode")

  # Fraction of the model's genes present in this sample.
  # This is expected to be 1, since the model was trained on the ScPCA gene list;
  # a lower value means the symbol conversion does not match the training script.
  gene_overlap <- mean(model$markers$unique %in% rownames(sce))

  # Default SingleR behavior, with fine-tuning
  res <- SingleR::classifySingleR(sce, model, fine.tune = TRUE, BPPARAM = bp_param)
  res$pruned.labels[is.na(res$pruned.labels)] <- "Unknown"

  # Without fine-tuning
  res_no_tune <- SingleR::classifySingleR(sce, model, fine.tune = FALSE, BPPARAM = bp_param)
  res_no_tune$pruned.labels[is.na(res_no_tune$pruned.labels)] <- "Unknown"

  cells <- tibble::tibble(
    barcode = colnames(sce),
    singler_label = res$labels,
    pruned_label = res$pruned.labels,
    delta_next = res$delta.next,
    singler_label_no_tune = res_no_tune$labels,
    pruned_label_no_tune = res_no_tune$pruned.labels,
    delta_next_no_tune = res_no_tune$delta.next
  )

  # Add UMAP coordinates, if available
  if ("UMAP" %in% SingleCellExperiment::reducedDimNames(sce)) {
    umap <- SingleCellExperiment::reducedDim(sce, "UMAP")
    cells$UMAP1 <- umap[, 1]
    cells$UMAP2 <- umap[, 2]
  }

  # Existing ScPCA annotations, for comparison.
  # bind_cols() accepts a data frame, so no conversion to a tibble is needed.
  scpca_cols <- intersect(
    c("singler_celltype_annotation", "cellassign_celltype_annotation", "consensus_celltype_annotation"),
    colnames(SummarizedExperiment::colData(sce))
  )
  cells <- dplyr::bind_cols(
    cells,
    as.data.frame(SummarizedExperiment::colData(sce)[, scpca_cols, drop = FALSE])
  )

  list(
    results = res,
    results_no_tune = res_no_tune,
    cells = cells,
    marker_expr = marker_expr,
    gene_overlap = gene_overlap
  )
}


# Combine the per-cell results of all samples into one table (one row per cell),
# with the sample information from test_samples
combine_cells <- function(annotations, test_samples) {
  annotations |>
    purrr::imap(\(x, sample_label) dplyr::mutate(x$cells, sample_label = sample_label)) |>
    dplyr::bind_rows() |>
    dplyr::left_join(
      test_samples |>
        dplyr::select(dplyr::any_of(c(
          "sample_label", "scpca_project_id", "scpca_sample_id", "sample_group",
          "expect_lung_cells", "in_osteocar", "submitter_id"
        ))),
      by = "sample_label"
    )
}


# Stack the labels with and without fine-tuning into one table (two rows per cell),
# with a `version` column, so every summary and plot can show both versions side by side
pair_versions <- function(cells) {
  with_tune <- cells |>
    dplyr::mutate(version = version_levels[1])

  without_tune <- cells |>
    dplyr::mutate(
      version = version_levels[2],
      singler_label = singler_label_no_tune,
      pruned_label = pruned_label_no_tune,
      delta_next = delta_next_no_tune
    )

  dplyr::bind_rows(with_tune, without_tune) |>
    dplyr::select(-dplyr::ends_with("_no_tune")) |>
    dplyr::mutate(version = factor(version, levels = version_levels))
}


# Number of cells per sample that change label between the two versions
count_label_changes <- function(cells) {
  cells |>
    dplyr::count(
      sample_label,
      with_fine_tuning = pruned_label,
      without_fine_tuning = pruned_label_no_tune
    ) |>
    dplyr::filter(with_fine_tuning != without_fine_tuning) |>
    dplyr::arrange(sample_label, dplyr::desc(n))
}


# Technical checks per sample and version
summarize_technical <- function(cells_long, annotations) {
  cells_long |>
    dplyr::group_by(sample_label, version) |>
    dplyr::summarize(
      n_cells = dplyr::n(),
      pct_unknown = round(100 * mean(pruned_label == "Unknown"), 1),
      median_delta_next = round(median(delta_next), 3),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      gene_overlap = round(purrr::map_dbl(annotations[sample_label], "gene_overlap"), 3)
    )
}


# Proportion of each label per sample, one panel per version
plot_composition <- function(cells_long) {
  ggplot(cells_long) +
    aes(y = sample_label, fill = pruned_label) +
    geom_bar(position = "fill", color = "grey20", linewidth = 0.1) +
    scale_fill_manual(values = label_colors) +
    facet_wrap(vars(version)) +
    labs(x = "proportion of cells", y = NULL, fill = "SingleR label")
}


# Count lung-specific cells per sample and version, and compare with what we expect
# Count lung-specific cells per sample and version, and compare with what we expect
summarize_lung <- function(cells_long, lung_labels, max_pct) {
  cells_long |>
    dplyr::summarize(
      n_cells = dplyr::n(),
      n_lung_raw = sum(singler_label %in% lung_labels),
      n_lung_pruned = sum(pruned_label %in% lung_labels),
      pct_lung_pruned = round(100 * n_lung_pruned / n_cells, 2),
      .by = c(sample_label, expect_lung_cells, version)
    ) |>
    dplyr::mutate(
      meets_expectation = dplyr::if_else(
        expect_lung_cells,
        n_lung_pruned > 0,
        pct_lung_pruned <= max_pct
      )
    ) |>
    dplyr::arrange(sample_label, version)
}


# Percent of cells with each lung-specific label per sample, one panel per version
plot_lung_counts <- function(cells_long, lung_labels, max_pct) {
  lung_pct <- cells_long |>
    dplyr::mutate(n_cells = dplyr::n(), .by = c(version, sample_label)) |>
    dplyr::filter(pruned_label %in% lung_labels) |>
    dplyr::count(version, sample_label, pruned_label, n_cells) |>
    dplyr::mutate(pct = 100 * n / n_cells)

  if (nrow(lung_pct) == 0) {
    message("No lung-specific labels were assigned in these samples.")
    return(invisible(NULL))
  }

  ggplot(lung_pct) +
    aes(x = pct, y = sample_label, fill = pruned_label) +
    geom_col(color = "grey20") +
    geom_vline(xintercept = max_pct, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values = label_colors) +
    facet_wrap(vars(version)) +
    labs(x = "% of cells in sample", y = NULL, fill = "lung-specific label")
}


# delta.next of lung-specific calls, one panel per version; low values suggest borderline calls
plot_lung_confidence <- function(cells_long, lung_labels) {
  lung_cells <- dplyr::filter(cells_long, singler_label %in% lung_labels)
  if (nrow(lung_cells) == 0) {
    message("No lung-specific labels were assigned in these samples.")
    return(invisible(NULL))
  }
  ggplot(lung_cells) +
    aes(x = delta_next, y = singler_label, fill = sample_label) +
    geom_boxplot(outlier.size = 0.5) +
    facet_wrap(vars(version)) +
    labs(x = "delta.next", y = NULL, fill = NULL)
}


# Histograms of delta.next for each label with versions side to side.
# Note that delta.next is not on the same scale with and without fine-tuning.
# Each label for each version has its own y-axis,
# while the x-axis is shared so labels can be compared across versions.
plot_delta_next <- function(cells_long, sample_labels, binwidth = 0.01) {
  for (label in sample_labels) {
    sample_df <- cells_long |>
      dplyr::filter(sample_label == label)

    # number of cells per cell type in each version, shown in each panel
    counts_df <- sample_df |>
      dplyr::count(pruned_label, version, name = "n_cells")

    p <- ggplot(sample_df) +
      aes(x = delta_next, fill = pruned_label) +
      geom_histogram(binwidth = binwidth, boundary = 0) +
      geom_text(
        data = counts_df,
        aes(x = Inf, y = Inf, label = paste0("n = ", n_cells)),
        hjust = 1.1,
        vjust = 1.5,
        size = 3,
        inherit.aes = FALSE
      ) +
      scale_fill_manual(values = label_colors, guide = "none") +
      facet_grid(
        rows = vars(pruned_label),
        cols = vars(version),
        scales = "free_y",
        # Split cell names by underscores and replace with line breaks for better readability
         labeller = labeller(pruned_label = \(x) stringr::str_replace_all(x, "_", "\n"))
      ) +
      labs(
        title = label,
        x = "delta.next",
        y = "number of cells"
      )
    theme(strip.text.y = element_text(angle = 0, hjust = 0))
    print(p)
  }
}


# One SingleR score heatmap per sample, with two label bars on top:
# `Labels` (with fine-tuning) and `No_fine_tune` (without fine-tuning).
# The scores are the first-pass scores, which are the same in both versions.
plot_score_heatmaps_paired <- function(annotations, sample_labels) {
  for (sample_label in sample_labels) {
    res <- annotations[[sample_label]]$results
    res_no_tune <- annotations[[sample_label]]$results_no_tune

    label_annotation <- data.frame(
      `Fine tuned` = res$labels,
      `Not fine tuned` = res_no_tune$labels,
      row.names = rownames(res),
      check.names = FALSE
    )

    # colors for every cell type found in either version, so both legends list the same cell types
    present_labels <- union(res$labels, res_no_tune$labels)
    sample_colors <- label_colors[names(label_colors) %in% present_labels]

    # build the heatmap without annotation legends, and without drawing it yet
    heatmap<-SingleR::plotScoreHeatmap(
      res,
      show.labels = FALSE,
      annotation_col = label_annotation,
      annotation_colors = list(
        `Fine tuned` = sample_colors,
        `Not fine tuned` = sample_colors
        ),
      annotation_legend = FALSE,
      main = sample_label,
      silent = TRUE
    )

    # Create one legend for the cell types, shared by both annotation rows
    shared_legend <- grid::legendGrob(
      labels = names(sample_colors),
      # Square figure for the labels
      pch = 22,
      # Space between lines
      vgap = grid::unit(0.3, "lines"),
      gp = grid::gpar(fill = sample_colors, col = sample_colors)
    )
    legend_width <- grid::grobWidth(shared_legend) + grid::unit(5, "mm")

    grid::grid.newpage()

    # heatmap on the left, leaving room for the legend
    grid::pushViewport(grid::viewport(
      x = 0,
      width = grid::unit(1, "npc") - legend_width,
      just = "left"
    ))
    grid::grid.draw(heatmap$gtable)
    grid::popViewport()

    # legend in the space on the right
    grid::pushViewport(grid::viewport(
      x = grid::unit(1, "npc") - legend_width,
      width = legend_width,
      just = "left"
    ))
    grid::grid.draw(shared_legend)
    grid::popViewport()
  }
}


# Dot plot of marker gene expression per label, one plot per sample,
# with one row of panels per version.
# Labels with fewer than min_cells cells are left out because their averages are noisy.
plot_markers_paired <- function(annotations, cells_long, markers, sample_labels, min_cells = 1) {
  label_counts <- cells_long |>
    dplyr::filter(sample_label %in% sample_labels) |>
    dplyr::count(sample_label, version, pruned_label, name = "n_cells")

  marker_df <- annotations[sample_labels] |>
    purrr::imap(\(x, sample_label) dplyr::mutate(x$marker_expr, sample_label = sample_label)) |>
    dplyr::bind_rows() |>
    tidyr::pivot_longer(
      -c(barcode, sample_label),
      names_to = "gene_symbol",
      values_to = "logcounts"
    ) |>
    # Markers missing from a sample are NA after binding the samples together
    dplyr::filter(!is.na(logcounts)) |>
    # Each cell has one label per version
    dplyr::inner_join(
      cells_long |> dplyr::select(sample_label, version, barcode, pruned_label),
      by = c("sample_label", "barcode"),
      relationship = "many-to-many"
    ) |>
    dplyr::group_by(sample_label, version, pruned_label, gene_symbol) |>
    dplyr::summarize(
      mean_expr = mean(logcounts),
      pct_expr = 100 * mean(logcounts > 0),
      .groups = "drop"
    ) |>
    dplyr::inner_join(label_counts, by = c("sample_label", "version", "pruned_label")) |>
    dplyr::filter(n_cells >= min_cells) |>
    dplyr::mutate(label_n = glue::glue("{pruned_label} (n = {n_cells})")) |>
    dplyr::inner_join(
      markers |> dplyr::distinct(gene_symbol, cell_type),
      by = "gene_symbol",
      relationship = "many-to-many"
    )

  for (label in sample_labels) {
    p <- ggplot(dplyr::filter(marker_df, sample_label == label)) +
      aes(x = gene_symbol, y = label_n, size = pct_expr, color = mean_expr) +
      geom_point() +
      scale_color_gradient(low = "#3B4CC0", high = "#B40426") +
      facet_grid(
        rows = vars(version),
        cols = vars(cell_type),
        scales = "free",
        space = "free"
      ) +
      labs(
        title = label,
        x = NULL, y = "SingleR label",
        size = "% expressing", color = "mean logcounts"
      ) +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.x = element_text(angle = 90, size = 7)
      )
    print(p)
  }
}


# Side-by-side UMAPs for each sample, one panel per column in color_cols.
# Columns with model or OsteoCAR labels use the fixed label_colors;
# other columns (such as the ScPCA consensus annotation) use default colors.
plot_umaps <- function(cells, color_cols) {
  if (!"UMAP1" %in% colnames(cells)) {
    message("No UMAP coordinates found.")
    return(invisible(NULL))
  }
  for (label in unique(cells$sample_label)) {
    sample_df <- dplyr::filter(cells, sample_label == label)
    color_cols |>
      purrr::map(\(color_col) {
        p <- ggplot(sample_df) +
          aes(x = UMAP1, y = UMAP2, color = .data[[color_col]]) +
          geom_point(size = 0.3, alpha = 0.6) +
          guides(color = guide_legend(override.aes = list(size = 2))) +
          labs(title = glue::glue("{label}: {color_col}"), color = NULL) +
          theme(legend.text = element_text(size = 8))
        # Use the fixed label colors if every value in the column has one
        column_values <- unique(stats::na.omit(sample_df[[color_col]]))
        if (all(column_values %in% names(label_colors))) {
          p <- p + scale_color_manual(values = label_colors, na.value = "grey85")
        }
        p
      }) |>
      patchwork::wrap_plots(nrow = 1) |>
      print()
  }
}


# ---- Functions for comparing with the OsteoCAR authors' labels ----

# Read the authors' per-cell labels from the OsteoCAR patient references.
# Only the cell metadata is kept; the expression data is removed right away to save memory.
# ground_truth_label uses the same label scheme as the reference:
# Ann_Level1 for Tumor and Mesenchymal, Ann_Level2 for everything else.
load_osteocar_labels <- function(ref_dir, ref_files = c("patient_prim_sce.rds", "patient_mets_sce.rds")) {
  ref_files |>
    purrr::map(\(ref_file) {
      ref <- readr::read_rds(file.path(ref_dir, ref_file))
      cell_metadata <- SummarizedExperiment::colData(ref) |>
        as.data.frame() |>
        tibble::rownames_to_column("cell_id")
      rm(ref)
      gc()
      cell_metadata
    }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      original_sample_id = stringr::str_remove(cell_id, "_[ACGT]+-1$"),
      barcode = stringr::str_extract(cell_id, "[ACGT]+(?=-1$)"),
      ground_truth_label = dplyr::case_when(
        Ann_Level1 %in% c("Tumor", "Mesenchymal") ~ Ann_Level1,
        .default = Ann_Level2
      )
    ) |>
    dplyr::select(original_sample_id, barcode, ground_truth_label)
}


# Add sample metadata, the OsteoCAR submitter ID and the processed SCE path
# to a table of selected samples, and check that every sample can be used.
# For samples not in OsteoCAR, leave sample_map_file and osteocar_samples as NULL.
prepare_test_samples <- function(selected_samples, data_dir, sample_map_file = NULL, osteocar_samples = NULL) {
  sample_metadata <- unique(selected_samples$scpca_project_id) |>
    purrr::map(\(project_id) {
      readr::read_tsv(
        file.path(data_dir, project_id, "single_cell_metadata.tsv"),
        col_types = readr::cols(.default = "c")
      )
    }) |>
    dplyr::bind_rows() |>
    # submitter_id is left out so the only copy comes from the mapping file
    dplyr::select(dplyr::any_of(c(
      "scpca_project_id", "scpca_sample_id", "scpca_library_id",
      "primary_or_metastasis", "tissue_location", "disease_timing"
    ))) |>
    dplyr::distinct()

  # Without a mapping file, no sample has an OsteoCAR submitter ID
  sample_map <- if (is.null(sample_map_file)) {
    tibble::tibble(scpca_sample_id = character(), submitter_id = character())
  } else {
    readr::read_tsv(sample_map_file, col_types = readr::cols(.default = "c")) |>
      dplyr::select(scpca_sample_id, submitter_id)
  }

  test_samples <- selected_samples |>
    dplyr::left_join(sample_metadata, by = c("scpca_project_id", "scpca_sample_id")) |>
    dplyr::left_join(sample_map, by = "scpca_sample_id") |>
    dplyr::mutate(
      in_osteocar = !is.na(submitter_id) & submitter_id %in% osteocar_samples,
      rds_file = file.path(
        data_dir, scpca_project_id, scpca_sample_id,
        glue::glue("{scpca_library_id}_processed.rds")
      ),
      sample_label = glue::glue("{scpca_sample_id} ({sample_group})")
    )

  stopifnot(
    "Some samples were not found in the metadata" = !any(is.na(test_samples$scpca_library_id)),
    "Each sample should have exactly one library" = !any(duplicated(test_samples$scpca_sample_id)),
    "Some processed SCE files are missing" = all(file.exists(test_samples$rds_file))
  )
  test_samples
}



# Agreement with the authors' labels for each cell type, sample and version:
#   pct_found: of the authors' cells of a type, the percent we gave the same label
#   pct_correct: of the cells we gave a label, the percent the authors gave the same label
#   jaccard: of the cells either we or the authors gave a label, the fraction both gave it
summarize_agreement_per_type <- function(gt_long) {
  found <- gt_long |>
    dplyr::mutate(cell_type = ground_truth_label) |>
    dplyr::summarize(
      n_authors = dplyr::n(),
      # Cells that we and the authors both gave this label
      n_both = sum(pruned_label == ground_truth_label),
      pct_found = round(100 * n_both / n_authors, 1),
      .by = c(sample_label, version, cell_type)
    )

  correct <- gt_long |>
    dplyr::mutate(cell_type = pruned_label) |>
    dplyr::summarize(
      n_called = dplyr::n(),
      pct_correct = round(100 * mean(pruned_label == ground_truth_label), 1),
      .by = c(sample_label, version, cell_type)
    )

  dplyr::full_join(found, correct, by = c("sample_label", "version", "cell_type")) |>
    dplyr::mutate(
      # Labels used by only one side have no overlap and NA counts on the other side
      n_both = dplyr::coalesce(n_both, 0L),
      jaccard = round(
        n_both / (dplyr::coalesce(n_authors, 0L) + dplyr::coalesce(n_called, 0L) - n_both),
        2
      )
    ) |>
    dplyr::arrange(sample_label, cell_type, version)
}


# Overall agreement per sample and version. overall_pct_agree is dominated by the most
# common cell type, so mean_pct_found weights each of the authors' cell types equally.
summarize_agreement_overall <- function(gt_long, agreement_per_type) {
  gt_long |>
    dplyr::summarize(
      n_matched_cells = dplyr::n(),
      overall_pct_agree = round(100 * mean(pruned_label == ground_truth_label), 1),
      .by = c(sample_label, version)
    ) |>
    dplyr::left_join(
      agreement_per_type |>
        dplyr::filter(!is.na(pct_found)) |>
        dplyr::summarize(mean_pct_found = round(mean(pct_found), 1), .by = c(sample_label, version)),
      by = c("sample_label", "version")
    ) |>
    dplyr::arrange(sample_label, version)
}

# Annotate the test samples with a model, with and without fine-tuning,
# and return the overall and per cell type agreement with the authors' labels.
# Only the agreement tables are returned, so the annotations are not kept in memory.
summarize_model_agreement <- function(model, test_samples, osteocar_cells, markers, bp_param) {
  gt_long <- test_samples$rds_file |>
    purrr::set_names(test_samples$sample_label) |>
    purrr::map(annotate_sample, model = model, markers = markers, bp_param = bp_param) |>
    combine_cells(test_samples) |>
    # Keep only the cells matched to the authors' labels
    dplyr::inner_join(osteocar_cells, by = c("submitter_id" = "original_sample_id", "barcode")) |>
    pair_versions()

  per_type <- summarize_agreement_per_type(gt_long)
  list(
    overall = summarize_agreement_overall(gt_long, per_type),
    per_type = per_type
  )
}


# Average the overall agreement across samples for each group in `by`.
# pooled_pct_agree weights each sample by its number of matched cells,
# while mean_pct_agree gives each sample the same weight.
summarize_across_samples <- function(agreement_overall, by) {
  agreement_overall |>
    dplyr::summarize(
      pooled_pct_agree = round(sum(overall_pct_agree * n_matched_cells) / sum(n_matched_cells), 1),
      mean_pct_agree = round(mean(overall_pct_agree), 1),
      mean_pct_found = round(mean(mean_pct_found), 1),
      .by = {{ by }}
    ) |>
    dplyr::arrange(dplyr::desc(pooled_pct_agree))
}

# Heatmap of one agreement measure, with one column per reference and fine-tuning setting
plot_measure_heatmap <- function(agreement_per_type, measure) {
  agreement_per_type |>
    dplyr::mutate(option = interaction(reference, version, sep = "\n", lex.order = TRUE)) |>
    ggplot() +
    aes(x = option, y = cell_type, fill = .data[[measure]]) +
    geom_tile(color = "white") +
    # White text on dark tiles and black on light ones; tiles without a value stay gray and unlabeled
    geom_text(aes(label = round(.data[[measure]]), color = .data[[measure]] < 50), size = 2.5, na.rm = TRUE) +
    scale_color_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
    scale_fill_viridis_c(limits = c(0, 100), na.value = "grey85") +
    facet_wrap(vars(sample_label), ncol = 2) +
    labs(x = NULL, y = NULL, fill = measure) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
}


# pct_found against pct_correct for each cell type, with lines connecting the two versions.
# Point size is the number of cells we gave each label, on a log scale.
plot_found_correct <- function(agreement_per_type) {
  agreement_per_type |>
    dplyr::filter(!is.na(pct_found), !is.na(pct_correct)) |>
    ggplot() +
    aes(x = pct_found, y = pct_correct, color = cell_type) +
    geom_line(aes(group = cell_type), color = "grey70") +
    geom_point(aes(shape = version, size = n_called), stroke = 1) +
    scale_color_manual(values = label_colors) +
    scale_shape_manual(values = purrr::set_names(c(1, 16), version_levels)) +
    scale_size(
      range = c(1, 8),
      transform = "log10",
      breaks = c(10, 100, 1000, 10000),
      labels = scales::label_comma()
    ) +
    facet_wrap(vars(sample_label)) +
    coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
    labs(
      x = "% of the authors' cells found",
      y = "% of our calls that match the authors",
      color = "cell type",
      shape = NULL,
      size = "cells we gave\nthis label"
    )
}


# Jaccard heatmaps against the authors' labels, with and without fine-tuning side by side
plot_jaccard_paired <- function(gt_cells) {
  gt_cells |>
    split(~sample_label) |>
    purrr::imap(\(df, sample_label) {
      patchwork::wrap_plots(
        plot_jaccard_heatmap(
          df$ground_truth_label, df$pruned_label,
          "", glue::glue("{sample_label}\nwith fine-tuning")
        ),
        plot_jaccard_heatmap(
          df$ground_truth_label, df$pruned_label_no_tune,
          "", glue::glue("{sample_label}\nwithout fine-tuning")
        ),
        ncol = 2
      )
    }) |>
    patchwork::wrap_plots(ncol = 1)
}


# Second-highest scoring label for cells with the given labels, without fine-tuning,
# where each cell's label is its highest first-pass score
count_second_labels <- function(annotations, sample_labels, labels_keep) {
  sample_labels |>
    purrr::map(\(sample_label) {
      res <- annotations[[sample_label]]$results_no_tune
      scores <- res$scores
      tibble::tibble(
        sample_label = sample_label,
        label = res$labels,
        second_label = apply(scores, 1, \(x) colnames(scores)[order(x, decreasing = TRUE)[2]])
      )
    }) |>
    dplyr::bind_rows() |>
    dplyr::filter(label %in% labels_keep) |>
    dplyr::count(sample_label, label, second_label) |>
    dplyr::arrange(sample_label, label, dplyr::desc(n))
}

# `pct_found` against `pct_correct` for `Tumor` and `Mesenchymal`, with one column per cell type and
# one row per value of `rows` (e.g., `reference` or `de_method`).
# Points are colored by sample and shaped by fine-tuning setting, with a line connecting
# the two settings of each sample.
plot_tumor_mesenchymal <- function(agreement_per_type, rows) {
  # Fixed colors for the four test samples, in alphabetical order
  sample_labels <- sort(unique(agreement_per_type$sample_label))
  stopifnot("The sample colors are defined for up to four samples" = length(sample_labels) <= 4)
  sample_colors <- purrr::set_names(c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")[seq_along(sample_labels)], sample_labels)

  # Filter the agreement data for the relevant cell types and prepare the plot
  agreement_per_type |>
    dplyr::filter(cell_type %in% c("Tumor", "Mesenchymal")) |>
    ggplot() +
    aes(x = pct_correct, y = pct_found, color = sample_label, shape = version) +
    geom_line(aes(group = sample_label), alpha = 0.5) +
    geom_point(size = 3, stroke = 1) +
    scale_color_manual(values = sample_colors) +
    scale_shape_manual(values = purrr::set_names(c(17, 16), version_levels)) +
    # Wrap the row labels and show them horizontally, so they are not cut
    facet_grid(rows = vars({{ rows }}), cols = vars(cell_type), labeller = labeller(.rows = label_wrap_gen(10))) +
    coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
    labs(
      x = "% pct_correct",
      y = "% pct_found",
      color = NULL,
      shape = NULL
    ) +
    theme(strip.text.y = element_text(angle = 0))
}
