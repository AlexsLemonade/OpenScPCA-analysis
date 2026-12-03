# Utility functions shared by the notebooks that evaluate the trained SingleR model:
#   05-evaluate-singler-osteocar-samples.Rmd
#   06-evaluate-singler-independent-samples.Rmd
#
# The plotting functions expect ggplot2 to be loaded.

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


# Histograms of delta.next for each label in one version, one plot per sample.
# delta.next is not on the same scale with and without fine-tuning, so each version
# is plotted separately and labels are compared only within a version.
# Histograms are used instead of density plots because delta.next is bounded at 0,
# and density curves would extend below 0.
# Each label has its own y-axis, since labels have very different numbers of cells;
# the x-axis is shared so labels can be compared within the version.
plot_delta_next <- function(cells_long, sample_labels, version_name, binwidth = 0.01) {
  version_df <- dplyr::filter(cells_long, version == version_name)

  for (label in sample_labels) {
    sample_df <- version_df |>
      dplyr::filter(sample_label == label) |>
      dplyr::add_count(pruned_label, name = "n_cells") |>
      dplyr::mutate(panel = glue::glue("{pruned_label} (n = {n_cells})"))

    p <- ggplot(sample_df) +
      aes(x = delta_next, fill = pruned_label) +
      geom_histogram(binwidth = binwidth, boundary = 0) +
      scale_fill_manual(values = label_colors, guide = "none") +
      facet_wrap(vars(panel), ncol = 3, scales = "free_y") +
      labs(
        title = glue::glue("{label}, {tolower(version_name)}"),
        x = "delta.next",
        y = "number of cells"
      )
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
    SingleR::plotScoreHeatmap(
      res,
      annotation_col = data.frame(
        No_fine_tune = res_no_tune$labels,
        row.names = rownames(res)
      ),
      annotation_colors = list(Labels = label_colors, No_fine_tune = label_colors),
      main = sample_label
    )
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
