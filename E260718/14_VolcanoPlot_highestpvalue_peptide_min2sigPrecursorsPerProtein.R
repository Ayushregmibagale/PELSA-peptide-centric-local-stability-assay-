#### 14_VolcanoPlot_highestpvalue_peptide_min2sigPrecursorsPerProtein.R ####

if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")

library(data.table)
library(ggplot2)
library(ggrepel)
library(grid)

output_dir <- "DAA"
out_file <- function(filename) file.path(output_dir, filename)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

target_contrast <- "NewBPEnzymeDasatinib_vs_DMSO"
limma_file <- out_file(paste0("LIMMA_results_", target_contrast, "_peptide.csv.gz"))

theme_set(theme_classic(base_size = 9))

p_cutoff <- 0.05
minimum_significant_precursors <- 2
label_neglog10P_cutoff <- 4

save_plot_png <- function(plot, filename, width = 11, height = 8.5, dpi = 300, bg = "white") {
  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = bg,
    type = if (capabilities("cairo")) "cairo-png" else "Xlib"
  )

  print(plot)
  grDevices::dev.off()

  message("Saved plot: ", filename)
}

make_volcano_from_limma <- function(limma_file) {
  results <- fread(limma_file)

  p_col <- intersect(
    c("P.Value", "p.value", "p_value", "PValue", "pval", "p_val"),
    names(results)
  )

  if (length(p_col) == 0) {
    stop(
      "No p-value column found. Available columns are:\n",
      paste(names(results), collapse = ", ")
    )
  }

  if (p_col[1] != "P.Value") {
    setnames(results, p_col[1], "P.Value")
  }

  fc_col <- intersect(
    c("logFC", "log2FC", "log2_FC", "LogFC", "log_fold_change"),
    names(results)
  )

  if (length(fc_col) == 0) {
    stop(
      "No logFC column found. Available columns are:\n",
      paste(names(results), collapse = ", ")
    )
  }

  if (fc_col[1] != "logFC") {
    setnames(results, fc_col[1], "logFC")
  }

  if (!("Protein_group" %in% names(results))) {
    stop("Protein_group column not found.")
  }

  if (!("Genes" %in% names(results))) {
    stop("Genes column not found.")
  }

  results[, neglog10_P := -log10(pmax(P.Value, .Machine$double.xmin))]

  contrast_name <- unique(results$Contrast)
  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide.csv.gz$",
      "",
      basename(limma_file)
    )
  }

  treatment_condition <- unique(results$Treatment)
  control_condition <- unique(results$Control)

  if (length(treatment_condition) != 1) treatment_condition <- "Treatment"
  if (length(control_condition) != 1) control_condition <- "Control"

  results_valid <- results[
    !is.na(Protein_group) &
      Protein_group != "" &
      !is.na(P.Value) &
      is.finite(P.Value) &
      !is.na(logFC) &
      is.finite(logFC)
  ]

  if (nrow(results_valid) == 0) {
    stop("No valid precursor rows remain after filtering.")
  }

  results_valid[, precursor_significant := P.Value < p_cutoff]

  protein_precursor_counts <- results_valid[
    , .(
      total_precursors = .N,
      significant_precursors = sum(precursor_significant, na.rm = TRUE),
      significant_stabilized_precursors = sum(precursor_significant & logFC < 0, na.rm = TRUE),
      significant_destabilized_precursors = sum(precursor_significant & logFC > 0, na.rm = TRUE)
    ),
    by = Protein_group
  ]

  eligible_proteins <- protein_precursor_counts[
    significant_precursors >= minimum_significant_precursors
  ]

  if (nrow(eligible_proteins) == 0) {
    stop(
      "No proteins had at least ",
      minimum_significant_precursors,
      " precursors with raw P.Value < ",
      p_cutoff,
      "."
    )
  }

  results_eligible <- results_valid[
    Protein_group %in% eligible_proteins$Protein_group
  ]

  results_eligible[, abs_logFC := abs(logFC)]
  setorder(results_eligible, Protein_group, P.Value, -abs_logFC)

  results_one_precursor <- results_eligible[
    , .SD[1],
    by = Protein_group
  ]

  results_one_precursor <- merge(
    results_one_precursor,
    protein_precursor_counts,
    by = "Protein_group",
    all.x = TRUE,
    sort = FALSE
  )

  results_one_precursor[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0,
    "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  labelled_points <- results_one_precursor[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  message("Contrast: ", contrast_name)
  message("Valid precursor rows: ", nrow(results_valid))
  message(
    "Proteins with at least ",
    minimum_significant_precursors,
    " significant precursors: ",
    nrow(eligible_proteins)
  )
  message(
    "Proteins plotted after selecting one precursor per protein: ",
    nrow(results_one_precursor)
  )
  message(
    "Proteins labelled above -log10(P-value) > ",
    label_neglog10P_cutoff,
    ": ",
    nrow(labelled_points)
  )

  p <- ggplot(
    results_one_precursor,
    aes(x = logFC, y = neglog10_P, colour = sig_label)
  ) +
    geom_point(alpha = 0.75, size = 1.1) +
    geom_hline(
      yintercept = label_neglog10P_cutoff,
      linetype = "dotted",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = -log10(p_cutoff),
      linetype = "dashed",
      linewidth = 0.3
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.3
    ) +
    geom_text_repel(
      data = labelled_points,
      aes(label = Genes),
      size = 2.5,
      max.overlaps = Inf,
      seed = 926,
      box.padding = 0.45,
      point.padding = 0.3,
      min.segment.length = 0,
      force = 2.5,
      force_pull = 0.2
    ) +
    scale_colour_manual(
      values = c(
        "Stabilized" = "blue3",
        "Destabilized" = "red3",
        "NS" = "grey70"
      ),
      breaks = c("Stabilized", "Destabilized", "NS")
    ) +
    labs(
      title = paste0(contrast_name, " protein-level volcano"),
      subtitle = paste0(
        "One representative precursor per protein; only proteins with >= ",
        minimum_significant_precursors,
        " precursors at raw P < ",
        p_cutoff,
        " are retained"
      ),
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(10, 25, 10, 25))

  print(p)

  output_suffix <- paste0(
    "_one_precursor_per_protein_min",
    minimum_significant_precursors,
    "_significant_precursors"
  )

  save_plot_png(
    p,
    out_file(
      paste0(
        "Volcano_",
        contrast_name,
        output_suffix,
        "_label_neglog10P_gt",
        label_neglog10P_cutoff,
        ".png"
      )
    ),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(
      paste0(
        "Volcano_",
        contrast_name,
        output_suffix,
        "_label_neglog10P_gt",
        label_neglog10P_cutoff,
        ".pdf"
      )
    ),
    plot = p,
    width = 11,
    height = 8.5,
    device = grDevices::pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    results_one_precursor[order(P.Value)],
    out_file(paste0("One_precursor_per_protein", output_suffix, "_", contrast_name, ".csv"))
  )

  fwrite(
    eligible_proteins[order(-significant_precursors, Protein_group)],
    out_file(paste0("Proteins_passing_min_sig_precursors_", contrast_name, output_suffix, ".csv"))
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(
      paste0(
        "Labelled_genes_one_precursor_per_protein",
        output_suffix,
        "_label_neglog10P_gt",
        label_neglog10P_cutoff,
        "_",
        contrast_name,
        ".csv"
      )
    )
  )

  invisible(list(
    plot = p,
    results_one_precursor = results_one_precursor,
    eligible_proteins = eligible_proteins
  ))
}

if (!file.exists(limma_file)) {
  stop("Expected LIMMA peptide file not found: ", limma_file)
}

volcano_output <- make_volcano_from_limma(limma_file)
