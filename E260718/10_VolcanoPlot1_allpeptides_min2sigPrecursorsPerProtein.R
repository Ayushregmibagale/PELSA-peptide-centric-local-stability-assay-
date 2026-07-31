#### 10_VolcanoPlot1_allpeptides_min2sigPrecursorsPerProtein.R ####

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

label_neglog10P_cutoff <- 4
p_cutoff <- 0.05
min_sig_precursors_per_protein <- 2

save_plot_png <- function(plot, filename, width = 11, height = 8.5, dpi = 300, bg = "white") {

  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = bg
  )

  print(plot)
  grDevices::dev.off()

  message("Saved plot: ", filename)
}

make_volcano_from_limma_min2sig <- function(limma_file) {

  results <- fread(limma_file)

  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(pmax(P.Value, .Machine$double.xmin))]
  }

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

  results[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0, "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  # Count significantly changed precursor/peptide rows per protein group,
  # regardless of direction, to keep only proteins with >= 2 significant hits.
  protein_support <- results[
    !is.na(Protein_group) & Protein_group != "",
    .(
      N_total_precursors = .N,
      N_significant_precursors = sum(P.Value < p_cutoff, na.rm = TRUE),
      Genes = paste(unique(Genes[!is.na(Genes) & Genes != ""]), collapse = ";")
    ),
    by = Protein_group
  ]

  qualifying_proteins <- protein_support[
    N_significant_precursors >= min_sig_precursors_per_protein
  ]

  filtered_results <- results[
    Protein_group %in% qualifying_proteins$Protein_group
  ]

  if (nrow(filtered_results) == 0) {
    stop(
      "No rows remained after filtering to proteins with at least ",
      min_sig_precursors_per_protein,
      " significantly changed precursors."
    )
  }

  labelled_points <- filtered_results[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  message("Proteins retained: ", nrow(qualifying_proteins))
  message("Rows retained for volcano: ", nrow(filtered_results))
  message("Number of labelled points for ", contrast_name, ": ", nrow(labelled_points))

  p <- ggplot(filtered_results, aes(x = logFC, y = neglog10_P, colour = sig_label)) +
    geom_point(alpha = 0.7, size = 0.9) +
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
      size = 2.3,
      max.overlaps = Inf,
      seed = 876,
      box.padding = 0.4,
      point.padding = 0.25,
      min.segment.length = 0,
      force = 2,
      force_pull = 0.2
    ) +
    scale_colour_manual(
      values = c(
        "Stabilized" = "blue3",
        "Destabilized" = "red3",
        "NS" = "grey70"
      )
    ) +
    labs(
      title = paste0(
        contrast_name,
        " peptide-level volcano",
        " (proteins with >= ",
        min_sig_precursors_per_protein,
        " significant precursors)"
      ),
      subtitle = paste0(
        "Gene labels shown for all points with -log10(P-value) > ",
        label_neglog10P_cutoff
      ),
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +
    coord_cartesian(clip = "off") +
    theme(
      plot.margin = margin(10, 25, 10, 25)
    )

  print(p)

  suffix <- paste0("_proteins_with_", min_sig_precursors_per_protein, "plus_sig_precursors")

  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, suffix, ".png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, suffix, ".pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = grDevices::pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    qualifying_proteins[order(-N_significant_precursors, Genes)],
    out_file(paste0("Proteins_with_", min_sig_precursors_per_protein, "plus_sig_precursors_", contrast_name, ".csv"))
  )

  fwrite(
    filtered_results[order(-neglog10_P)],
    out_file(paste0("Filtered_peptide_rows_", contrast_name, suffix, ".csv.gz"))
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Labelled_genes_", contrast_name, suffix, ".csv"))
  )

  invisible(list(
    plot = p,
    filtered_results = filtered_results,
    qualifying_proteins = qualifying_proteins
  ))
}

if (!file.exists(limma_file)) {
  stop("Expected LIMMA peptide file not found: ", limma_file)
}

volcano_output <- make_volcano_from_limma_min2sig(limma_file)
