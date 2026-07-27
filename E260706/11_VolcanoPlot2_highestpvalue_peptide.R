#### 02_make_volcano_from_saved_limma.R ####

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

theme_set(theme_classic(base_size = 9))

label_neglog10P_cutoff <- 4
p_cutoff <- 0.05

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

  #### fix p-value column name ####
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

  #### fix logFC column name ####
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

  #### calculate -log10P ####
  results[, neglog10_P := -log10(pmax(P.Value, .Machine$double.xmin))]

  #### get contrast name ####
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

  #### check required annotation columns ####
  if (!("Protein_group" %in% names(results))) {
    stop("Protein_group column not found.")
  }

  if (!("Genes" %in% names(results))) {
    stop("Genes column not found.")
  }

  #### keep one peptide per protein ####
  #### smallest P.Value = highest -log10(P.Value) ####
  results_valid <- results[
    !is.na(Protein_group) &
      Protein_group != "" &
      !is.na(P.Value) &
      !is.na(logFC)
  ]

  results_one_peptide <- results_valid[
    order(P.Value, -abs(logFC)),
    .SD[1],
    by = Protein_group
  ]

  #### classify points ####
  results_one_peptide[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0, "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  #### label only genes above -log10P > 4 ####
  labelled_points <- results_one_peptide[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  message("Contrast: ", contrast_name)
  message("Total proteins plotted: ", nrow(results_one_peptide))
  message("Proteins labelled above -log10P > 4: ", nrow(labelled_points))

  #### volcano plot ####
  p <- ggplot(
    results_one_peptide,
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
      seed = 42,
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
      )
    ) +

    labs(
      title = paste0(contrast_name, " protein-level volcano"),
      subtitle = "One peptide per protein: peptide with smallest P-value. Labels shown where -log10(P-value) > 4",
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +

    coord_cartesian(clip = "off") +

    theme(
      plot.margin = margin(10, 25, 10, 25)
    )

  print(p)

  #### save outputs ####
  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, "_one_peptide_per_protein_label_neglog10P_gt4.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_one_peptide_per_protein_label_neglog10P_gt4.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = grDevices::pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    results_one_peptide[order(P.Value)],
    out_file(paste0("One_peptide_per_protein_", contrast_name, ".csv"))
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Labelled_genes_one_peptide_per_protein_neglog10P_gt4_", contrast_name, ".csv"))
  )

  return(p)
}

limma_files <- list.files(
  output_dir,
  pattern = "^LIMMA_results_.*_peptide\\.csv\\.gz$",
  full.names = TRUE
)

limma_files <- limma_files[
  !grepl("ALL_contrasts", basename(limma_files))
]

if (length(limma_files) == 0) {
  stop("No saved LIMMA peptide files found in DAA/")
}

volcano_plots <- lapply(limma_files, make_volcano_from_limma)