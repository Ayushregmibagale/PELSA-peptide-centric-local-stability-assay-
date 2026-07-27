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
    bg = bg
  )

  print(plot)
  grDevices::dev.off()

  message("Saved plot: ", filename)
}

make_volcano_from_limma <- function(limma_file) {

  results <- fread(limma_file)

  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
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

  #### label all genes/proteins above -log10P > 4 ####
  labelled_points <- results[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  message("Number of labelled points for ", contrast_name, ": ", nrow(labelled_points))

  p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = sig_label)) +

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
      seed = 42,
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
      title = paste0(contrast_name, " peptide-level volcano"),
      subtitle = "Gene labels shown for all points with -log10(P-value) > 4",
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +

    coord_cartesian(clip = "off") +

    theme(
      plot.margin = margin(10, 25, 10, 25)
    )

  print(p)

  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, "_label_neglog10P_gt4.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_label_neglog10P_gt4.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = grDevices::pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Labelled_genes_neglog10P_gt4_", contrast_name, ".csv"))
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

###############################################################################
# Export significant proteins above -log10(P.Value) > 3
###############################################################################

for (limma_file in limma_files) {

  results <- fread(limma_file)

  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
  }

  contrast_name <- unique(results$Contrast)

  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide.csv.gz$",
      "",
      basename(limma_file)
    )
  }

  sig_proteins <- results[
    neglog10_P > 3 &
      !is.na(Genes) &
      Genes != ""
  ]

  sig_proteins_unique <- sig_proteins[
    order(-neglog10_P)
  ][
    !duplicated(Genes)
  ]

  outfile <- out_file(
    paste0(
      "Significant_proteins_neglog10P_gt3_",
      contrast_name,
      ".csv"
    )
  )

  fwrite(sig_proteins_unique, outfile)

  message(
    "Saved ",
    nrow(sig_proteins_unique),
    " unique significant proteins to: ",
    normalizePath(outfile)
  )
}