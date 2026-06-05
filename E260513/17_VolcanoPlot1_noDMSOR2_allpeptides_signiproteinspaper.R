#### 02_make_volcano_from_saved_limma.R ####

library(data.table)
library(ggplot2)
library(ggrepel)
library(grid)

output_dir <- "DAA"
out_file <- function(filename) file.path(output_dir, filename)

theme_set(theme_classic(base_size = 9))

label_neglog10P_cutoff <- 3
p_cutoff <- 0.05

genes_to_highlight <- c(
  "ABL1", "MAP3K4", "RBM12", "USP24", "GAK", "SIK3",
  "TEC", "BTK", "SYK", "PKN1", "MAP4K5", "ACVR1",
  "MAP4K3", "DNAJC2", "YES1", "CSK", "MAPK14", "MAP2K1",
  "JAK1", "TYK2", "LIMK2", "ILK", "SPNS1", "JAK2",
  "AASDHPPT", "COQ8A", "STK4", "STK3", "PYGB", "TGFBR1",
  "PKMYT1", "MAP2K5", "TNIK", "TNK1", "PPP1R8", "DUSP11",
  "PPIP5K1", "LYN", "TAOK2", "GRAMD1A", "TCAF1", "ACVR2B",
  "RNF220", "OSBPL9", "WEE1", "MAP3K20", "LIMK1", "RRP1B",
  "STK26", "CEP131", "KIF14", "MAP2K2", "MAP3K3", "TAOK3",
  "ASPM", "PKN2", "MEMO1", "ANXA5", "CCDC88A", "GAS2L1",
  "URB1", "CNOT3", "MAP4K4", "CDKN1B", "TAOK1", "SNTB2",
  "FAM83G", "VGLL4", "PAK2", "ZNF768", "RPS9", "NET1",
  "CNTROB", "RIPK2", "TBCB", "EHD2", "STK25", "GTF2F2",
  "UBXN2A", "SSH2", "WIPI2", "YLPM1", "MSL3", "ZDHHC20",
  "TBL1X", "LCMT2", "PDCD6IP", "RBM17", "XPO5", "RNF14",
  "SBF1", "BRIP1", "JPT2", "PRRC2C", "RANBP6", "SIMC1",
  "TBC1D5", "SAMD4B", "ABHD4", "PMS2", "CNOT6", "SF1",
  "TASOR2", "IPO11", "PANK4", "DYM", "TBK1", "CUL1",
  "NFATC2", "RMDN3"
)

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

  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
  }

  contrast_name <- unique(results$Contrast)

  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide_noDMSOR2.csv.gz$",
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

  #### highlight all peptides belonging to selected proteins ####
  results[, highlight_gene := vapply(
    strsplit(as.character(Genes), ";"),
    function(x) any(trimws(x) %in% genes_to_highlight),
    logical(1)
  )]

  results[, plot_group := fifelse(
    highlight_gene,
    "Highlighted proteins",
    sig_label
  )]

  #### original labels: all genes/proteins above -log10P > 3 ####
  labelled_sig_points <- results[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  #### additional labels: highlighted selected proteins ####
  highlighted_points <- results[
    highlight_gene == TRUE &
      !is.na(Genes) &
      Genes != ""
  ]

  labelled_points <- unique(
    rbindlist(
      list(labelled_sig_points, highlighted_points),
      use.names = TRUE,
      fill = TRUE
    )
  )

  message("Number of labelled significant points for ", contrast_name, ": ", nrow(labelled_sig_points))
  message("Number of highlighted peptide points for ", contrast_name, ": ", nrow(highlighted_points))

  p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = plot_group)) +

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
        "Highlighted proteins" = "darkgreen",
        "Stabilized" = "blue3",
        "Destabilized" = "red3",
        "NS" = "grey70"
      )
    ) +

    labs(
      title = paste0(contrast_name, " peptide-level volcano"),
      subtitle = "Dark green = all peptides belonging to selected proteins. Labels shown for -log10(P-value) > 3 and highlighted proteins",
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
    out_file(paste0("Volcano_", contrast_name, "_highlight_selected_proteins.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_highlight_selected_proteins.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = cairo_pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Labelled_genes_neglog10P_gt3_with_highlighted_", contrast_name, ".csv"))
  )

  fwrite(
    highlighted_points[order(-neglog10_P)],
    out_file(paste0("Highlighted_selected_proteins_", contrast_name, ".csv"))
  )

  return(p)
}

limma_files <- list.files(
  output_dir,
  pattern = "^LIMMA_results_.*_peptide_noDMSOR2\\.csv\\.gz$",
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
# Export significant proteins (-log10(P.Value) > 3)
###############################################################################

for (limma_file in limma_files) {

  results <- fread(limma_file)

  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
  }

  contrast_name <- unique(results$Contrast)

  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide_noDMSOR2.csv.gz$",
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

  fwrite(
    sig_proteins_unique,
    out_file(
      paste0(
        "Significant_proteins_neglog10P_gt3_",
        contrast_name,
        ".csv"
      )
    )
  )

  message(
    contrast_name,
    ": ",
    nrow(sig_proteins_unique),
    " unique significant proteins exported"
  )
}