#### 13_VolcanoPlot4_allpeptides_selectedGenesColored.R ####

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

p_cutoff <- 0.05

selected_genes <- c(
  "ABL1", "MAP3K4", "RBM12", "USP24", "GAK", "SIK3", "TEC", "BTK", "SYK", "PKN1",
  "MAP4K5", "ACVR1", "MAP4K3", "DNAJC2", "YES1", "CSK", "MAPK14", "MAP2K1", "JAK1", "TYK2",
  "LIMK2", "ILK", "SPNS1", "JAK2", "AASDHPPT", "COQ8A", "STK4", "STK3", "PYGB", "TGFBR1",
  "PKMYT1", "MAP2K5", "TNIK", "TNK1", "PPP1R8", "DUSP11", "PPIP5K1", "LYN", "TAOK2", "GRAMD1A",
  "TCAF1", "ACVR2B", "RNF220", "OSBPL9", "WEE1", "MAP3K20", "LIMK1", "RRP1B", "STK26", "CEP131",
  "KIF14", "MAP2K2", "MAP3K3", "TAOK3", "ASPM", "PKN2", "MEMO1", "ANXA5", "CCDC88A", "GAS2L1",
  "URB1", "CNOT3", "MAP4K4", "CDKN1B", "TAOK1", "SNTB2", "FAM83G", "VGLL4", "PAK2", "ZNF768",
  "RPS9", "NET1", "CNTROB", "RIPK2", "TBCB", "EHD2", "STK25", "GTF2F2", "UBXN2A", "SSH2",
  "WIPI2", "YLPM1", "MSL3", "ZDHHC20", "TBL1X", "LCMT2", "PDCD6IP", "RBM17", "XPO5", "RNF14",
  "SBF1", "BRIP1", "JPT2", "PRRC2C", "RANBP6", "SIMC1", "TBC1D5", "SAMD4B", "ABHD4", "PMS2",
  "CNOT6", "SF1", "TASOR2", "IPO11", "PANK4", "DYM", "TBK1", "CUL1", "NFATC2", "RMDN3"
)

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
    results[, neglog10_P := -log10(pmax(P.Value, .Machine$double.xmin))]
  }

  contrast_name <- unique(results$Contrast)
  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub("^LIMMA_results_|_peptide.csv.gz$", "", basename(limma_file))
  }

  treatment_condition <- unique(results$Treatment)
  control_condition <- unique(results$Control)

  if (length(treatment_condition) != 1) treatment_condition <- "Treatment"
  if (length(control_condition) != 1) control_condition <- "Control"

  results[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0, "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  results[, row_id := .I]

  gene_map <- results[
    !is.na(Genes) & Genes != "",
    .(gene_token = trimws(unlist(strsplit(Genes, ";", fixed = TRUE)))),
    by = row_id
  ]

  selected_hits <- gene_map[
    gene_token %in% selected_genes,
    .(row_id, selected_gene = gene_token)
  ]

  labelled_points <- results[
    selected_hits,
    on = "row_id"
  ][
    !is.na(selected_gene)
  ][order(-neglog10_P)][!duplicated(selected_gene)]

  results[, row_id := NULL]

  message("Number of selected genes labelled for ", contrast_name, ": ", nrow(labelled_points))

  p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = sig_label)) +
    geom_point(alpha = 0.7, size = 0.9) +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_point(
      data = labelled_points,
      aes(x = logFC, y = neglog10_P),
      colour = "magenta2",
      size = 1.2,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_text_repel(
      data = labelled_points,
      aes(label = selected_gene),
      colour = "magenta2",
      segment.color = "magenta2",
      fontface = "bold",
      size = 2.4,
      max.overlaps = Inf,
      seed = 42,
      box.padding = 0.4,
      point.padding = 0.25,
      min.segment.length = 0,
      force = 2,
      force_pull = 0.2,
      show.legend = FALSE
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
      subtitle = "Same as VolcanoPlot1; selected genes are highlighted and labelled in bright magenta",
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(10, 25, 10, 25))

  print(p)

  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, "_selectedGenesLabelled.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_selectedGenesLabelled.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = grDevices::pdf,
    bg = "white",
    limitsize = FALSE
  )

  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Selected_genes_labelled_", contrast_name, ".csv"))
  )

  invisible(p)
}

limma_files <- list.files(
  output_dir,
  pattern = "^LIMMA_results_.*_peptide\\.csv\\.gz$",
  full.names = TRUE
)

limma_files <- limma_files[!grepl("ALL_contrasts", basename(limma_files))]

if (length(limma_files) == 0) {
  stop("No saved LIMMA peptide files found in DAA/")
}

volcano_plots <- lapply(limma_files, make_volcano_from_limma)
