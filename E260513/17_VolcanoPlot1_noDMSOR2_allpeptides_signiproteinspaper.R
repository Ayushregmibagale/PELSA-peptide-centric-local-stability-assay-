#### 02_make_volcano_from_saved_limma.R ####

# Load required packages
library(data.table)  # fast table reading, filtering, and writing
library(ggplot2)     # plotting
library(ggrepel)     # prevents overlapping text labels
library(grid)        # helps with plot layout/margins

# Folder where LIMMA files are stored and where output files will be saved
output_dir <- "DAA"

# Helper function to create full output file paths
out_file <- function(filename) file.path(output_dir, filename)

# Set a clean plotting theme for all plots
theme_set(theme_classic(base_size = 9))

# Points above this -log10(P-value) will be labelled
label_neglog10P_cutoff <- 3

# Raw P-value cutoff used to define significant points
p_cutoff <- 0.05

# List of genes/proteins that you specifically want to highlight in dark green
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

# Function to save a ggplot object as a PNG file
save_plot_png <- function(plot, filename, width = 11, height = 8.5, dpi = 300, bg = "white") {

  # Open PNG graphics device
  grDevices::png(
    filename = filename,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = bg,
    type = if (capabilities("cairo")) "cairo-png" else "Xlib"
  )

  # Print plot into the PNG file
  print(plot)

  # Close graphics device and finish saving
  grDevices::dev.off()

  message("Saved plot: ", filename)
}

# Main function: read one LIMMA result file and make one volcano plot
make_volcano_from_limma <- function(limma_file) {

  # Read LIMMA result table
  results <- fread(limma_file)

  # Create -log10(P-value) column if it is not already present
  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
  }

  # Extract contrast name from the file, if available
  contrast_name <- unique(results$Contrast)

  # If contrast name is missing or unclear, get it from the filename instead
  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide_noDMSOR2.csv.gz$",
      "",
      basename(limma_file)
    )
  }

  # Get treatment and control names for axis labelling
  treatment_condition <- unique(results$Treatment)
  control_condition <- unique(results$Control)

  # Use generic names if treatment/control are not unique
  if (length(treatment_condition) != 1) treatment_condition <- "Treatment"
  if (length(control_condition) != 1) control_condition <- "Control"

  # Classify each peptide as stabilized, destabilized, or not significant
  # logFC < 0 means lower in treatment than control = stabilized
  # logFC > 0 means higher in treatment than control = destabilized
  results[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0, "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  # Check whether each row contains any gene from genes_to_highlight
  # Genes can contain multiple gene names separated by ";"
  results[, highlight_gene := vapply(
    strsplit(as.character(Genes), ";"),
    function(x) any(trimws(x) %in% genes_to_highlight),
    logical(1)
  )]

  # Create final colour group for plotting
  # Highlighted proteins override normal significant/non-significant colour
  results[, plot_group := fifelse(
    highlight_gene,
    "Highlighted proteins",
    sig_label
  )]

  # Select all peptide points with -log10(P-value) > 3 for labelling
  labelled_sig_points <- results[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  # Also label all highlighted proteins, even if they are below the cutoff
  highlighted_points <- results[
    highlight_gene == TRUE &
      !is.na(Genes) &
      Genes != ""
  ]

  # Combine significant labelled points and highlighted points
  # unique() prevents duplicated rows being labelled twice
  labelled_points <- unique(
    rbindlist(
      list(labelled_sig_points, highlighted_points),
      use.names = TRUE,
      fill = TRUE
    )
  )

  # Print useful summary messages
  message("Number of labelled significant points for ", contrast_name, ": ", nrow(labelled_sig_points))
  message("Number of highlighted peptide points for ", contrast_name, ": ", nrow(highlighted_points))

  # Build volcano plot
  p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = plot_group)) +

    # Plot every peptide as a point
    geom_point(alpha = 0.7, size = 0.9) +

    # Dotted line showing the labelling threshold
    geom_hline(
      yintercept = label_neglog10P_cutoff,
      linetype = "dotted",
      linewidth = 0.4
    ) +

    # Dashed line showing P < 0.05 threshold
    geom_hline(
      yintercept = -log10(p_cutoff),
      linetype = "dashed",
      linewidth = 0.3
    ) +

    # Vertical line at logFC = 0
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.3
    ) +

    # Add gene labels without excessive overlap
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

    # Manually define colours for each group
    scale_colour_manual(
      values = c(
        "Highlighted proteins" = "darkgreen",
        "Stabilized" = "blue3",
        "Destabilized" = "red3",
        "NS" = "grey70"
      )
    ) +

    # Add plot title, subtitle, axis labels, and legend title
    labs(
      title = paste0(contrast_name, " peptide-level volcano"),
      subtitle = "Dark green = all peptides belonging to selected proteins. Labels shown for -log10(P-value) > 3 and highlighted proteins",
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +

    # Prevent labels being cut off at the plot edges
    coord_cartesian(clip = "off") +

    # Add extra margin around the plot
    theme(
      plot.margin = margin(10, 25, 10, 25)
    )

  # Show plot in RStudio/Posit plot window
  print(p)

  # Save volcano plot as PNG
  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, "_highlight_selected_proteins.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  # Save volcano plot as PDF
  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_highlight_selected_proteins.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = cairo_pdf,
    bg = "white",
    limitsize = FALSE
  )

  # Save all labelled points to CSV
  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("Labelled_genes_neglog10P_gt3_with_highlighted_", contrast_name, ".csv"))
  )

  # Save all highlighted selected proteins to CSV
  fwrite(
    highlighted_points[order(-neglog10_P)],
    out_file(paste0("Highlighted_selected_proteins_", contrast_name, ".csv"))
  )

  # Return plot object
  return(p)
}

# Find all saved peptide-level LIMMA result files in the DAA folder
limma_files <- list.files(
  output_dir,
  pattern = "^LIMMA_results_.*_peptide_noDMSOR2\\.csv\\.gz$",
  full.names = TRUE
)

# Exclude combined/all-contrast files
limma_files <- limma_files[
  !grepl("ALL_contrasts", basename(limma_files))
]

# Stop script if no LIMMA files are found
if (length(limma_files) == 0) {
  stop("No saved LIMMA peptide files found in DAA/")
}

# Apply the volcano plotting function to every LIMMA file
volcano_plots <- lapply(limma_files, make_volcano_from_limma)





###############################################################################
# Export significant proteins (-log10(P.Value) > 3)
###############################################################################

# Go through each LIMMA result file again
for (limma_file in limma_files) {

  # Read LIMMA result table
  results <- fread(limma_file)

  # Create -log10(P-value) column if missing
  if (!("neglog10_P" %in% names(results))) {
    results[, neglog10_P := -log10(P.Value)]
  }

  # Extract contrast name
  contrast_name <- unique(results$Contrast)

  # If contrast name is missing, extract it from filename
  if (length(contrast_name) != 1 || is.na(contrast_name)) {
    contrast_name <- gsub(
      "^LIMMA_results_|_peptide_noDMSOR2.csv.gz$",
      "",
      basename(limma_file)
    )
  }

  # Keep only rows with -log10(P-value) > 3 and valid gene names
  sig_proteins <- results[
    neglog10_P > 3 &
      !is.na(Genes) &
      Genes != ""
  ]

  # Sort by strongest significance first
  # Then keep only one row per gene
  sig_proteins_unique <- sig_proteins[
    order(-neglog10_P)
  ][
    !duplicated(Genes)
  ]

  # Export unique significant proteins for this contrast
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

  # Print number of exported unique significant proteins
  message(
    contrast_name,
    ": ",
    nrow(sig_proteins_unique),
    " unique significant proteins exported"
  )
}