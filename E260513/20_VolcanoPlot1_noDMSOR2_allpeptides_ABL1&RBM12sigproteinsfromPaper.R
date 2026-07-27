#### 02_make_volcano_from_saved_limma.R ####

# Load required packages
library(data.table)  # Fast reading, writing, filtering, and table manipulation
library(ggplot2)     # Main plotting package
library(ggrepel)     # Adds non-overlapping text labels to plots
library(grid)        # Helps with plot layout and margins

# Folder where LIMMA result files are stored
output_dir <- "DAA"

# Helper function to create full file paths inside the output folder
out_file <- function(filename) file.path(output_dir, filename)

# Set default plot theme
theme_set(theme_classic(base_size = 9)) #Theme classic is a built-in ggplot theme. produces plots that look like. Characteristics: white background, black axes, No grid lines, No grey panel background

# Points above this -log10(P-value) will be labelled
label_neglog10P_cutoff <- 3

# Raw P-value cutoff used to classify significant peptides
p_cutoff <- 0.05

# Genes/proteins whose peptides you want to highlight in the volcano plot
genes_to_highlight <- c(
  "ABL1", "RBM12"
)

###############################################################################
# 1. Upload / find saved LIMMA files first
###############################################################################

# Find all peptide-level LIMMA result files inside the DAA folder
limma_files <- list.files(
  output_dir,
  pattern = "^LIMMA_results_.*_peptide_noDMSOR2\\.csv\\.gz$",
  full.names = TRUE
)

# Exclude combined ALL_contrasts files if present
limma_files <- limma_files[
  !grepl("ALL_contrasts", basename(limma_files))
]

# Stop the script if no matching LIMMA files are found
if (length(limma_files) == 0) {
  stop("No saved LIMMA peptide files found in DAA/")
}

###############################################################################
# 2. Define helper function for saving plots
###############################################################################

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

  # Print the plot into the PNG file
  print(plot)

  # Close graphics device and finish saving
  grDevices::dev.off() ## Important to call dev.off() to actually write the file and free resources

  # Print confirmation message
  message("Saved plot: ", filename)
}

###############################################################################
# 3. Define volcano plot function
###############################################################################

# This function reads one LIMMA file, makes a volcano plot,
# highlights selected proteins, labels important points,
# and returns the plot plus useful tables
make_volcano_from_limma <- function(limma_file) {

  # Read LIMMA result file
  results <- fread(limma_file)

  # # If -log10(P-value) column does not already exist, create it
  # if (!("neglog10_P" %in% names(results))) {
  #   results[, neglog10_P := -log10(P.Value)]
  # }

  # Get contrast name from the LIMMA results
  contrast_name <- unique(results$Contrast)

  # # If contrast name is missing or unclear, extract it from the filename
  # if (length(contrast_name) != 1 || is.na(contrast_name)) {
  #   contrast_name <- gsub(
  #     "^LIMMA_results_|_peptide_noDMSOR2.csv.gz$",
  #     "",
  #     basename(limma_file)
  #   )
  # }

  # Get treatment and control condition names
  treatment_condition <- unique(results$Treatment)
  control_condition <- unique(results$Control)

  # If condition names are unclear, use generic labels
  if (length(treatment_condition) != 1) treatment_condition <- "Treatment"
  if (length(control_condition) != 1) control_condition <- "Control"

  # Classify peptides based on P-value and logFC direction
  # logFC < 0 = stabilized in treatment
  # logFC > 0 = destabilized in treatment
  results[, sig_label := fifelse(
    P.Value < p_cutoff & logFC < 0, "Stabilized",
    fifelse(P.Value < p_cutoff & logFC > 0, "Destabilized", "NS")
  )]

  # Identify rows where the Genes column contains one of the selected genes
  # Genes can contain multiple names separated by ";"
  results[, highlight_gene := vapply(
    strsplit(as.character(Genes), ";"),
    function(x) any(trimws(x) %in% genes_to_highlight),
    logical(1)
  )]

  # Create plotting group
  # Highlighted proteins override normal significant/non-significant colouring
  results[, plot_group := fifelse(
    highlight_gene,
    "Highlighted proteins",
    sig_label
  )]

  # Select significant points above the labelling cutoff
  labelled_sig_points <- results[
    neglog10_P > label_neglog10P_cutoff &
      !is.na(Genes) &
      Genes != ""
  ]

  # Select all peptide rows belonging to the highlighted genes
  highlighted_points <- results[
    highlight_gene == TRUE &
      !is.na(Genes) &
      Genes != ""
  ]

  # For highlighted proteins, label with both gene name and peptide sequence
  highlighted_points[, peptide_label := paste0(Genes, " | ", Peptide_sequence)]

  # For other significant points, label only with gene name
  labelled_sig_points[, peptide_label := Genes]

  # Combine significant labelled points and highlighted points
  labelled_points <- unique(
    rbindlist(
      list(labelled_sig_points, highlighted_points),
      use.names = TRUE,  #such that the colums aren't duplicated with different names, but instead merged together
      fill = TRUE #in case some columns are missing in one of the tables (e.g. peptide_label in labelled_sig_points or highlighted_points
    )
  )

  # If peptide_label is missing, fall back to Genes
  labelled_points[
    is.na(peptide_label) | peptide_label == "",
    peptide_label := Genes
  ]

  # Print how many points will be labelled/exported
  message("Number of labelled significant points for ", contrast_name, ": ", nrow(labelled_sig_points))
  message("Number of highlighted peptide points for ", contrast_name, ": ", nrow(highlighted_points))

  # Create volcano plot
  p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = plot_group)) +

    # Plot all peptide points
    geom_point(alpha = 0.7, size = 0.9) +

    # Horizontal dotted line for label threshold, here -log10(P-value) > 3
    geom_hline(
      yintercept = label_neglog10P_cutoff,
      linetype = "dotted",
      linewidth = 0.4
    ) +

    # Horizontal dashed line for raw P-value cutoff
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

    # Add non-overlapping labels to selected points
    geom_text_repel(
      data = labelled_points,
      aes(label = peptide_label),
      size = 2.3, #controls label font size 
      max.overlaps = Inf, # By default ggrepel may drop some labels if too many collide, however this means show all labels (no labels are discarded)
      seed = 42, # The label placement algorithm contains randomness.
      box.padding = 0.4, # Extra space around label boxes.
      point.padding = 0.25, # Extra space around the points (so labels don't touch the points)
      min.segment.length = 0, # Minimum length of the segment connecting label and point. Set to 0 to always draw segments for labelled points, even if they are close to the point.
      force = 2, # Strength of repulsion between labels. Higher values will spread labels out more, but may also increase the distance between labels and their points.
      force_pull = 0.2 # Strength of attraction between labels and their points. Higher values will pull labels closer to their points, which can help prevent labels from being too far away, but may also increase label overlap if many labels are close together.
    ) +

    # Manual colours for each point group
    scale_colour_manual(
      values = c(
        "Highlighted proteins" = "darkgreen",
        "Stabilized" = "blue3",
        "Destabilized" = "red3",
        "NS" = "grey70"
      )
    ) +

    # Plot titles and axis labels
    labs(
      title = paste0(contrast_name, " peptide-level volcano"),
      subtitle = "Dark green = all peptides belonging to selected proteins. Labels shown for -log10(P-value) > 3 and highlighted proteins",
      x = paste0("log2 Fold Change (", treatment_condition, " / ", control_condition, ")"),
      y = "-log10(raw P-value)",
      colour = ""
    ) +

    # Allow labels to extend outside the plotting panel
    coord_cartesian(clip = "off") +

    # Add extra plot margins so labels do not get cut off
    theme(
      plot.margin = margin(10, 25, 10, 25)
    )

  # Print plot to screen
  print(p)

  # Return plot and relevant result tables
  return(
    list(
      plot = p,
      results = results,
      labelled_points = labelled_points,
      highlighted_points = highlighted_points,
      contrast_name = contrast_name
    )
  )
}

###############################################################################
# 4. Run function first, then save/export everything at the end
###############################################################################

# Apply volcano plotting function to every LIMMA file found
volcano_results <- lapply(limma_files, make_volcano_from_limma) #This is a very common R pattern
# Run the function make_volcano_from_limma() on every file in limma_files and store all the results in a list called volcano_results."

# Loop through each volcano result and save/export outputs
for (res in volcano_results) { #Take each element of volcano_results, one at a time and temporarily call it res. 

  # Extract objects from result list
  p <- res$plot
  contrast_name <- res$contrast_name
  labelled_points <- res$labelled_points
  highlighted_points <- res$highlighted_points
  results <- res$results

  # Save volcano plot as PNG
  save_plot_png(
    p,
    out_file(paste0("Volcano_", contrast_name, "_ABL1&RBM12_highlight_selected_proteins.png")),
    width = 11,
    height = 8.5,
    dpi = 300
  )

  # Save volcano plot as PDF
  ggsave(
    filename = out_file(paste0("Volcano_", contrast_name, "_ABL1&RBM12_highlight_selected_proteins.pdf")),
    plot = p,
    width = 11,
    height = 8.5,
    device = cairo_pdf,
    bg = "white",
    limitsize = FALSE
  )

  # Export all labelled points
  fwrite(
    labelled_points[order(-neglog10_P)],
    out_file(paste0("ABL1&RBM12_Labelled_genes_neglog10P_gt3_with_highlighted_", contrast_name, ".csv"))
  )

  # Export all peptide rows belonging to highlighted proteins
  fwrite(
    highlighted_points[order(-neglog10_P)],
    out_file(paste0("ABL1&RBM12_Highlighted_selected_proteins_", contrast_name, ".csv"))
  )

  # Extract all rows above -log10(P-value) > 3
  sig_proteins <- results[
    neglog10_P > 3 &
      !is.na(Genes) &
      Genes != ""
  ]

  # Keep one row per gene, choosing the most significant row first
  sig_proteins_unique <- sig_proteins[
    order(-neglog10_P)
  ][
    !duplicated(Genes)
  ]

  # Export unique significant proteins
  fwrite(
    sig_proteins_unique,
    out_file(paste0("Significant_proteins_neglog10P_gt3_", contrast_name, ".csv"))
  )

  # Print summary message
  message(
    contrast_name,
    ": ",
    nrow(sig_proteins_unique),
    " unique significant proteins exported"
  )
}