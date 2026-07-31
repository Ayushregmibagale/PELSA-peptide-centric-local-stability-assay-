#### 10_VolcanoPlot_NewBP_vs_DMSO_selectedGenes.R ####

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

if (!file.exists(limma_file)) {
  stop("Expected LIMMA file not found: ", limma_file)
}

theme_set(theme_classic(base_size = 9))

p_cutoff <- 0.05
selected_label_colour <- "magenta2"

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

results <- fread(limma_file)

required_cols <- c("logFC", "P.Value", "Genes")
missing_cols <- setdiff(required_cols, names(results))
if (length(missing_cols) > 0) {
  stop("Missing required columns in LIMMA results: ", paste(missing_cols, collapse = ", "))
}

if (!("neglog10_P" %in% names(results))) {
  results[, neglog10_P := -log10(pmax(P.Value, .Machine$double.xmin))]
}

contrast_name <- unique(results$Contrast)
if (length(contrast_name) != 1 || is.na(contrast_name)) {
  contrast_name <- target_contrast
}

treatment_condition <- unique(results$Treatment)
control_condition <- unique(results$Control)
if (length(treatment_condition) != 1) treatment_condition <- "NewBPEnzymeDasatinib"
if (length(control_condition) != 1) control_condition <- "DMSO"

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

selected_points <- results[
  selected_hits,
  on = "row_id"
][
  !is.na(selected_gene)
]

labelled_points <- selected_points[
  order(-neglog10_P)
][
  !duplicated(selected_gene)
]

results[, row_id := NULL]

presence_summary <- merge(
  data.table(Gene = selected_genes),
  selected_points[, .(
    peptide_points = .N,
    best_neglog10_P = max(neglog10_P, na.rm = TRUE),
    best_logFC = logFC[which.max(neglog10_P)],
    min_P_value = min(P.Value, na.rm = TRUE)
  ), by = .(Gene = selected_gene)],
  by = "Gene",
  all.x = TRUE
)
presence_summary[, found := !is.na(peptide_points)]
setcolorder(
  presence_summary,
  c("Gene", "found", "peptide_points", "best_logFC", "min_P_value", "best_neglog10_P")
)

message("Selected genes found in this contrast: ", sum(presence_summary$found), " / ", nrow(presence_summary))
message("Number of selected genes labelled: ", nrow(labelled_points))

p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = sig_label)) +
  geom_point(alpha = 0.7, size = 0.9) +
  geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(
    data = labelled_points,
    aes(x = logFC, y = neglog10_P),
    colour = selected_label_colour,
    size = 1.2,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_text_repel(
    data = labelled_points,
    aes(label = selected_gene),
    colour = selected_label_colour,
    segment.color = selected_label_colour,
    fontface = "bold",
    size = 2.4,
    max.overlaps = Inf,
    seed = 7341,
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
    subtitle = "Single-contrast volcano; selected genes highlighted and labelled in bright magenta",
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

fwrite(
  presence_summary,
  out_file(paste0("Selected_genes_presence_", contrast_name, ".csv"))
)

message("Saved selected-gene volcano outputs in DAA/")
