#### 10_VolcanoPlot_NewBP_vs_DMSO_selectedGenes.R ####

if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")

library(data.table)
library(ggplot2)
library(ggrepel)

output_dir <- "DAA"
out_file <- function(filename) file.path(output_dir, filename)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

target_contrast <- "NewBPEnzymeDasatinib_vs_DMSO"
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

limma_file <- out_file(paste0("LIMMA_results_", target_contrast, "_peptide.csv.gz"))
if (!file.exists(limma_file)) {
  stop("Expected LIMMA file not found: ", limma_file)
}

results <- fread(limma_file)

required_cols <- c("logFC", "P.Value", "Genes")
missing_cols <- setdiff(required_cols, names(results))
if (length(missing_cols) > 0) {
  stop("Missing required columns in LIMMA results: ", paste(missing_cols, collapse = ", "))
}

if (!("neglog10_P" %in% names(results))) {
  results[, neglog10_P := -log10(P.Value)]
}

results[, selected_gene := !is.na(Genes) & Genes %in% selected_genes]
results[, point_class := fifelse(
  selected_gene & P.Value < p_cutoff, "Selected (P < 0.05)",
  fifelse(selected_gene, "Selected (P >= 0.05)", "Other")
)]

selected_points <- results[selected_gene == TRUE]
label_data <- selected_points[P.Value < p_cutoff][order(-neglog10_P)][1:min(.N, 60)]

presence_summary <- merge(
  data.table(Gene = selected_genes),
  selected_points[, .(
    peptide_points = .N,
    best_neglog10_P = max(neglog10_P, na.rm = TRUE),
    best_logFC = logFC[which.max(neglog10_P)],
    min_P_value = min(P.Value, na.rm = TRUE)
  ), by = .(Gene = Genes)],
  by = "Gene",
  all.x = TRUE
)
presence_summary[, found := !is.na(peptide_points)]
setcolorder(
  presence_summary,
  c("Gene", "found", "peptide_points", "best_logFC", "min_P_value", "best_neglog10_P")
)

message("Genes found in this contrast: ", sum(presence_summary$found), " / ", nrow(presence_summary))

p <- ggplot(results, aes(x = logFC, y = neglog10_P, colour = point_class)) +
  geom_point(alpha = 0.65, size = 1.0) +
  geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_text_repel(
    data = label_data,
    aes(label = Genes),
    size = 2.2,
    max.overlaps = Inf,
    seed = 7341,
    box.padding = 0.35,
    point.padding = 0.2,
    min.segment.length = 0
  ) +
  scale_colour_manual(
    values = c(
      "Selected (P < 0.05)" = "red3",
      "Selected (P >= 0.05)" = "dodgerblue3",
      "Other" = "grey75"
    )
  ) +
  labs(
    title = "NewBPEnzymeDasatinib vs DMSO peptide-level volcano",
    subtitle = "Selected proteins highlighted; top 60 significant selected proteins labelled",
    x = "log2 Fold Change (NewBPEnzymeDasatinib / DMSO)",
    y = "-log10(raw P-value)",
    colour = ""
  ) +
  theme_classic(base_size = 9)

print(p)

ggsave(
  filename = out_file("Volcano_NewBPEnzymeDasatinib_vs_DMSO_selectedProteins.png"),
  plot = p,
  width = 11,
  height = 8.5,
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = out_file("Volcano_NewBPEnzymeDasatinib_vs_DMSO_selectedProteins.pdf"),
  plot = p,
  width = 11,
  height = 8.5,
  device = grDevices::pdf,
  bg = "white",
  limitsize = FALSE
)

fwrite(
  selected_points[order(-neglog10_P)],
  out_file("Selected_proteins_points_NewBPEnzymeDasatinib_vs_DMSO.csv")
)

fwrite(
  presence_summary,
  out_file("Selected_proteins_presence_NewBPEnzymeDasatinib_vs_DMSO.csv")
)

message("Saved volcano plot and selected-protein summary files in DAA/")
