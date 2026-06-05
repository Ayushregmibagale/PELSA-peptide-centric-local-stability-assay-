##########################################################################
# Transform precursor-level DIA-NN output into peptide quantities
# DMSO R2 removed
##########################################################################

label <- "LF"   # "LF" or "SILAC"

report_file <- "report.parquet"
sample_mapping_file <- "sample_mapping.csv"
protein_annotations_file <- "report.protein_description.tsv.gz"

proteotypic_only <- FALSE
first_pass <- FALSE

library(arrow)
library(data.table)

report <- read_parquet(
  report_file,
  col_select = c(
    "Run",
    "Channel",
    "Protein.Group",
    "Stripped.Sequence",
    "Precursor.Id",
    "Proteotypic",
    "Precursor.Normalised",
    "Q.Value",
    "PG.Q.Value",
    "Lib.Q.Value",
    "Lib.PG.Q.Value",
    "Global.Q.Value",
    "Global.PG.Q.Value",
    "Quantity.Quality",
    "Channel.Q.Value"
  )
)

setDT(report)

sample_mapping <- fread(sample_mapping_file)

report <- merge(report, sample_mapping, by = "Run", all.x = TRUE)

# Check before removal
message("Samples before removing DMSO R2:")
print(unique(report[, .(Sample, Condition, Replicate)]))

# Remove DMSO R2 completely
report <- report[!(Condition == "DMSO" & Replicate == "R2")]

# Check after removal
message("Samples after removing DMSO R2:")
print(unique(report[, .(Sample, Condition, Replicate)]))

if (report[Condition == "DMSO" & Replicate == "R2", .N] > 0) {
  stop("DMSO R2 was NOT removed.")
}

if (proteotypic_only) {
  report <- report[Proteotypic == 1]
}

report <- report[
  Q.Value <= 0.01 &
    PG.Q.Value <= 0.05 &
    Lib.Q.Value <= 0.01 &
    Lib.PG.Q.Value <= 0.01 &
    Quantity.Quality >= 0.2 &
    Channel.Q.Value <= 0.2
]

if (first_pass) {
  report <- report[
    Global.Q.Value <= 0.01 &
      Global.PG.Q.Value <= 0.01
  ]
}

if (label == "SILAC") {
  report <- report[Channel != ""]
}

report <- report[
  !is.na(Precursor.Normalised) &
    Precursor.Normalised > 0
]

if (label == "LF") {
  peptides <- report[
    ,
    .(
      Peptide_LFQ = 2^median(log2(Precursor.Normalised), na.rm = TRUE),
      Peptide_Intensity = sum(Precursor.Normalised, na.rm = TRUE),
      N_precursors = .N,
      N_precursors_proteotypic = sum(Proteotypic, na.rm = TRUE)
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
}

if (label == "SILAC") {
  
  peptide_H <- report[
    Channel == "H",
    .(
      Peptide_LFQ_H = 2^median(log2(Precursor.Normalised), na.rm = TRUE),
      Peptide_Intensity_H = sum(Precursor.Normalised, na.rm = TRUE),
      N_precursors_H = .N,
      N_precursors_proteotypic_H = sum(Proteotypic, na.rm = TRUE)
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
  
  peptide_L <- report[
    Channel == "L",
    .(
      Peptide_LFQ_L = 2^median(log2(Precursor.Normalised), na.rm = TRUE),
      Peptide_Intensity_L = sum(Precursor.Normalised, na.rm = TRUE),
      N_precursors_L = .N,
      N_precursors_proteotypic_L = sum(Proteotypic, na.rm = TRUE)
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
  
  peptide_int <- report[
    ,
    .(
      Peptide_Intensity = sum(Precursor.Normalised, na.rm = TRUE),
      N_precursors = .N,
      N_precursors_proteotypic = sum(Proteotypic, na.rm = TRUE)
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
  
  SILAC <- dcast(
    report,
    Precursor.Id + Protein.Group + Stripped.Sequence + Run ~ Channel,
    value.var = "Precursor.Normalised"
  )
  
  SILAC[, precursor_log2_HL_ratio := log2(H / L)]
  
  SILAC <- SILAC[
    !is.na(precursor_log2_HL_ratio) &
      is.finite(precursor_log2_HL_ratio),
    .(
      log2_HL_ratio = median(precursor_log2_HL_ratio, na.rm = TRUE),
      N_ratios = .N
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
  
  peptides <- Reduce(
    f = function(x, y) merge(
      x,
      y,
      by = c("Protein.Group", "Stripped.Sequence", "Run"),
      all = TRUE
    ),
    x = list(peptide_H, peptide_L, peptide_int, SILAC)
  )
}

peptides <- merge(peptides, sample_mapping, by = "Run", all.x = TRUE)

# Final check at peptide level
message("Samples in final peptide table:")
print(unique(peptides[, .(Sample, Condition, Replicate)]))

if (peptides[Condition == "DMSO" & Replicate == "R2", .N] > 0) {
  stop("DMSO R2 is still present in peptides.")
}

protein_annotations <- fread(protein_annotations_file)

pg_map <- peptides[
  ,
  .(Protein.Id = unlist(strsplit(Protein.Group, ";"))),
  by = Protein.Group
]

pg_map <- merge(pg_map, protein_annotations, by = "Protein.Id", all.x = TRUE)

pg_map <- pg_map[
  ,
  .(
    Genes = paste(unique(na.omit(Gene)), collapse = ";"),
    Protein_names = paste(
      unique(na.omit(gsub("^Isoform \\d+ of ", "", Description))),
      collapse = ";"
    )
  ),
  by = Protein.Group
]

peptides <- merge(peptides, pg_map, by = "Protein.Group", all.x = TRUE)

setnames(peptides, "Protein.Group", "Protein_group")
setnames(peptides, "Stripped.Sequence", "Peptide_sequence")

if (label == "LF") {
  col_order <- c(
    "Run", "Sample", "Condition", "Replicate",
    "Protein_group", "Genes", "Protein_names", "Peptide_sequence",
    "Peptide_LFQ", "Peptide_Intensity",
    "N_precursors", "N_precursors_proteotypic"
  )
}

if (label == "SILAC") {
  col_order <- c(
    "Run", "Sample", "Condition", "Replicate",
    "Protein_group", "Genes", "Protein_names", "Peptide_sequence",
    "Peptide_LFQ_H", "Peptide_LFQ_L", "log2_HL_ratio", "N_ratios",
    "Peptide_Intensity", "Peptide_Intensity_H", "Peptide_Intensity_L",
    "N_precursors", "N_precursors_proteotypic",
    "N_precursors_H", "N_precursors_proteotypic_H",
    "N_precursors_L", "N_precursors_proteotypic_L"
  )
}

existing_cols <- intersect(col_order, names(peptides))
setcolorder(peptides, existing_cols)

fwrite(peptides, "peptide_quant_noDMSOR2.csv.gz")

drop_cols <- c(grep("Q.Value", names(report), value = TRUE), "Quantity.Quality")

write_parquet(
  report[, !..drop_cols],
  "report_filtered_noDMSOR2.parquet",
  compression = "brotli"
)