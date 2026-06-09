##########################################################################
# Transform precursor-level DIA-NN output into peptide quantities
# DMSO R2 removed
##########################################################################

# Choose whether to process label-free or SILAC data
label <- "LF"   # "LF" or "SILAC"

# Input files
report_file <- "report.parquet"
sample_mapping_file <- "sample_mapping.csv"
protein_annotations_file <- "report.protein_description.tsv.gz"

# Optional filtering settings
# proteotypic_only = TRUE keeps only peptides uniquely assigned to one protein
proteotypic_only <- FALSE

# first_pass = TRUE additionally applies DIA-NN global FDR filters
first_pass <- FALSE

library(arrow)
library(data.table)

# Load only the columns needed for peptide quantification
# This is much faster and uses less memory than loading the entire report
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

# Load sample metadata containing Sample, Condition and Replicate information
sample_mapping <- fread(sample_mapping_file)

# Attach experimental annotations to every DIA-NN identification
report <- merge(report, sample_mapping, by = "Run", all.x = TRUE)

# Check before removal
message("Samples before removing DMSO R2:")
print(unique(report[, .(Sample, Condition, Replicate)]))

# Completely remove the problematic DMSO replicate
# All precursor measurements from this run are discarded
report <- report[!(Condition == "DMSO" & Replicate == "R2")]

# Verify removal
message("Samples after removing DMSO R2:")
print(unique(report[, .(Sample, Condition, Replicate)]))

# Safety check: stop execution if DMSO R2 is still present
if (report[Condition == "DMSO" & Replicate == "R2", .N] > 0) {
  stop("DMSO R2 was NOT removed.")
}

# Optionally keep only proteotypic peptides
# These are peptides mapping uniquely to a single protein group
if (proteotypic_only) {
  report <- report[Proteotypic == 1]
}

# Apply DIA-NN quality filters
# Removes low-confidence precursor identifications
report <- report[
  Q.Value <= 0.01 &
    PG.Q.Value <= 0.05 &
    Lib.Q.Value <= 0.01 &
    Lib.PG.Q.Value <= 0.01 &
    Quantity.Quality >= 0.2 &
    Channel.Q.Value <= 0.2
]

# Optional stricter global FDR filtering
if (first_pass) {
  report <- report[
    Global.Q.Value <= 0.01 &
      Global.PG.Q.Value <= 0.01
  ]
}

# SILAC datasets require a valid isotope channel assignment
if (label == "SILAC") {
  report <- report[Channel != ""]
}

# Remove missing or zero precursor intensities
# log2 transformations later would fail on zero values
report <- report[
  !is.na(Precursor.Normalised) &
    Precursor.Normalised > 0
]

if (label == "LF") {

  # Collapse multiple precursor ions belonging to the same peptide
  # into a single peptide-level quantity for each run
  peptides <- report[
    ,
    .(

      # Peptide abundance estimated as the median precursor signal
      # calculated on the log scale and converted back
      Peptide_LFQ = 2^median(log2(Precursor.Normalised), na.rm = TRUE),

      # Total signal from all precursor ions assigned to the peptide
      Peptide_Intensity = sum(Precursor.Normalised, na.rm = TRUE),

      # Number of precursor ions contributing to this peptide estimate
      N_precursors = .N,

      # Number of those precursors that are proteotypic
      N_precursors_proteotypic = sum(Proteotypic, na.rm = TRUE)
    ),

    # Generate one row per peptide per run
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]
}

if (label == "SILAC") {

  # Calculate heavy-channel peptide quantities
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

  # Calculate light-channel peptide quantities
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

  # Combined heavy+light intensity information
  peptide_int <- report[
    ,
    .(
      Peptide_Intensity = sum(Precursor.Normalised, na.rm = TRUE),
      N_precursors = .N,
      N_precursors_proteotypic = sum(Proteotypic, na.rm = TRUE)
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]

  # Reshape data so H and L precursor intensities appear side-by-side
  SILAC <- dcast(
    report,
    Precursor.Id + Protein.Group + Stripped.Sequence + Run ~ Channel,
    value.var = "Precursor.Normalised"
  )

  # Calculate precursor-level heavy/light ratios
  SILAC[, precursor_log2_HL_ratio := log2(H / L)]

  # Summarise precursor ratios into peptide-level ratios
  SILAC <- SILAC[
    !is.na(precursor_log2_HL_ratio) &
      is.finite(precursor_log2_HL_ratio),

    .(

      # Robust peptide ratio estimate
      log2_HL_ratio = median(precursor_log2_HL_ratio, na.rm = TRUE),

      # Number of precursor ratios supporting this peptide ratio
      N_ratios = .N
    ),
    by = .(Protein.Group, Stripped.Sequence, Run)
  ]

  # Merge all SILAC-derived peptide metrics together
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

# Add sample annotations back to peptide table
# (Condition, Replicate, Sample names)
peptides <- merge(peptides, sample_mapping, by = "Run", all.x = TRUE)

# Final check at peptide level
message("Samples in final peptide table:")
print(unique(peptides[, .(Sample, Condition, Replicate)]))

# Ensure removed replicate has not reappeared
if (peptides[Condition == "DMSO" & Replicate == "R2", .N] > 0) {
  stop("DMSO R2 is still present in peptides.")
}

# Load protein annotation file
protein_annotations <- fread(protein_annotations_file)

# Split protein groups such as:
# "P12345;Q67890"
# into separate rows so each protein ID can be annotated
pg_map <- peptides[
  ,
  .(Protein.Id = unlist(strsplit(Protein.Group, ";"))),
  by = Protein.Group
]

# Attach gene names and protein descriptions
pg_map <- merge(pg_map, protein_annotations, by = "Protein.Id", all.x = TRUE)

# Re-collapse annotations back to protein-group level
pg_map <- pg_map[
  ,
  .(
    Genes = paste(unique(na.omit(Gene)), collapse = ";"),

    # Remove DIA-NN "Isoform X of" prefixes
    Protein_names = paste(
      unique(na.omit(gsub("^Isoform \\d+ of ", "", Description))),
      collapse = ";"
    )
  ),
  by = Protein.Group
]

# Add annotations to peptide table
peptides <- merge(peptides, pg_map, by = "Protein.Group", all.x = TRUE)

# Standardise column names
setnames(peptides, "Protein.Group", "Protein_group")
setnames(peptides, "Stripped.Sequence", "Peptide_sequence")