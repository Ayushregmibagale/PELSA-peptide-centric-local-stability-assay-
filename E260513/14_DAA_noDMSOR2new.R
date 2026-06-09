#### 01_make_limma_files.R ####

library(data.table)
library(limma)

# Set random seed for reproducibility
set.seed(123)

# Create output directory if it does not already exist
output_dir <- "DAA"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Helper function to build output file paths
out_file <- function(filename) file.path(output_dir, filename)

# Define control and treatment conditions for LIMMA comparisons
control_condition    <- "DMSO"
treatment_conditions <- c("Dasatinib")

# Preferred order for factor levels
preferred_cond_order <- c("DMSO", "Dasatinib")

# Load peptide-level quantification table
DT <- fread("peptide_quant_noDMSOR2.csv.gz")

# Standardise protein description column name
if ("Protein_names" %in% names(DT) & !"Protein_description" %in% names(DT)) {
  setnames(DT, "Protein_names", "Protein_description")
}

# Standardise peptide sequence column name
if ("Stripped.Sequence" %in% names(DT) & !"Peptide_sequence" %in% names(DT)) {
  setnames(DT, "Stripped.Sequence", "Peptide_sequence")
}

# Standardise LFQ column name
if ("Peptide_LFQ" %in% names(DT)) {
  setnames(DT, "Peptide_LFQ", "LFQ")
}

# Stop if no LFQ column exists
if (!("LFQ" %in% names(DT))) stop("No LFQ column found.")

# Remove missing or zero LFQ values
DT <- DT[!is.na(LFQ) & LFQ > 0]

# Ensure peptide sequence information exists
if (!("Peptide_sequence" %in% names(DT))) {
  stop("Peptide sequence column not found.")
}

# Identify columns that should be stored as character
char_cols <- intersect(
  c("Run", "Sample", "Condition", "Replicate",
    "Peptide_sequence", "Protein_group", "Genes", "Protein_description"),
  names(DT)
)

# Convert selected columns to character type # cc stands for "character column"
for (cc in char_cols) {
  DT[, (cc) := as.character(get(cc))]
}

# Calculate log2-transformed peptide abundances
DT[, log2_quant := log2(LFQ)]

# Columns containing peptide annotations
ann_cols <- intersect(
  c("Peptide_sequence", "Protein_group", "Genes", "Protein_description"),
  names(DT)
)

# Create unique annotation table
DT_ann <- unique(DT[, ..ann_cols])

#The .. tells the DT to look for the variable ann_cols in the parent environment, 
# rather than as a column name in DT. This way we can select only the annotation columns without hardcoding their names.


# Collapse any duplicated peptide/sample entries by averaging LFQ values
DT <- DT[
  ,
  .(
    log2_quant = mean(log2_quant, na.rm = TRUE),
    LFQ        = mean(LFQ, na.rm = TRUE)
  ),
  by = .(Peptide_sequence, Sample, Condition, Replicate)
]

# Reattach annotation information after aggregation
DT <- merge(DT, DT_ann, by = "Peptide_sequence", all.x = TRUE)

# Determine which conditions are actually present
present_conds <- unique(DT$Condition)

# Put conditions into preferred order if possible
cond_levels <- c(
  intersect(preferred_cond_order, present_conds),
  setdiff(present_conds, preferred_cond_order)
)

# Convert Condition into an ordered factor
DT[, Condition := factor(Condition, levels = cond_levels)]

# Helper function to safely calculate -log10(p)
# Prevents Inf values when p = 0
neglog10_safe <- function(p) {
  p2 <- p
  p2[p2 == 0] <- .Machine$double.xmin
  -log10(p2)
}

# Function to perform a single LIMMA contrast
run_one_contrast <- function(DT_all, control_condition, treatment_condition) {

  # Create contrast name
  contrast_name <- paste0(treatment_condition, "_vs_", control_condition)

  # Keep only samples from the control and treatment being compared
  DT_sub <- copy(
    DT_all[
      as.character(Condition) %in% c(control_condition, treatment_condition)
    ]
  )

  # Convert long-format data into peptide x sample matrix
  wDT <- dcast(
    DT_sub,
    Peptide_sequence ~ Sample,
    value.var = "log2_quant",
    fun.aggregate = mean,
    fill = NA_real_
  )

  # Remove peptides with any missing values across samples
  wDT <- wDT[complete.cases(wDT)]

  # Need at least 2 peptides for LIMMA
  if (nrow(wDT) < 2) {
    warning("Too few peptides for ", contrast_name)
    return(NULL)
  }

  # Create sample annotation table
  sample_map <- unique(DT_sub[, .(Sample, Condition)])

  # Build design matrix without intercept
  design <- model.matrix(~0 + Condition, data = sample_map)

  # Clean column names
  colnames(design) <- gsub("^Condition", "", colnames(design))
  rownames(design) <- sample_map$Sample

  # Ensure sample columns match design matrix order
  setcolorder(wDT, c("Peptide_sequence", rownames(design)))

  # Convert abundance values into numeric matrix
  mat <- as.matrix(wDT[, -1, with = FALSE])

  # Use peptide sequences as row names
  rownames(mat) <- wDT$Peptide_sequence

  # Fit linear model to every peptide
  fit <- lmFit(mat, design)

  # Define desired contrast (Treatment - Control)
  cont_formula <- paste0(treatment_condition, " - ", control_condition)

  # Build contrast matrix
  cont.matrix <- makeContrasts(
    contrasts = cont_formula,
    levels = design
  )

  # Name the contrast
  colnames(cont.matrix) <- contrast_name

  # Apply contrast
  fit2 <- contrasts.fit(fit, cont.matrix)

  # Apply empirical Bayes moderation
  fit2 <- eBayes(fit2)

  # Extract all peptide statistics
  tt <- topTable(
    fit2,
    coef = contrast_name,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )

  # Convert results to data.table
  results <- as.data.table(tt, keep.rownames = "Peptide_sequence")

  # Retrieve peptide annotation information
  ann <- unique(
    DT_sub[, .(
      Peptide_sequence,
      Protein_group,
      Genes,
      Protein_description
    )]
  )

  # Merge annotations into LIMMA results
  results <- merge(results, ann, by = "Peptide_sequence", all.x = TRUE)

  # Add volcano-plot-friendly statistics
  results[, neglog10_P := neglog10_safe(P.Value)]

  # Store contrast metadata
  results[, Contrast := contrast_name]
  results[, Treatment := treatment_condition]
  results[, Control := control_condition]

  # Save individual contrast result file
  fwrite(
    results,
    out_file(paste0("LIMMA_results_", contrast_name, "_peptide_noDMSOR2.csv.gz"))
  )

  # Print confirmation message
  message("Saved LIMMA file: ", out_file(paste0("LIMMA_results_", contrast_name, "_peptide.csv.gz")))

  return(results)
}

# Determine available conditions in dataset
available_conds <- unique(as.character(DT$Condition))

# Ensure control condition exists
if (!(control_condition %in% available_conds)) {
  stop("Control condition missing.")
}

# Keep only treatment conditions that are actually present
treatment_conditions_present <- intersect(treatment_conditions, available_conds)

# Run LIMMA for each treatment vs control comparison
all_results <- lapply(
  treatment_conditions_present,
  function(trt) {
    run_one_contrast(
      DT_all = DT,
      control_condition = control_condition,
      treatment_condition = trt
    )
  }
)

# Remove failed comparisons
all_results <- Filter(Negate(is.null), all_results)

# Combine all contrast results into a single file
if (length(all_results) > 0) {
  combined_results <- rbindlist(all_results, fill = TRUE)

  fwrite(
    combined_results,
    out_file("LIMMA_results_ALL_contrasts_peptide_noDMSOR2.csv.gz")
  )

  message("Saved combined LIMMA file.")
}