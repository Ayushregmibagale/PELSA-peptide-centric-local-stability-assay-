#### 01_make_limma_files.R ####

library(data.table)
library(limma)

set.seed(123)

output_dir <- "DAA"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

out_file <- function(filename) file.path(output_dir, filename)

control_condition    <- "DMSO"
treatment_conditions <- c("Dasatinib")
preferred_cond_order <- c("DMSO", "Dasatinib")

DT <- fread("peptide_quant_noDMSOR2.csv.gz")

if ("Protein.Group" %in% names(DT) & !"Protein_group" %in% names(DT)) {
  setnames(DT, "Protein.Group", "Protein_group")
}

if ("Protein_names" %in% names(DT) & !"Protein_description" %in% names(DT)) {
  setnames(DT, "Protein_names", "Protein_description")
}

if ("Stripped.Sequence" %in% names(DT) & !"Peptide_sequence" %in% names(DT)) {
  setnames(DT, "Stripped.Sequence", "Peptide_sequence")
}

if ("Peptide_LFQ" %in% names(DT)) {
  setnames(DT, "Peptide_LFQ", "LFQ")
}

if (!("LFQ" %in% names(DT))) stop("No LFQ column found.")

DT <- DT[!is.na(LFQ) & LFQ > 0]

if (!("Peptide_sequence" %in% names(DT))) {
  stop("Peptide sequence column not found.")
}

char_cols <- intersect(
  c("Run", "Sample", "Condition", "Replicate",
    "Peptide_sequence", "Protein_group", "Genes", "Protein_description"),
  names(DT)
)

for (cc in char_cols) {
  DT[, (cc) := as.character(get(cc))]
}

DT[, log2_quant := log2(LFQ)]

ann_cols <- intersect(
  c("Peptide_sequence", "Protein_group", "Genes", "Protein_description"),
  names(DT)
)

DT_ann <- unique(DT[, ..ann_cols])

DT <- DT[
  ,
  .(
    log2_quant = mean(log2_quant, na.rm = TRUE),
    LFQ        = mean(LFQ, na.rm = TRUE)
  ),
  by = .(Peptide_sequence, Sample, Condition, Replicate)
]

DT <- merge(DT, DT_ann, by = "Peptide_sequence", all.x = TRUE)

present_conds <- unique(DT$Condition)

cond_levels <- c(
  intersect(preferred_cond_order, present_conds),
  setdiff(present_conds, preferred_cond_order)
)

DT[, Condition := factor(Condition, levels = cond_levels)]

neglog10_safe <- function(p) {
  p2 <- p
  p2[p2 == 0] <- .Machine$double.xmin
  -log10(p2)
}

run_one_contrast <- function(DT_all, control_condition, treatment_condition) {

  contrast_name <- paste0(treatment_condition, "_vs_", control_condition)

  DT_sub <- copy(
    DT_all[
      as.character(Condition) %in% c(control_condition, treatment_condition)
    ]
  )

  wDT <- dcast(
    DT_sub,
    Peptide_sequence ~ Sample,
    value.var = "log2_quant",
    fun.aggregate = mean,
    fill = NA_real_
  )

  wDT <- wDT[complete.cases(wDT)]

  if (nrow(wDT) < 2) {
    warning("Too few peptides for ", contrast_name)
    return(NULL)
  }

  sample_map <- unique(DT_sub[, .(Sample, Condition)])

  design <- model.matrix(~0 + Condition, data = sample_map)

  colnames(design) <- gsub("^Condition", "", colnames(design))
  rownames(design) <- sample_map$Sample

  setcolorder(wDT, c("Peptide_sequence", rownames(design)))

  mat <- as.matrix(wDT[, -1, with = FALSE])
  rownames(mat) <- wDT$Peptide_sequence

  fit <- lmFit(mat, design)

  cont_formula <- paste0(treatment_condition, " - ", control_condition)

  cont.matrix <- makeContrasts(
    contrasts = cont_formula,
    levels = design
  )

  colnames(cont.matrix) <- contrast_name

  fit2 <- contrasts.fit(fit, cont.matrix)
  fit2 <- eBayes(fit2)

  tt <- topTable(
    fit2,
    coef = contrast_name,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )

  results <- as.data.table(tt, keep.rownames = "Peptide_sequence")

  ann <- unique(
    DT_sub[, .(
      Peptide_sequence,
      Protein_group,
      Genes,
      Protein_description
    )]
  )

  results <- merge(results, ann, by = "Peptide_sequence", all.x = TRUE)

  results[, neglog10_P := neglog10_safe(P.Value)]
  results[, Contrast := contrast_name]
  results[, Treatment := treatment_condition]
  results[, Control := control_condition]

  fwrite(
    results,
    out_file(paste0("LIMMA_results_", contrast_name, "_peptide_noDMSOR2.csv.gz"))
  )

  message("Saved LIMMA file: ", out_file(paste0("LIMMA_results_", contrast_name, "_peptide.csv.gz")))

  return(results)
}

available_conds <- unique(as.character(DT$Condition))

if (!(control_condition %in% available_conds)) {
  stop("Control condition missing.")
}

treatment_conditions_present <- intersect(treatment_conditions, available_conds)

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

all_results <- Filter(Negate(is.null), all_results)

if (length(all_results) > 0) {
  combined_results <- rbindlist(all_results, fill = TRUE)

  fwrite(
    combined_results,
    out_file("LIMMA_results_ALL_contrasts_peptide_noDMSOR2.csv.gz")
  )

  message("Saved combined LIMMA file.")
}