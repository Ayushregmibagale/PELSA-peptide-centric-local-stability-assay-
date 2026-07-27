##########################################################################

# Break down Savitski peptides MISSING from each test dataset by
# intensity, charge, and protein - to see whether losses are mostly
# low-abundance / stochastic, or systematic (concentrated on specific
# proteins or charge states regardless of abundance).
#
# This reuses outputs already produced by:
# - peptide_dataset_comparison.R        (peptide_dataset_summary.csv,
#   Savitski_peptides_missing_from_<dataset>.csv)
# - Precursor_charge_comparison.R       (precursor_presence_matrix.csv)
#   - OPTIONAL: only needed for the charge-state breakdown. If it isn't
#     found, the charge section is skipped with a message and the rest
#     of the script still runs.
#
# Core logic:
# - INTENSITY: compare Median_peptide_intensity of Missing vs Detected
#   Savitski peptides, and the missing RATE by intensity decile. A
#   missing rate that drops steadily as intensity increases points to
#   stochastic, sensitivity-limited loss.
# - PROTEIN: for proteins with >=2 Savitski peptides, compare the
#   OBSERVED number of proteins that lost ALL their peptides against
#   the EXPECTED number under a null of independent, intensity-blind
#   random dropout at the dataset's overall missing rate. Observed >>
#   Expected is evidence of protein-level systematic loss.
# - CHARGE: compare charge-state composition (number of charge states,
#   presence of charge 1 / charge >=4) between Missing and Detected
#   peptides.
##########################################################################

# Configuration ------------------------------------------------------------

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_path <- sub(file_arg, "", cmd_args[grep(file_arg, cmd_args)])

  if (length(script_path) > 0) {
    return(dirname(normalizePath(script_path[1], winslash = "/", mustWork = FALSE)))
  }

  frame_files <- vapply(
    sys.frames(),
    function(x) {
      if (!is.null(x$ofile)) x$ofile else NA_character_
    },
    character(1)
  )

  frame_files <- frame_files[!is.na(frame_files) & nzchar(frame_files)]

  if (length(frame_files) > 0) {
    return(dirname(normalizePath(frame_files[length(frame_files)], winslash = "/", mustWork = FALSE)))
  }

  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

resolve_first_existing <- function(paths) {
  existing <- paths[file.exists(paths)]

  if (length(existing) > 0) {
    return(existing[1])
  }

  paths[1]
}

script_dir <- get_script_dir()

peptide_dataset_summary_path <- resolve_first_existing(c(
  file.path("peptide_dataset_comparison", "peptide_dataset_summary.csv"),
  file.path(script_dir, "peptide_dataset_comparison", "peptide_dataset_summary.csv")
))

missing_peptides_dir <- resolve_first_existing(c(
  "peptide_dataset_comparison",
  file.path(script_dir, "peptide_dataset_comparison")
))

# Optional - set to NA or a nonexistent path to skip the charge section
precursor_presence_matrix_path <- resolve_first_existing(c(
  file.path("precursor_dataset_comparison", "precursor_presence_matrix.csv"),
  file.path(script_dir, "precursor_dataset_comparison", "precursor_presence_matrix.csv")
))

test_datasets <- c("E260706", "E260718")

output_dir <- file.path(script_dir, "missing_peptide_breakdown")

# Number of intensity bins (quantile-based, on Savitski's own peptide
# intensity distribution) used for the missing-rate-by-abundance plot
n_intensity_bins <- 5

# Load libraries ------------------------------------------------------------

library(data.table)
library(ggplot2)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Helper functions -----------------------------------------------------------

safe_median <- function(x) {

  x <- x[
    !is.na(x) &
      is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.double(median(x))
}

save_plot <- function(
    plot_object,
    filename,
    width = 9,
    height = 6
) {

  ggsave(
    filename = file.path(
      output_dir,
      filename
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

# Load Savitski peptide-level reference table --------------------------------

if (!file.exists(peptide_dataset_summary_path)) {
  stop(
    "Could not find ",
    peptide_dataset_summary_path,
    ". Run peptide_dataset_comparison.R first, or edit ",
    "peptide_dataset_summary_path at the top of this script."
  )
}

peptide_dataset_summary <- fread(peptide_dataset_summary_path)

savitski_peptides <- peptide_dataset_summary[
  Dataset == "Savitski"
]

if (nrow(savitski_peptides) == 0) {
  stop(
    "No rows with Dataset == 'Savitski' found in ",
    peptide_dataset_summary_path,
    ". Check that file is the correct peptide_dataset_summary.csv."
  )
}

message(
  "Loaded ",
  nrow(savitski_peptides),
  " Savitski peptides as the reference set."
)

# Intensity bins on Savitski's own distribution (shared across test
# datasets, so missing-rate-by-bin is directly comparable between them) --

savitski_peptides[
  ,
  Log2_intensity := log2(Median_peptide_intensity)
]

intensity_breaks <- quantile(
  savitski_peptides$Log2_intensity,
  probs = seq(0, 1, length.out = n_intensity_bins + 1),
  na.rm = TRUE
)

intensity_breaks[1] <- -Inf
intensity_breaks[length(intensity_breaks)] <- Inf

savitski_peptides[
  ,
  Intensity_bin := cut(
    Log2_intensity,
    breaks = unique(intensity_breaks),
    labels = FALSE,
    include.lowest = TRUE
  )
]

savitski_peptides[
  ,
  Intensity_bin_label := paste0(
    "Q",
    Intensity_bin,
    " (",
    ifelse(Intensity_bin == 1, "lowest", ifelse(Intensity_bin == max(Intensity_bin, na.rm = TRUE), "highest", "mid")),
    ")"
  )
]

##########################################################################
# Per-test-dataset breakdown
##########################################################################

intensity_comparison_all <- list()
intensity_bin_summary_all <- list()
protein_breakdown_all <- list()
protein_systematic_test_all <- list()
charge_comparison_all <- list()

# Load precursor charge info once, if available -----------------------------

charge_available <- file.exists(precursor_presence_matrix_path)

if (charge_available) {

  message(
    "Loading precursor presence matrix for charge breakdown from ",
    precursor_presence_matrix_path,
    "..."
  )

  precursor_presence <- fread(precursor_presence_matrix_path)

  if (!all(c("Precursor_key", "Peptide_key", "Savitski") %in% names(precursor_presence))) {
    message(
      "  precursor_presence_matrix.csv is missing expected columns ",
      "(Precursor_key, Peptide_key, Savitski). Skipping charge breakdown."
    )
    charge_available <- FALSE
  } else {

    savitski_precursors <- precursor_presence[Savitski == TRUE]

    # Precursor_key was built as Protein_group||Modified_sequence||Charge -
    # the charge is the token after the LAST "||" separator
    savitski_precursors[
      ,
      Charge := as.numeric(
        vapply(
          strsplit(Precursor_key, "\\|\\|"),
          function(parts) parts[length(parts)],
          character(1)
        )
      )
    ]

    peptide_charge_profile <- savitski_precursors[
      !is.na(Charge),
      .(
        N_charge_states = uniqueN(Charge),
        Min_charge = min(Charge),
        Max_charge = max(Charge),
        Has_charge_1 = any(Charge == 1),
        Has_charge_4plus = any(Charge >= 4)
      ),
      by = Peptide_key
    ]

    message(
      "  Charge profile available for ",
      nrow(peptide_charge_profile),
      " Savitski peptides (out of ",
      nrow(savitski_peptides),
      " in the peptide-level reference set)."
    )
  }

} else {
  message(
    "Precursor presence matrix not found at ",
    precursor_presence_matrix_path,
    " - skipping the charge-state breakdown. Run precursor_charge_comparison.R ",
    "first if you want that section."
  )
}

for (test_dataset in test_datasets) {

  message(
    "Processing ",
    test_dataset,
    "..."
  )

  missing_file <- file.path(
    missing_peptides_dir,
    paste0(
      "Savitski_peptides_missing_from_",
      test_dataset,
      ".csv"
    )
  )

  if (!file.exists(missing_file)) {
    message(
      "  Could not find ",
      missing_file,
      " - skipping ",
      test_dataset,
      "."
    )
    next
  }

  missing_peptides <- fread(missing_file)

  labeled_peptides <- copy(savitski_peptides)

  labeled_peptides[
    ,
    Status := fifelse(
      Peptide_key %in% missing_peptides$Peptide_key,
      "Missing",
      "Detected"
    )
  ]

  overall_missing_rate <- mean(labeled_peptides$Status == "Missing")

  message(
    "  ",
    test_dataset,
    ": ",
    sum(labeled_peptides$Status == "Missing"),
    " of ",
    nrow(labeled_peptides),
    " Savitski peptides missing (",
    round(100 * overall_missing_rate, 1),
    "%)."
  )

  ########################################################################
  # INTENSITY
  ########################################################################

  intensity_test <- suppressWarnings(
    wilcox.test(
      Log2_intensity ~ Status,
      data = labeled_peptides
    )
  )

  intensity_comparison_all[[test_dataset]] <- data.table(
    Dataset = test_dataset,
    N_missing = sum(labeled_peptides$Status == "Missing"),
    N_detected = sum(labeled_peptides$Status == "Detected"),
    Median_log2_intensity_missing = safe_median(
      labeled_peptides[Status == "Missing", Log2_intensity]
    ),
    Median_log2_intensity_detected = safe_median(
      labeled_peptides[Status == "Detected", Log2_intensity]
    ),
    Wilcoxon_p_value = intensity_test$p.value
  )

  intensity_bin_summary_all[[test_dataset]] <- labeled_peptides[
    !is.na(Intensity_bin),
    .(
      Dataset = test_dataset,
      N_total = .N,
      N_missing = sum(Status == "Missing"),
      Percent_missing = 100 * mean(Status == "Missing")
    ),
    by = .(Intensity_bin, Intensity_bin_label)
  ]

  ########################################################################
  # PROTEIN
  ########################################################################

  protein_summary <- labeled_peptides[
    ,
    .(
      N_peptides_total = .N,
      N_peptides_missing = sum(Status == "Missing"),
      Percent_missing = 100 * mean(Status == "Missing")
    ),
    by = Protein_group
  ]

  protein_summary[
    ,
    Dataset := test_dataset
  ]

  protein_summary[
    ,
    Fully_lost := N_peptides_missing == N_peptides_total
  ]

  protein_breakdown_all[[test_dataset]] <- protein_summary

  # Systematic-loss test: observed vs expected fully-lost proteins among
  # proteins with >=2 Savitski peptides, under a null of independent
  # random dropout at the overall missing rate (intensity-blind)

  multi_peptide_proteins <- protein_summary[N_peptides_total >= 2]

  observed_fully_lost <- sum(multi_peptide_proteins$Fully_lost)

  expected_fully_lost <- sum(
    overall_missing_rate ^ multi_peptide_proteins$N_peptides_total
  )

  protein_systematic_test_all[[test_dataset]] <- data.table(
    Dataset = test_dataset,
    Overall_missing_rate_percent = 100 * overall_missing_rate,
    N_multi_peptide_proteins = nrow(multi_peptide_proteins),
    Observed_fully_lost_proteins = observed_fully_lost,
    Expected_fully_lost_proteins = round(expected_fully_lost, 2),
    Observed_to_expected_ratio = ifelse(
      expected_fully_lost > 0,
      observed_fully_lost / expected_fully_lost,
      NA_real_
    ),
    Interpretation = ifelse(
      expected_fully_lost > 0 &&
        observed_fully_lost / expected_fully_lost > 2,
      "Observed fully-lost proteins far exceed random-dropout expectation - suggests systematic, protein-level loss",
      "Observed fully-lost proteins are broadly consistent with random, intensity-driven dropout"
    )
  )

  ########################################################################
  # CHARGE (optional)
  ########################################################################

  if (charge_available) {

    charge_labeled <- merge(
      labeled_peptides[, .(Peptide_key, Status)],
      peptide_charge_profile,
      by = "Peptide_key",
      all.x = FALSE
    )

    if (nrow(charge_labeled) > 0) {

      charge_comparison_all[[test_dataset]] <- charge_labeled[
        ,
        .(
          Dataset = test_dataset,
          N_peptides = .N,
          Median_N_charge_states = safe_median(N_charge_states),
          Percent_with_charge_1 = 100 * mean(Has_charge_1),
          Percent_with_charge_4plus = 100 * mean(Has_charge_4plus)
        ),
        by = Status
      ]
    }
  }
}

##########################################################################
# Combine and write outputs
##########################################################################

intensity_comparison <- rbindlist(intensity_comparison_all, use.names = TRUE, fill = TRUE)
fwrite(intensity_comparison, file.path(output_dir, "intensity_comparison.csv"))
print(intensity_comparison)

intensity_bin_summary <- rbindlist(intensity_bin_summary_all, use.names = TRUE, fill = TRUE)
fwrite(intensity_bin_summary, file.path(output_dir, "missing_rate_by_intensity_bin.csv"))

protein_breakdown <- rbindlist(protein_breakdown_all, use.names = TRUE, fill = TRUE)
fwrite(protein_breakdown, file.path(output_dir, "protein_level_breakdown.csv"))

protein_systematic_test <- rbindlist(protein_systematic_test_all, use.names = TRUE, fill = TRUE)
fwrite(protein_systematic_test, file.path(output_dir, "protein_systematic_loss_test.csv"))
print(protein_systematic_test)

if (length(charge_comparison_all) > 0) {
  charge_comparison <- rbindlist(charge_comparison_all, use.names = TRUE, fill = TRUE)
  fwrite(charge_comparison, file.path(output_dir, "charge_comparison.csv"))
  print(charge_comparison)
} else {
  charge_comparison <- data.table()
}

##########################################################################
# Plots
##########################################################################

# Plot 1: intensity distribution, Missing vs Detected, per test dataset ---

p_intensity_distribution <- ggplot(
  rbindlist(
    lapply(
      test_datasets,
      function(test_dataset) {

        missing_file <- file.path(
          missing_peptides_dir,
          paste0("Savitski_peptides_missing_from_", test_dataset, ".csv")
        )

        if (!file.exists(missing_file)) {
          return(NULL)
        }

        missing_peptides <- fread(missing_file)

        dt <- copy(savitski_peptides)
        dt[
          ,
          Status := fifelse(Peptide_key %in% missing_peptides$Peptide_key, "Missing", "Detected")
        ]
        dt[, Dataset := test_dataset]
        dt
      }
    ),
    use.names = TRUE,
    fill = TRUE
  ),
  aes(x = Status, y = Log2_intensity, fill = Status)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.15, size = 0.6) +
  facet_wrap(~Dataset) +
  labs(
    title = "Savitski peptide intensity: Missing vs Detected",
    x = NULL,
    y = "log2 median peptide intensity (Savitski)",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

save_plot(p_intensity_distribution, "01_intensity_missing_vs_detected.png")

# Plot 2: missing rate by intensity bin -------------------------------------

if (nrow(intensity_bin_summary) > 0) {

  p_missing_rate_by_bin <- ggplot(
    intensity_bin_summary,
    aes(x = reorder(Intensity_bin_label, Intensity_bin), y = Percent_missing, group = Dataset, linetype = Dataset)
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    labs(
      title = "Missing rate by Savitski intensity bin",
      subtitle = "A steadily declining line points to stochastic, abundance-driven loss",
      x = "Savitski intensity bin (low to high)",
      y = "Percent of Savitski peptides missing",
      linetype = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")

  save_plot(p_missing_rate_by_bin, "02_missing_rate_by_intensity_bin.png")
}

# Plot 3: protein-level percent missing distribution ------------------------

if (nrow(protein_breakdown) > 0) {

  p_protein_missing <- ggplot(
    protein_breakdown[N_peptides_total >= 2],
    aes(x = Percent_missing)
  ) +
    geom_histogram(binwidth = 10, boundary = 0) +
    facet_wrap(~Dataset) +
    labs(
      title = "Percent of Savitski peptides missing, per protein",
      subtitle = "Proteins with >=2 Savitski peptides only. A spike at 100% suggests systematic, protein-level loss.",
      x = "Percent of that protein's Savitski peptides missing",
      y = "Number of proteins"
    ) +
    theme_classic(base_size = 12)

  save_plot(p_protein_missing, "03_protein_percent_missing_distribution.png")
}

# Plot 4: charge composition, Missing vs Detected (only if available) ------

if (nrow(charge_comparison) > 0) {

  charge_long <- melt(
    charge_comparison,
    id.vars = c("Dataset", "Status"),
    measure.vars = c("Percent_with_charge_1", "Percent_with_charge_4plus"),
    variable.name = "Charge_category",
    value.name = "Percent"
  )

  p_charge_comparison <- ggplot(
    charge_long,
    aes(x = Status, y = Percent, fill = Status)
  ) +
    geom_col() +
    facet_grid(Charge_category ~ Dataset) +
    labs(
      title = "Charge-state composition: Missing vs Detected Savitski peptides",
      x = NULL,
      y = "Percent of peptides",
      fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none")

  save_plot(p_charge_comparison, "04_charge_composition_missing_vs_detected.png", width = 10, height = 7)
}

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("Missing-peptide breakdown (intensity / charge / protein) completed\n")
cat("============================================================\n")
cat("\n")

cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")

cat("Most important output files:\n")
cat("1. intensity_comparison.csv          - overall intensity: Missing vs Detected\n")
cat("2. missing_rate_by_intensity_bin.csv - missing rate across abundance bins\n")
cat("3. protein_level_breakdown.csv       - per-protein missing counts/percent\n")
cat("4. protein_systematic_loss_test.csv  - observed vs expected fully-lost proteins\n")
if (nrow(charge_comparison) > 0) {
  cat("5. charge_comparison.csv             - charge composition: Missing vs Detected\n")
}
cat("\n")

cat(
  "Read protein_systematic_loss_test.csv first: if\n",
  "Observed_to_expected_ratio is well above 1 (e.g. > 2), losses are not\n",
  "explained by low abundance alone - specific proteins are being lost\n",
  "wholesale, which points to a systematic cause (protein inference,\n",
  "database mismatch, digestion/PTM effects) rather than pure\n",
  "sensitivity-limited stochastic dropout.\n"
)