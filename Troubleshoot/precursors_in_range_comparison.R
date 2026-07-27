##########################################################################

# Quantify "precursors in range" across all runs and relate it to actual
# precursor IDs (identification efficiency).
#
# DEFINITION USED HERE (edit if this doesn't match what you mean):
# "Precursors in range" = the number of precursors in the predicted
# spectral library (report-lib.parquet) whose m/z falls within the m/z
# range actually COVERED by a given run - i.e. the theoretical search
# space that was reachable for that run, not the number that were
# actually identified.
#
# "Precursor IDs" = the number of precursors actually identified in
# that run (unique Precursor.Id in the main report.parquet, or
# Precursors.Identified from report.stats.tsv if you'd rather use that).
#
# Identification_efficiency = Precursor_IDs / Precursors_in_range, per
# run - this is what's compared across runs and between datasets.
#
# WITHOUT a library file, this script still runs: it falls back to
# using the OBSERVED m/z range per run (min/max of identified
# Precursor.Mz) and just reports precursor ID counts and per-run m/z
# range, skipping the "in range" library-based calculation with a
# clear message.
##########################################################################

# Configuration ------------------------------------------------------------

# Main precursor-level reports (used for actual precursor IDs + m/z)
file_E260706_report <- "E260706_report.parquet"
file_E260718_report <- "E260718_report.parquet"
file_Savitski_report <- "Savitski_report.parquet"

# Predicted/empirical spectral library (used for the theoretical
# "precursors in range" calculation). Set any of these to NA to skip
# the library-based calculation for that dataset (falls back to
# observed-range-only mode). If all three datasets actually share ONE
# library file, point all three at the same path.
file_E260706_library <- "report-lib.parquet"
file_E260718_library <- "report-lib.parquet"
file_Savitski_library <- "report-lib.parquet"

output_dir <- "precursors_in_range_comparison"

dataset_order <- c("Savitski", "E260706", "E260718")

# ---- COLUMN MAPPING: EDIT TO MATCH YOUR SCHEMA -------------------------
report_column_map <- c(
  Run             = "Run",
  Protein_group   = "Protein.Group",
  Precursor_id    = "Precursor.Id",
  Precursor_mz    = "Precursor.Mz",
  Precursor_charge = "Precursor.Charge"
)

# Spectral libraries commonly use CamelCase-without-dots column names
# (different convention from the main report) - edit if yours differ.
library_column_map <- c(
  Precursor_id  = "PrecursorId",
  Precursor_mz  = "PrecursorMz",
  Protein_group = "ProteinGroup"
)

# Load libraries ------------------------------------------------------------

if (!requireNamespace("arrow", quietly = TRUE)) {
  stop(
    "The 'arrow' package is required to read .parquet files. ",
    "Install it with install.packages('arrow') before running this script."
  )
}

library(data.table)
library(ggplot2)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Helper: rename columns per a map, keeping only what's found -------------

apply_column_map <- function(dt, column_map) {

  for (canonical_name in names(column_map)) {

    original_name <- column_map[[canonical_name]]

    if (
      original_name %in% names(dt) &&
        !canonical_name %in% names(dt) &&
        original_name != canonical_name
    ) {
      setnames(dt, original_name, canonical_name)
    }
  }

  dt
}

save_plot <- function(plot_object, filename, width = 9, height = 6) {
  ggsave(
    filename = file.path(output_dir, filename),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

# Read a main report ---------------------------------------------------

read_report <- function(file_path, dataset_name, column_map) {

  message("Reading ", dataset_name, " report from ", file_path, "...")

  dt <- as.data.table(arrow::read_parquet(file_path))
  dt <- apply_column_map(dt, column_map)

  required <- c("Run", "Precursor_id", "Precursor_mz")
  missing_columns <- setdiff(required, names(dt))

  if (length(missing_columns) > 0) {
    stop(
      dataset_name,
      " report is missing required columns after applying report_column_map: ",
      paste(missing_columns, collapse = ", "),
      ". Columns actually present: ",
      paste(names(dt), collapse = ", "),
      ". Edit report_column_map at the top of this script."
    )
  }

  keep_columns <- intersect(
    c("Run", "Protein_group", "Precursor_id", "Precursor_mz", "Precursor_charge"),
    names(dt)
  )

  dt <- dt[, ..keep_columns]
  dt[, Dataset := dataset_name]
  dt[, Precursor_mz := as.numeric(Precursor_mz)]
  dt
}

# Read a spectral library, if available ---------------------------------

read_library <- function(file_path, dataset_name, column_map) {

  if (is.na(file_path) || !nzchar(file_path) || !file.exists(file_path)) {
    message(
      "  No library file available for ",
      dataset_name,
      " (looked for: ",
      file_path,
      "). This dataset will use OBSERVED m/z range only, without a ",
      "theoretical precursors-in-range calculation."
    )
    return(NULL)
  }

  message("  Reading spectral library for ", dataset_name, " from ", file_path, "...")

  dt <- as.data.table(arrow::read_parquet(file_path))
  dt <- apply_column_map(dt, column_map)

  if (!"Precursor_mz" %in% names(dt)) {
    message(
      "  Library file for ",
      dataset_name,
      " is missing a Precursor_mz column after applying library_column_map ",
      "(columns present: ",
      paste(names(dt), collapse = ", "),
      "). Skipping library-based calculation for this dataset."
    )
    return(NULL)
  }

  unique(dt[, .(Precursor_mz = as.numeric(Precursor_mz))])
}

# Read datasets -------------------------------------------------------

reports <- list(
  Savitski = read_report(file_Savitski_report, "Savitski", report_column_map),
  E260706  = read_report(file_E260706_report, "E260706", report_column_map),
  E260718  = read_report(file_E260718_report, "E260718", report_column_map)
)

libraries <- list(
  Savitski = read_library(file_Savitski_library, "Savitski", library_column_map),
  E260706  = read_library(file_E260706_library, "E260706", library_column_map),
  E260718  = read_library(file_E260718_library, "E260718", library_column_map)
)

all_reports <- rbindlist(reports, use.names = TRUE, fill = TRUE)

# Per-run summary --------------------------------------------------------

message("Calculating per-run precursor IDs and observed m/z range...")

run_summary <- all_reports[
  ,
  .(
    N_precursor_ids = uniqueN(Precursor_id),
    Min_mz_observed = min(Precursor_mz, na.rm = TRUE),
    Max_mz_observed = max(Precursor_mz, na.rm = TRUE)
  ),
  by = .(Dataset, Run)
]

# Add library-based "precursors in range" per run, if a library exists
# for that dataset - the covered range is taken as this run's own
# observed min/max Precursor.Mz (the widest range we can empirically
# confirm was reachable in that specific run) --------------------------

run_summary[
  ,
  N_precursors_in_range := {

    result <- rep(NA_real_, .N)

    for (i in seq_len(.N)) {

      dataset_name <- Dataset[i]
      library_dt <- libraries[[dataset_name]]

      if (!is.null(library_dt)) {
        result[i] <- library_dt[
          Precursor_mz >= Min_mz_observed[i] &
            Precursor_mz <= Max_mz_observed[i],
          .N
        ]
      }
    }

    result
  }
]

run_summary[
  ,
  Identification_efficiency_percent :=
    100 * N_precursor_ids / N_precursors_in_range
]

run_summary[
  ,
  Dataset_order := match(Dataset, dataset_order)
]

setorder(run_summary, Dataset_order, Run, na.last = TRUE)

run_summary[, Dataset_order := NULL]

fwrite(run_summary, file.path(output_dir, "precursors_in_range_per_run.csv"))
print(run_summary)

# Dataset-level summary ---------------------------------------------------

dataset_summary <- run_summary[
  ,
  .(
    N_runs = .N,
    Median_precursor_ids = median(N_precursor_ids, na.rm = TRUE),
    Median_precursors_in_range = median(N_precursors_in_range, na.rm = TRUE),
    Median_identification_efficiency_percent = median(Identification_efficiency_percent, na.rm = TRUE)
  ),
  by = Dataset
]

dataset_summary[, Dataset_order := match(Dataset, dataset_order)]
setorder(dataset_summary, Dataset_order, na.last = TRUE)
dataset_summary[, Dataset_order := NULL]

fwrite(dataset_summary, file.path(output_dir, "precursors_in_range_dataset_summary.csv"))
print(dataset_summary)

# Statistical comparison across datasets -----------------------------------

if (any(!is.na(run_summary$Identification_efficiency_percent))) {

  message("Running Kruskal-Wallis test on identification efficiency across datasets...")

  efficiency_test_data <- run_summary[!is.na(Identification_efficiency_percent)]

  if (uniqueN(efficiency_test_data$Dataset) >= 2 && nrow(efficiency_test_data) >= 3) {

    efficiency_test <- kruskal.test(
      Identification_efficiency_percent ~ Dataset,
      data = efficiency_test_data
    )

    cat(
      "\nKruskal-Wallis p-value for identification efficiency across datasets: ",
      signif(efficiency_test$p.value, 3),
      "\n"
    )
  }
}

##########################################################################
# Plots
##########################################################################

p_precursor_ids <- ggplot(
  run_summary,
  aes(x = Dataset, y = N_precursor_ids)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.6) +
  labs(title = "Precursor IDs per run", x = NULL, y = "Number of precursor IDs") +
  theme_classic(base_size = 12)

save_plot(p_precursor_ids, "01_precursor_ids_per_run.png")

if (any(!is.na(run_summary$N_precursors_in_range))) {

  p_in_range <- ggplot(
    run_summary[!is.na(N_precursors_in_range)],
    aes(x = Dataset, y = N_precursors_in_range)
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.6) +
    labs(
      title = "Precursors in range per run",
      subtitle = "Library precursors whose m/z falls within that run's observed m/z range",
      x = NULL,
      y = "Precursors in range"
    ) +
    theme_classic(base_size = 12)

  save_plot(p_in_range, "02_precursors_in_range_per_run.png")

  p_efficiency <- ggplot(
    run_summary[!is.na(Identification_efficiency_percent)],
    aes(x = Dataset, y = Identification_efficiency_percent)
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.6) +
    labs(
      title = "Identification efficiency (Precursor IDs / Precursors in range)",
      x = NULL,
      y = "Identification efficiency (%)"
    ) +
    theme_classic(base_size = 12)

  save_plot(p_efficiency, "03_identification_efficiency.png")
}

# Final console summary --------------------------------------------------

cat("\n============================================================\n")
cat("Precursors-in-range vs precursor IDs comparison completed\n")
cat("============================================================\n\n")
cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")
cat("1. precursors_in_range_per_run.csv        - per-run IDs, in-range count, efficiency\n")
cat("2. precursors_in_range_dataset_summary.csv - per-dataset medians\n")
cat(
  "\nIf N_precursors_in_range is NA for a dataset, no library file was\n",
  "found/matched for it - only the observed precursor ID counts and m/z\n",
  "range are available for that dataset (see the messages printed above).\n"
)