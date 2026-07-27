##########################################################################

# Compare TIC, MS2/precursor identification depth, and cycle depth across
# Savitski, E260706, E260718
#
# This reads DIA-NN's per-run "*.stats.tsv" companion file (one row per
# raw file / run). Its actual columns (confirmed from an uploaded file)
# do NOT include a raw TIC field, an MS2 scan count, or a cycle-time /
# RT-gradient field - those simply aren't part of this file format. The
# columns used here are the closest real equivalents DIA-NN provides:
#
# - MS1_signal / MS2_signal : MS1.Signal / MS2.Signal - total ion signal
#                              summed across the run. This is the TIC
#                              equivalent; DIA-NN does not separately
#                              report a field literally called "TIC".
# - Precursors_identified    : Precursors.Identified - number of
#                              precursors identified in the run. This is
#                              an identification-depth proxy for
#                              "MS2 count", NOT a raw MS2 spectrum count
#                              (DIA-NN's stats file doesn't report raw
#                              scan counts at all).
# - Proteins_identified      : Proteins.Identified
# - Cycle_depth              : FWHM.Scans - the average number of MS2
#                              data points sampled across a peak's FWHM.
#                              This is the standard DIA-NN QC metric for
#                              chromatographic sampling density / "cycle
#                              depth", used here because no separate
#                              cycle-time or RT-gradient column exists to
#                              derive one from directly.
# - Peak_width_RT            : FWHM.RT - peak width in RT units
# - Total_quantity           : Total.Quantity - summed precursor
#                              quantity for the run
#
# If your column names differ from these, edit column_map below - the
# script reports exactly which mapped columns it could not find in each
# file rather than failing outright.
##########################################################################

# Configuration ----------------------------------------------------------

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
project_root <- dirname(script_dir)
home_dir <- path.expand("~")

file_E260706_stats <- resolve_first_existing(c(
  "E260706_report.stats.tsv.gz",
  file.path(script_dir, "E260706_report.stats.tsv.gz"),
  file.path(project_root, "E260706", "report.stats.tsv.gz")
))

file_E260718_stats <- resolve_first_existing(c(
  "E260718_report.stats.tsv.gz",
  file.path(script_dir, "E260718_report.stats.tsv.gz"),
  file.path(project_root, "E260718", "report.stats.tsv.gz")
))

file_Savitski_stats <- resolve_first_existing(c(
  "Savitski_report.stats.tsv.gz",
  file.path(script_dir, "Savitski_report.stats.tsv.gz"),
  file.path(home_dir, "MS", "HT_PELSA_DASATINIB", "report.stats.tsv.gz")
))

output_dir <- file.path(script_dir, "tic_ms2_cycle_comparison")

dataset_order <- c(
  "Savitski",
  "E260706",
  "E260718"
)

# ---- COLUMN MAPPING: EDIT THIS TO MATCH YOUR stats FILE SCHEMA ---------
# Only "Run" is mandatory. Every other canonical name is optional - if a
# mapped column isn't found, that metric is simply skipped (with a
# message), rather than the whole script failing.
column_map <- c(
  Run                   = "File.Name",
  MS1_signal            = "MS1.Signal",
  MS2_signal            = "MS2.Signal",
  Precursors_identified = "Precursors.Identified",
  Proteins_identified   = "Proteins.Identified",
  Cycle_depth           = "FWHM.Scans",
  Peak_width_RT         = "FWHM.RT",
  Total_quantity        = "Total.Quantity"
)

# Load libraries ---------------------------------------------------------

library(data.table)
library(ggplot2)


dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Helper functions --------------------------------------------------------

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

safe_iqr <- function(x) {

  x <- x[
    !is.na(x) &
      is.finite(x)
  ]

  if (length(x) < 2) {
    return(NA_real_)
  }

  as.double(IQR(x))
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

# Read + standardise one stats file ---------------------------------------

read_and_standardise_stats <- function(
    file_path,
    dataset_name,
    column_map
) {

  if (!file.exists(file_path)) {
    warning(
      dataset_name,
      " stats file not found (looked for: ",
      file_path,
      "). Skipping this dataset - it will be excluded from all ",
      "downstream comparisons until this file is added."
    )
    return(NULL)
  }

  message(
    "Reading ",
    dataset_name,
    " stats file from ",
    file_path,
    "..."
  )

  dt <- fread(file_path)

  found_metrics <- character(0)
  missing_metrics <- character(0)

  for (canonical_name in names(column_map)) {

    original_name <- column_map[[canonical_name]]

    if (
      original_name %in% names(dt) &&
        !canonical_name %in% names(dt) &&
        original_name != canonical_name
    ) {
      setnames(
        dt,
        original_name,
        canonical_name
      )
    }

    if (canonical_name %in% names(dt)) {
      found_metrics <- c(found_metrics, canonical_name)
    } else {
      missing_metrics <- c(missing_metrics, canonical_name)
    }
  }

  if (!"Run" %in% found_metrics) {
    stop(
      dataset_name,
      " stats file is missing a Run column after applying column_map. ",
      "Columns actually present in this file: ",
      paste(names(dt), collapse = ", "),
      ". Edit column_map at the top of this script (the 'Run' entry) to match."
    )
  }

  if (length(missing_metrics) > 0) {
    message(
      "  Note: ",
      dataset_name,
      " is missing these mapped metrics and they will be skipped: ",
      paste(missing_metrics, collapse = ", ")
    )
  }

  keep_columns <- intersect(
    names(column_map),
    names(dt)
  )

  dt <- dt[
    ,
    ..keep_columns
  ]

  dt[
    ,
    Dataset := dataset_name
  ]

  dt
}

# Read datasets -------------------------------------------------------

E260706 <- read_and_standardise_stats(
  file_E260706_stats,
  "E260706",
  column_map
)

E260718 <- read_and_standardise_stats(
  file_E260718_stats,
  "E260718",
  column_map
)

Savitski <- read_and_standardise_stats(
  file_Savitski_stats,
  "Savitski",
  column_map
)

available_datasets <- list(
  E260706 = E260706,
  E260718 = E260718,
  Savitski = Savitski
)

available_datasets <- available_datasets[
  !vapply(available_datasets, is.null, logical(1))
]

if (length(available_datasets) == 0) {
  stop(
    "None of the three stats files were found. Check the file_*_stats ",
    "paths at the top of this script."
  )
}

if (length(available_datasets) < 3) {
  message(
    "Proceeding with ",
    length(available_datasets),
    " of 3 datasets available: ",
    paste(names(available_datasets), collapse = ", "),
    ". Comparisons that need a missing dataset (especially anything ",
    "versus Savitski) will be skipped or incomplete until it is added."
  )
}

# dataset_order is restricted to what's actually available, so
# downstream grouping/ordering doesn't reference missing datasets
dataset_order <- intersect(dataset_order, names(available_datasets))

run_stats <- rbindlist(
  available_datasets,
  use.names = TRUE,
  fill = TRUE
)

rm(
  E260706,
  E260718,
  Savitski
)

# Standardise types --------------------------------------------------------

run_stats[
  ,
  Run := as.character(Run)
]

numeric_metric_names <- setdiff(
  intersect(
    names(column_map),
    names(run_stats)
  ),
  "Run"
)

for (column_name in numeric_metric_names) {
  set(
    run_stats,
    j = column_name,
    value = as.numeric(
      run_stats[[column_name]]
    )
  )
}

# Deduplicate on Run + Dataset (keep first row if duplicated) ------------

duplicate_runs <- run_stats[
  ,
  .N,
  by = .(Dataset, Run)
][
  N > 1
]

if (nrow(duplicate_runs) > 0) {
  warning(
    nrow(duplicate_runs),
    " duplicated Dataset-Run combinations found in the stats files; ",
    "keeping the first row for each."
  )
}

run_stats <- unique(
  run_stats,
  by = c("Dataset", "Run")
)

fwrite(
  run_stats,
  file.path(
    output_dir,
    "run_level_stats.csv"
  )
)

# Metrics to compare ---------------------------------------------------

metric_names <- intersect(
  c(
    "MS1_signal",
    "MS2_signal",
    "Precursors_identified",
    "Proteins_identified",
    "Cycle_depth",
    "Peak_width_RT",
    "Total_quantity"
  ),
  names(run_stats)
)

if (length(metric_names) == 0) {
  stop(
    "None of the expected metrics were found after applying column_map. ",
    "Check column_map at the top of this script against your stats file columns: ",
    paste(names(run_stats), collapse = ", ")
  )
}

message(
  "Comparing the following metrics: ",
  paste(metric_names, collapse = ", ")
)

# Dataset-level summary ------------------------------------------------

dataset_summary_list <- lapply(
  metric_names,
  function(metric_name) {

    run_stats[
      ,
      .(
        Metric = metric_name,
        N_runs = sum(!is.na(get(metric_name))),
        Median = safe_median(get(metric_name)),
        IQR = safe_iqr(get(metric_name)),
        Min = suppressWarnings(min(get(metric_name), na.rm = TRUE)),
        Max = suppressWarnings(max(get(metric_name), na.rm = TRUE))
      ),
      by = Dataset
    ]
  }
)

dataset_metric_summary <- rbindlist(dataset_summary_list)

dataset_metric_summary[
  ,
  Dataset_order := match(Dataset, dataset_order)
]

setorder(
  dataset_metric_summary,
  Metric,
  Dataset_order,
  na.last = TRUE
)

dataset_metric_summary[
  ,
  Dataset_order := NULL
]

fwrite(
  dataset_metric_summary,
  file.path(
    output_dir,
    "dataset_metric_summary.csv"
  )
)

print(dataset_metric_summary)

# Statistical comparison across datasets -----------------------------------
# Kruskal-Wallis (non-parametric, robust to small/unequal run counts per
# dataset) for an overall difference, plus pairwise Wilcoxon tests of each
# test dataset against Savitski specifically.

message("Running Kruskal-Wallis tests across datasets...")

kruskal_results <- rbindlist(
  lapply(
    metric_names,
    function(metric_name) {

      test_data <- run_stats[
        !is.na(get(metric_name)) &
          Dataset %in% dataset_order
      ]

      if (uniqueN(test_data$Dataset) < 2 || nrow(test_data) < 3) {
        return(
          data.table(
            Metric = metric_name,
            Kruskal_p_value = NA_real_,
            N_total = nrow(test_data)
          )
        )
      }

      test_result <- kruskal.test(
        get(metric_name) ~ Dataset,
        data = test_data
      )

      data.table(
        Metric = metric_name,
        Kruskal_p_value = test_result$p.value,
        N_total = nrow(test_data)
      )
    }
  )
)

fwrite(
  kruskal_results,
  file.path(
    output_dir,
    "kruskal_wallis_results.csv"
  )
)

print(kruskal_results)

message("Running pairwise Wilcoxon tests versus Savitski...")

test_datasets <- setdiff(dataset_order, "Savitski")

if (!"Savitski" %in% dataset_order || length(test_datasets) == 0) {

  message(
    "  Skipping: Savitski (or a dataset to compare against it) is not ",
    "currently available."
  )

  pairwise_wilcoxon <- data.table(
    Metric = character(0),
    Dataset = character(0),
    Wilcoxon_p_value = numeric(0),
    Median_test = numeric(0),
    Median_Savitski = numeric(0)
  )

} else {

  pairwise_wilcoxon <- rbindlist(
    lapply(
      metric_names,
      function(metric_name) {

        rbindlist(
          lapply(
            test_datasets,
            function(test_dataset) {

              savitski_values <- run_stats[
                Dataset == "Savitski" &
                  !is.na(get(metric_name)),
                get(metric_name)
              ]

              test_values <- run_stats[
                Dataset == test_dataset &
                  !is.na(get(metric_name)),
                get(metric_name)
              ]

              if (length(savitski_values) < 2 || length(test_values) < 2) {
                return(
                  data.table(
                    Metric = metric_name,
                    Dataset = test_dataset,
                    Wilcoxon_p_value = NA_real_,
                    Median_test = safe_median(test_values),
                    Median_Savitski = safe_median(savitski_values)
                  )
                )
              }

              test_result <- suppressWarnings(
                wilcox.test(
                  test_values,
                  savitski_values
                )
              )

              data.table(
                Metric = metric_name,
                Dataset = test_dataset,
                Wilcoxon_p_value = test_result$p.value,
                Median_test = safe_median(test_values),
                Median_Savitski = safe_median(savitski_values)
              )
            }
          )
        )
      }
    )
  )
}

if (nrow(pairwise_wilcoxon) > 0) {
  pairwise_wilcoxon[
    ,
    Percent_difference_vs_Savitski :=
      100 * (Median_test - Median_Savitski) / Median_Savitski
  ]
}

fwrite(
  pairwise_wilcoxon,
  file.path(
    output_dir,
    "pairwise_wilcoxon_vs_Savitski.csv"
  )
)

print(pairwise_wilcoxon)

##########################################################################
# Plots
##########################################################################

for (metric_name in metric_names) {

  p_metric <- ggplot(
    run_stats[!is.na(get(metric_name))],
    aes(
      x = Dataset,
      y = get(metric_name)
    )
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.6) +
    labs(
      title = paste(gsub("_", " ", metric_name), "by dataset"),
      x = NULL,
      y = gsub("_", " ", metric_name)
    ) +
    theme_classic(base_size = 12)

  save_plot(
    p_metric,
    paste0(
      "metric_",
      metric_name,
      ".png"
    )
  )
}

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("TIC / MS2 count / cycle depth comparison completed\n")
cat("============================================================\n")
cat("\n")

cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")

cat("Metrics compared: ", paste(metric_names, collapse = ", "), "\n\n")

cat("Most important output files:\n")
cat("1. dataset_metric_summary.csv\n")
cat("2. kruskal_wallis_results.csv\n")
cat("3. pairwise_wilcoxon_vs_Savitski.csv\n")
cat("4. run_level_stats.csv\n")
cat("\n")

cat(
  "Note: metrics not found in a given stats file (per column_map) were\n",
  "skipped rather than causing an error - check the console messages\n",
  "above for anything that was silently unavailable.\n"
)