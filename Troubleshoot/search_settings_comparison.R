##########################################################################

# Check whether filtering / search settings differ across the three
# datasets, especially q-value thresholds and precursor-level inclusion.
#
# This uses two complementary approaches:
#
# PART A (optional, best-effort): parse a DIA-NN (or similar) log file
# per dataset, if you have one, and pull out lines that mention FDR /
# q-value / library / match-between-runs settings. Log file wording
# varies a lot between search-engine versions, so this is a coarse
# keyword/regex scan, not a guaranteed structured parse - treat its
# output as a starting point for manual comparison, not a final answer.
#
# PART B (reliable, data-driven): profile the Q.Value / PG.Q.Value /
# Global.Q.Value / Lib.Q.Value columns actually present in each
# report.parquet file. A report that has been filtered at a given FDR
# will usually show a maximum value at (or very near) that cutoff - e.g.
# a max Q.Value of ~0.01 strongly suggests a 1% precursor FDR filter was
# applied at export. Differences in WHICH of these columns exist between
# datasets is itself informative: it can mean one file was exported with
# global/cross-run FDR control and another was not, or that one used a
# spectral library (Lib.Q.Value) and another used library-free search.
##########################################################################

# Configuration ------------------------------------------------------------

output_dir <- "search_settings_comparison"

dataset_order <- c(
  "Savitski",
  "E260706",
  "E260718"
)

# ---- PART A CONFIG: log files (leave a path blank/NA to skip a dataset) --
log_files <- c(
  Savitski = "Savitski_report.log.txt",
  E260706  = "E260706_report.log.txt",
  E260718  = "E260718_report.log.txt"
)

# Keywords used to pull candidate settings lines out of the log text.
# Add to this list if your log uses different wording.
log_keywords <- c(
  "FDR",
  "q-value",
  "qvalue",
  "Q.Value",
  "library",
  "MBR",
  "match.between.runs",
  "match-between-runs",
  "reanalyse",
  "cross.run",
  "cross-run",
  "precursor.*filter",
  "protein.*filter",
  "proteotypic"
)

# ---- PART B CONFIG: report.parquet files + column mapping ---------------
file_E260706_report <- "E260706_report.parquet"
file_E260718_report <- "E260718_report.parquet"
file_Savitski_report <- "Savitski_report.parquet"

# Candidate FDR/quality columns to look for. Not all are expected to
# exist in every file - that's exactly what this script is checking.
qc_column_map <- c(
  Q_value           = "Q.Value",
  PG_Q_value        = "PG.Q.Value",
  Global_Q_value    = "Global.Q.Value",
  Global_PG_Q_value = "Global.PG.Q.Value",
  Lib_Q_value       = "Lib.Q.Value",
  Channel_Q_value   = "Channel.Q.Value",
  Decoy             = "Decoy"
)

# Thresholds to profile "percent of rows at or below" for each q-value
# column found.
candidate_thresholds <- c(0.01, 0.05, 0.1)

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

##########################################################################
# PART A: optional log-file keyword scan
##########################################################################

message("Part A: scanning log files for settings-related lines (best-effort)...")

log_scan_results <- rbindlist(
  lapply(
    dataset_order,
    function(dataset_name) {

      log_path <- log_files[[dataset_name]]

      if (is.na(log_path) || !nzchar(log_path) || !file.exists(log_path)) {
        message(
          "  No log file found for ",
          dataset_name,
          " (looked for: ",
          log_path,
          "). Skipping Part A for this dataset."
        )
        return(
          data.table(
            Dataset = dataset_name,
            Line_number = NA_integer_,
            Matched_keyword = NA_character_,
            Log_line = NA_character_
          )
        )
      }

      log_lines <- readLines(
        log_path,
        warn = FALSE
      )

      keyword_pattern <- paste(
        log_keywords,
        collapse = "|"
      )

      matches <- grepl(
        keyword_pattern,
        log_lines,
        ignore.case = TRUE
      )

      if (!any(matches)) {
        return(
          data.table(
            Dataset = dataset_name,
            Line_number = NA_integer_,
            Matched_keyword = NA_character_,
            Log_line = NA_character_
          )
        )
      }

      matched_lines <- log_lines[matches]
      matched_line_numbers <- which(matches)

      matched_keywords <- vapply(
        matched_lines,
        function(one_line) {
          hits <- log_keywords[
            vapply(
              log_keywords,
              function(keyword) grepl(keyword, one_line, ignore.case = TRUE),
              logical(1)
            )
          ]
          paste(hits, collapse = ";")
        },
        character(1)
      )

      data.table(
        Dataset = dataset_name,
        Line_number = matched_line_numbers,
        Matched_keyword = matched_keywords,
        Log_line = trimws(matched_lines)
      )
    }
  )
)

fwrite(
  log_scan_results,
  file.path(
    output_dir,
    "log_settings_keyword_scan.csv"
  )
)

message(
  "Part A complete. Review log_settings_keyword_scan.csv manually - ",
  "wording varies too much between search-engine versions for this to be ",
  "parsed reliably into exact numeric settings."
)

##########################################################################
# PART B: empirical q-value / filtering profile from report.parquet
##########################################################################

message("Part B: profiling q-value / filtering columns in report.parquet files...")

read_report_for_qc <- function(file_path, dataset_name, qc_column_map) {

  message(
    "Reading ",
    dataset_name,
    " report from ",
    file_path,
    "..."
  )

  dt <- as.data.table(
    arrow::read_parquet(file_path)
  )

  for (canonical_name in names(qc_column_map)) {

    original_name <- qc_column_map[[canonical_name]]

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
  }

  present_qc_columns <- intersect(
    names(qc_column_map),
    names(dt)
  )

  message(
    "  QC columns found for ",
    dataset_name,
    ": ",
    if (length(present_qc_columns) > 0) {
      paste(present_qc_columns, collapse = ", ")
    } else {
      "(none of the mapped columns were found)"
    }
  )

  keep_columns <- c(
    "Run",
    present_qc_columns
  )

  keep_columns <- intersect(
    keep_columns,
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

qc_data_E260706 <- read_report_for_qc(
  file_E260706_report,
  "E260706",
  qc_column_map
)

qc_data_E260718 <- read_report_for_qc(
  file_E260718_report,
  "E260718",
  qc_column_map
)

qc_data_Savitski <- read_report_for_qc(
  file_Savitski_report,
  "Savitski",
  qc_column_map
)

# Column-presence comparison (does each dataset even report the same
# set of FDR/quality columns? A difference here is itself a finding.) ---

column_presence <- rbindlist(
  lapply(
    list(
      Savitski = qc_data_Savitski,
      E260706 = qc_data_E260706,
      E260718 = qc_data_E260718
    ),
    function(dt) {
      data.table(
        QC_column = names(qc_column_map),
        Present = names(qc_column_map) %in% names(dt)
      )
    }
  ),
  idcol = "Dataset"
)

column_presence_wide <- dcast(
  column_presence,
  QC_column ~ Dataset,
  value.var = "Present"
)

fwrite(
  column_presence_wide,
  file.path(
    output_dir,
    "qc_column_presence_by_dataset.csv"
  )
)

print(column_presence_wide)

# Combine for numeric profiling ---------------------------------------------

qc_data <- rbindlist(
  list(
    qc_data_Savitski,
    qc_data_E260706,
    qc_data_E260718
  ),
  use.names = TRUE,
  fill = TRUE
)

rm(
  qc_data_Savitski,
  qc_data_E260706,
  qc_data_E260718
)

numeric_qc_columns <- intersect(
  setdiff(names(qc_column_map), "Decoy"),
  names(qc_data)
)

for (column_name in numeric_qc_columns) {
  set(
    qc_data,
    j = column_name,
    value = as.numeric(
      qc_data[[column_name]]
    )
  )
}

# Profile each q-value-like column found -----------------------------------

profile_qvalue_column <- function(qc_data, column_name, candidate_thresholds) {

  rbindlist(
    lapply(
      dataset_order,
      function(dataset_name) {

        values <- qc_data[
          Dataset == dataset_name,
          get(column_name)
        ]

        values <- values[
          !is.na(values) &
            is.finite(values)
        ]

        if (length(values) == 0) {

          empty_threshold_row <- as.data.table(
            as.list(
              setNames(
                rep(NA_real_, length(candidate_thresholds)),
                paste0(
                  "Percent_below_",
                  candidate_thresholds
                )
              )
            )
          )

          return(
            cbind(
              data.table(
                Dataset = dataset_name,
                QC_column = column_name,
                N_values = 0L,
                Min_value = NA_real_,
                Max_value = NA_real_,
                Median_value = NA_real_
              ),
              empty_threshold_row
            )
          )
        }

        threshold_row <- as.data.table(
          as.list(
            setNames(
              vapply(
                candidate_thresholds,
                function(threshold) {
                  100 * mean(values <= threshold)
                },
                numeric(1)
              ),
              paste0(
                "Percent_below_",
                candidate_thresholds
              )
            )
          )
        )

        cbind(
          data.table(
            Dataset = dataset_name,
            QC_column = column_name,
            N_values = length(values),
            Min_value = min(values),
            Max_value = max(values),
            Median_value = as.double(median(values))
          ),
          threshold_row
        )
      }
    ),
    fill = TRUE
  )
}

qvalue_profile <- rbindlist(
  lapply(
    numeric_qc_columns,
    function(column_name) {
      profile_qvalue_column(
        qc_data,
        column_name,
        candidate_thresholds
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

# Flag datasets whose max value looks like a clean FDR truncation ----------
# (i.e. close to one of the candidate thresholds - suggests the report
# was already filtered at that cutoff, rather than exported unfiltered).

qvalue_profile[
  ,
  Looks_truncated_at := {
    closest_threshold <- candidate_thresholds[
      which.min(abs(candidate_thresholds - Max_value))
    ]
    ifelse(
      !is.na(Max_value) &
        abs(Max_value - closest_threshold) / closest_threshold < 0.05,
      as.character(closest_threshold),
      NA_character_
    )
  },
  by = seq_len(nrow(qvalue_profile))
]

fwrite(
  qvalue_profile,
  file.path(
    output_dir,
    "qvalue_filtering_profile.csv"
  )
)

print(qvalue_profile)

# Explicit cross-dataset comparison for the two most common columns -------

for (column_name in intersect(c("Q_value", "PG_Q_value"), numeric_qc_columns)) {

  subset_profile <- qvalue_profile[QC_column == column_name]

  if (nrow(subset_profile) > 1) {

    max_range <- range(subset_profile$Max_value, na.rm = TRUE)

    if (diff(max_range) / max_range[1] > 0.1) {
      message(
        "NOTE: ",
        column_name,
        " maximum values differ by more than 10% across datasets ",
        "(range: ",
        paste(round(max_range, 4), collapse = " - "),
        "). This suggests different effective filtering thresholds ",
        "were applied at export."
      )
    }
  }
}

##########################################################################
# Plots
##########################################################################

for (column_name in numeric_qc_columns) {

  plot_data <- qc_data[
    !is.na(get(column_name)) &
      is.finite(get(column_name))
  ]

  if (nrow(plot_data) == 0) {
    next
  }

  p_qvalue_distribution <- ggplot(
    plot_data,
    aes(
      x = get(column_name),
      linetype = Dataset
    )
  ) +
    geom_density(linewidth = 0.9, na.rm = TRUE) +
    labs(
      title = paste(column_name, "distribution by dataset"),
      x = column_name,
      y = "Density",
      linetype = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")

  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "distribution_",
        column_name,
        ".png"
      )
    ),
    plot = p_qvalue_distribution,
    width = 9,
    height = 6,
    units = "in",
    dpi = 300
  )
}

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("Search-settings / q-value filtering comparison completed\n")
cat("============================================================\n")
cat("\n")

cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")

cat("Most important output files:\n")
cat("1. qc_column_presence_by_dataset.csv  - which FDR/quality columns\n")
cat("   each dataset's report even contains (a difference here means\n")
cat("   different export/search settings by itself)\n")
cat("2. qvalue_filtering_profile.csv       - min/max/median and percent\n")
cat("   below common thresholds for every q-value-type column found,\n")
cat("   with a flag for values that look like a clean FDR truncation\n")
cat("3. log_settings_keyword_scan.csv      - best-effort raw log lines\n")
cat("   mentioning FDR/q-value/library/MBR settings, if log files were\n")
cat("   available (review manually - wording is not standardised)\n")
cat("\n")

cat(
  "Read qvalue_filtering_profile.csv first: if Max_value for the same\n",
  "QC_column differs meaningfully between datasets (e.g. one tops out at\n",
  "~0.01 and another at ~0.05, or one has no cap at all), that is direct\n",
  "evidence of a different filtering threshold at export. If a QC_column\n",
  "is present in one dataset's report and absent in another's, that is\n",
  "evidence the two were exported/searched with different settings\n",
  "(e.g. global FDR control, or a spectral library, used for one but not\n",
  "the other).\n"
)