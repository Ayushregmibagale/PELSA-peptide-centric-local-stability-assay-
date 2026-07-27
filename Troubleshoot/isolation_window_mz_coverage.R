##########################################################################

# Compare isolation/window scheme and precursor m/z coverage between
# Savitski, E260706, and E260718.
#
# PART A (always runs): empirical m/z coverage, derived directly from
# each run's identified precursors in report.parquet. This tells you
# what m/z range and density was ACTUALLY covered by identifications,
# and flags m/z bins that are well-populated in one dataset but empty
# in another (a coverage gap).
#
# PART B (optional): if you have an actual isolation-window-scheme file
# per dataset (e.g. an instrument method export or DIA-NN window list,
# with per-window m/z start/end), point window_scheme_files at them and
# this section will summarise window count, width, and total m/z span
# per dataset directly from the acquisition design itself - this is the
# authoritative source if you have it. Leave a path as NA to skip a
# dataset; the section is skipped entirely if none are found.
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

file_E260706_report <- resolve_first_existing(c(
  "E260706_report.parquet",
  file.path(script_dir, "E260706_report.parquet")
))

file_E260718_report <- resolve_first_existing(c(
  "E260718_report.parquet",
  file.path(script_dir, "E260718_report.parquet")
))

file_Savitski_report <- resolve_first_existing(c(
  "Savitski_report.parquet",
  file.path(script_dir, "Savitski_report.parquet")
))

output_dir <- file.path(script_dir, "isolation_window_mz_coverage")

dataset_order <- c("Savitski", "E260706", "E260718")

# Fixed bin width (in m/z, Th) used for the empirical coverage-gap
# comparison in Part A
mz_bin_width <- 5

# ---- COLUMN MAPPING for report.parquet ---------------------------------
report_column_map <- c(
  Run           = "Run",
  Precursor_id  = "Precursor.Id",
  Precursor_mz  = "Precursor.Mz",
  Precursor_charge = "Precursor.Charge"
)

# ---- PART B (OPTIONAL): window scheme files ----------------------------
# Set a path to NA to skip that dataset. Expected columns (edit
# window_scheme_column_map below to match your actual file):
# one row per isolation window, with a start and end m/z.
window_scheme_files <- c(
  Savitski = NA_character_,
  E260706  = NA_character_,
  E260718  = NA_character_
)

window_scheme_column_map <- c(
  Window_start = "Window.Start",
  Window_end   = "Window.End"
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

# Helper functions -----------------------------------------------------------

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
    c("Run", "Precursor_id", "Precursor_mz", "Precursor_charge"),
    names(dt)
  )

  dt <- dt[, ..keep_columns]
  dt[, Dataset := dataset_name]
  dt[, Precursor_mz := as.numeric(Precursor_mz)]
  unique(dt, by = c("Dataset", "Precursor_id"))
}

##########################################################################
# PART A: empirical m/z coverage from identified precursors
##########################################################################

reports <- list(
  Savitski = read_report(file_Savitski_report, "Savitski", report_column_map),
  E260706  = read_report(file_E260706_report, "E260706", report_column_map),
  E260718  = read_report(file_E260718_report, "E260718", report_column_map)
)

all_precursors <- rbindlist(reports, use.names = TRUE, fill = TRUE)

message("Calculating m/z coverage summary per dataset...")

mz_summary <- all_precursors[
  ,
  .(
    N_precursors = uniqueN(Precursor_id),
    Min_mz = min(Precursor_mz, na.rm = TRUE),
    Max_mz = max(Precursor_mz, na.rm = TRUE),
    Median_mz = median(Precursor_mz, na.rm = TRUE),
    P1_mz = quantile(Precursor_mz, 0.01, na.rm = TRUE),
    P99_mz = quantile(Precursor_mz, 0.99, na.rm = TRUE)
  ),
  by = Dataset
]

mz_summary[, Dataset_order := match(Dataset, dataset_order)]
setorder(mz_summary, Dataset_order, na.last = TRUE)
mz_summary[, Dataset_order := NULL]

fwrite(mz_summary, file.path(output_dir, "mz_coverage_summary.csv"))
print(mz_summary)

# m/z coverage by fixed-width bin - identifies "coverage gaps": bins
# well-populated in one dataset but empty (or near-empty) in another --

global_mz_range <- range(all_precursors$Precursor_mz, na.rm = TRUE)

mz_bin_breaks <- seq(
  floor(global_mz_range[1] / mz_bin_width) * mz_bin_width,
  ceiling(global_mz_range[2] / mz_bin_width) * mz_bin_width,
  by = mz_bin_width
)

all_precursors[
  ,
  Mz_bin := cut(
    Precursor_mz,
    breaks = mz_bin_breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
]

bin_counts <- all_precursors[
  ,
  .(N_precursors = uniqueN(Precursor_id)),
  by = .(Dataset, Mz_bin)
]

bin_counts_wide <- dcast(
  bin_counts,
  Mz_bin ~ Dataset,
  value.var = "N_precursors",
  fill = 0
)

for (dataset_name in dataset_order) {
  if (!dataset_name %in% names(bin_counts_wide)) {
    bin_counts_wide[, (dataset_name) := 0]
  }
}

bin_counts_wide[
  ,
  Bin_mz_start := mz_bin_breaks[Mz_bin]
]

setcolorder(
  bin_counts_wide,
  c("Mz_bin", "Bin_mz_start", intersect(dataset_order, names(bin_counts_wide)))
)

setorder(bin_counts_wide, Mz_bin)

fwrite(bin_counts_wide, file.path(output_dir, "mz_bin_coverage.csv"))

# Flag coverage gaps: bins with a reasonable count in Savitski but
# (near-)zero in a test dataset, or vice versa

coverage_gap_threshold <- 5

coverage_gaps <- rbindlist(
  lapply(
    setdiff(dataset_order, "Savitski"),
    function(test_dataset) {

      bin_counts_wide[
        (Savitski >= coverage_gap_threshold & get(test_dataset) == 0) |
          (get(test_dataset) >= coverage_gap_threshold & Savitski == 0),
        .(
          Test_dataset = test_dataset,
          Mz_bin,
          Bin_mz_start,
          Savitski_count = Savitski,
          Test_dataset_count = get(test_dataset)
        )
      ]
    }
  )
)

fwrite(coverage_gaps, file.path(output_dir, "mz_coverage_gaps.csv"))

message(
  "Found ",
  nrow(coverage_gaps),
  " m/z bins with a clear coverage gap (>= ",
  coverage_gap_threshold,
  " precursors in one dataset, zero in the other). See mz_coverage_gaps.csv."
)

##########################################################################
# PART B (optional): actual window scheme files
##########################################################################

window_scheme_summary_list <- list()

for (dataset_name in dataset_order) {

  window_file <- window_scheme_files[[dataset_name]]

  if (is.na(window_file) || !nzchar(window_file) || !file.exists(window_file)) {
    next
  }

  message("Reading window scheme for ", dataset_name, " from ", window_file, "...")

  window_dt <- fread(window_file)
  window_dt <- apply_column_map(window_dt, window_scheme_column_map)

  if (!all(c("Window_start", "Window_end") %in% names(window_dt))) {
    message(
      "  Window scheme file for ",
      dataset_name,
      " is missing Window_start/Window_end after applying ",
      "window_scheme_column_map (columns present: ",
      paste(names(window_dt), collapse = ", "),
      "). Skipping."
    )
    next
  }

  window_dt[, Window_width := Window_end - Window_start]

  window_scheme_summary_list[[dataset_name]] <- data.table(
    Dataset = dataset_name,
    N_windows = nrow(window_dt),
    Median_window_width = median(window_dt$Window_width, na.rm = TRUE),
    Min_window_start = min(window_dt$Window_start, na.rm = TRUE),
    Max_window_end = max(window_dt$Window_end, na.rm = TRUE),
    Total_mz_span = max(window_dt$Window_end, na.rm = TRUE) - min(window_dt$Window_start, na.rm = TRUE)
  )
}

if (length(window_scheme_summary_list) > 0) {

  window_scheme_summary <- rbindlist(window_scheme_summary_list, use.names = TRUE)
  fwrite(window_scheme_summary, file.path(output_dir, "window_scheme_summary.csv"))
  print(window_scheme_summary)

} else {
  message(
    "No window scheme files found/matched - Part B skipped. Only the ",
    "empirical m/z coverage (Part A) is available. Set window_scheme_files ",
    "at the top of this script if you have actual isolation-window data."
  )
}

##########################################################################
# Plots
##########################################################################

p_mz_density <- ggplot(
  all_precursors,
  aes(x = Precursor_mz, linetype = Dataset)
) +
  geom_density(linewidth = 0.9, na.rm = TRUE) +
  labs(
    title = "Precursor m/z distribution by dataset",
    x = "Precursor m/z",
    y = "Density",
    linetype = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

save_plot(p_mz_density, "01_precursor_mz_density.png")

bin_counts_long <- melt(
  bin_counts_wide,
  id.vars = c("Mz_bin", "Bin_mz_start"),
  measure.vars = intersect(dataset_order, names(bin_counts_wide)),
  variable.name = "Dataset",
  value.name = "N_precursors"
)

p_bin_coverage <- ggplot(
  bin_counts_long,
  aes(x = Bin_mz_start, y = N_precursors, color = Dataset)
) +
  geom_line(linewidth = 0.7) +
  labs(
    title = paste0("Precursor m/z coverage (", mz_bin_width, " Th bins)"),
    subtitle = "Gaps where one line is at zero while another is well above it flag coverage differences",
    x = "m/z bin start",
    y = "Precursors identified in bin",
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

save_plot(p_bin_coverage, "02_mz_bin_coverage.png", width = 11, height = 6)

# Final console summary --------------------------------------------------

cat("\n============================================================\n")
cat("Isolation window / m/z coverage comparison completed\n")
cat("============================================================\n\n")
cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")
cat("1. mz_coverage_summary.csv  - per-dataset m/z range/median/percentiles\n")
cat("2. mz_bin_coverage.csv      - precursor counts per m/z bin per dataset\n")
cat("3. mz_coverage_gaps.csv     - bins with a clear one-sided coverage gap\n")
if (length(window_scheme_summary_list) > 0) {
  cat("4. window_scheme_summary.csv - actual isolation window design, if provided\n")
}
cat(
  "\nmz_coverage_gaps.csv is the most direct answer to 'do these datasets\n",
  "cover the same precursor m/z space' - a nonzero row count there means\n",
  "part of the m/z range is systematically inaccessible in one dataset\n",
  "relative to the other, independent of any peptide's actual abundance.\n"
)

