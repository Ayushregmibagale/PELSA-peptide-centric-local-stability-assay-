##########################################################################

# Break missing Savitski peptides into LOW / MEDIUM / HIGH intensity
# tertiles (equal peptide counts per group, based on Savitski's own
# intensity distribution) to see whether losses concentrate near the
# detection limit.
#
# Reuses outputs already produced by peptide_dataset_comparison.R:
# - peptide_dataset_summary.csv
# - Savitski_peptides_missing_from_<dataset>.csv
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

test_datasets <- c("E260706", "E260718")

output_dir <- file.path(script_dir, "missing_peptide_intensity_groups")

# Load libraries ------------------------------------------------------------

library(data.table)
library(ggplot2)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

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

savitski_peptides <- peptide_dataset_summary[Dataset == "Savitski"]

if (nrow(savitski_peptides) == 0) {
  stop(
    "No rows with Dataset == 'Savitski' found in ",
    peptide_dataset_summary_path
  )
}

savitski_peptides[
  ,
  Log2_intensity := log2(Median_peptide_intensity)
]

# Assign LOW / MEDIUM / HIGH tertiles on Savitski's own intensity
# distribution (shared across test datasets, so results are directly
# comparable between them) --------------------------------------------

tertile_breaks <- quantile(
  savitski_peptides$Log2_intensity,
  probs = c(0, 1 / 3, 2 / 3, 1),
  na.rm = TRUE
)

tertile_breaks[1] <- -Inf
tertile_breaks[length(tertile_breaks)] <- Inf

savitski_peptides[
  ,
  Intensity_group := cut(
    Log2_intensity,
    breaks = unique(tertile_breaks),
    labels = c("Low", "Medium", "High")[seq_len(length(unique(tertile_breaks)) - 1)],
    include.lowest = TRUE
  )
]

message(
  "Intensity group sizes (Savitski): ",
  paste(
    paste0(
      names(table(savitski_peptides$Intensity_group)),
      "=",
      table(savitski_peptides$Intensity_group)
    ),
    collapse = ", "
  )
)

# Report the actual intensity range of the Low group, so you can judge
# closeness to your own known detection limit
low_group_range <- range(
  savitski_peptides[Intensity_group == "Low", Median_peptide_intensity],
  na.rm = TRUE
)

message(
  "Low-intensity group spans median_peptide_intensity ",
  signif(low_group_range[1], 3),
  " to ",
  signif(low_group_range[2], 3),
  " (raw scale, not log2)."
)

##########################################################################
# Per-test-dataset breakdown
##########################################################################

group_summary_all <- list()
trend_test_all <- list()

for (test_dataset in test_datasets) {

  missing_file <- file.path(
    missing_peptides_dir,
    paste0("Savitski_peptides_missing_from_", test_dataset, ".csv")
  )

  if (!file.exists(missing_file)) {
    message(
      "Could not find ",
      missing_file,
      " - skipping ",
      test_dataset,
      "."
    )
    next
  }

  missing_peptides <- fread(missing_file)

  labeled <- copy(savitski_peptides)

  labeled[
    ,
    Status := fifelse(
      Peptide_key %in% missing_peptides$Peptide_key,
      "Missing",
      "Detected"
    )
  ]

  group_summary <- labeled[
    !is.na(Intensity_group),
    .(
      N_total = .N,
      N_missing = sum(Status == "Missing"),
      Percent_missing = 100 * mean(Status == "Missing"),
      Median_intensity = median(Median_peptide_intensity, na.rm = TRUE)
    ),
    by = Intensity_group
  ]

  group_summary[
    ,
    Dataset := test_dataset
  ]

  setorder(group_summary, Intensity_group)

  group_summary_all[[test_dataset]] <- group_summary

  # Cochran-Armitage-style trend test (chi-squared test for trend in
  # proportions across ORDERED groups Low -> Medium -> High). A
  # significant, monotonically decreasing trend supports "losses are
  # near the detection limit" (i.e. stochastic, abundance-driven).
  ordered_groups <- c("Low", "Medium", "High")
  group_summary_ordered <- group_summary[match(ordered_groups, Intensity_group)]

  if (all(!is.na(group_summary_ordered$N_total)) && all(group_summary_ordered$N_total > 0)) {

    trend_test <- prop.trend.test(
      x = group_summary_ordered$N_missing,
      n = group_summary_ordered$N_total,
      score = 1:3
    )

    is_monotonic_decreasing <- all(
      diff(group_summary_ordered$Percent_missing) <= 0
    )

    trend_test_all[[test_dataset]] <- data.table(
      Dataset = test_dataset,
      Percent_missing_Low = group_summary_ordered$Percent_missing[1],
      Percent_missing_Medium = group_summary_ordered$Percent_missing[2],
      Percent_missing_High = group_summary_ordered$Percent_missing[3],
      Trend_chi_squared = unname(trend_test$statistic),
      Trend_p_value = trend_test$p.value,
      Monotonic_decreasing_Low_to_High = is_monotonic_decreasing,
      Interpretation = ifelse(
        trend_test$p.value < 0.05 && is_monotonic_decreasing,
        "Significant, monotonic decrease in missing rate from Low to High - consistent with losses concentrated near the detection limit",
        ifelse(
          trend_test$p.value < 0.05 && !is_monotonic_decreasing,
          "Significant trend but NOT monotonically decreasing - losses are not simply a function of abundance",
          "No significant trend across intensity groups - losses do not appear to be primarily abundance-driven"
        )
      )
    )
  }

  message(
    test_dataset,
    ": Percent missing by group - Low = ",
    round(group_summary_ordered$Percent_missing[1], 1),
    "%, Medium = ",
    round(group_summary_ordered$Percent_missing[2], 1),
    "%, High = ",
    round(group_summary_ordered$Percent_missing[3], 1),
    "%"
  )
}

group_summary_combined <- rbindlist(group_summary_all, use.names = TRUE, fill = TRUE)
fwrite(group_summary_combined, file.path(output_dir, "missing_rate_by_intensity_group.csv"))
print(group_summary_combined)

trend_test_combined <- rbindlist(trend_test_all, use.names = TRUE, fill = TRUE)
fwrite(trend_test_combined, file.path(output_dir, "intensity_trend_test.csv"))
print(trend_test_combined)

##########################################################################
# Plot
##########################################################################

if (nrow(group_summary_combined) > 0) {

  group_summary_combined[
    ,
    Intensity_group := factor(Intensity_group, levels = c("Low", "Medium", "High"))
  ]

  p_group_missing <- ggplot(
    group_summary_combined,
    aes(x = Intensity_group, y = Percent_missing, fill = Intensity_group)
  ) +
    geom_col() +
    geom_text(
      aes(label = paste0(round(Percent_missing, 1), "%")),
      vjust = -0.4,
      size = 3.5
    ) +
    facet_wrap(~Dataset) +
    labs(
      title = "Percent of Savitski peptides missing, by intensity group",
      subtitle = "A steep Low > Medium > High gradient points to loss near the detection limit",
      x = NULL,
      y = "Percent missing",
      fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none")

  ggsave(
    filename = file.path(output_dir, "missing_rate_by_intensity_group.png"),
    plot = p_group_missing,
    width = 9,
    height = 6,
    units = "in",
    dpi = 300
  )
}

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("Missing-peptide intensity group breakdown completed\n")
cat("============================================================\n")
cat("\n")
cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")
cat("1. missing_rate_by_intensity_group.csv - percent missing per Low/Medium/High group\n")
cat("2. intensity_trend_test.csv            - Cochran-Armitage trend test result\n")
cat("\n")
cat(
  "Read intensity_trend_test.csv: Monotonic_decreasing_Low_to_High = TRUE\n",
  "with a significant Trend_p_value supports losses being concentrated\n",
  "near the detection limit. A flat or non-monotonic pattern means\n",
  "something other than raw abundance is driving the losses.\n"
)