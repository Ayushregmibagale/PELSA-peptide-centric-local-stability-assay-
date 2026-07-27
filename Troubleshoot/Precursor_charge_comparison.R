##########################################################################

# Compare PRECURSOR-level identities and charge states across datasets,
# using the raw search-engine report.parquet files (not the peptide-level
# quant CSVs). This replaces the earlier limitation note:
#
#   "the peptide quantification files contain N_precursors but not
#    Precursor.Id. Therefore, precursor identities, charge states and
#    modified sequences cannot be compared."
#
# With report.parquet as input, we DO have Precursor.Id, charge, and
# modified sequence, so this script adds:
# - Precursor identity coverage per dataset
# - Savitski benchmark recovery at the precursor level
# - Charge-state distribution comparison
# - Charge-state overlap for peptides shared across datasets
# - Precursor presence patterns (All three / pairwise / dataset-only)
# - Common-precursor quantity correlations vs the Savitski benchmark
#
# Input files:
# E260706_report.parquet
# E260718_report.parquet
# Savitski_report.parquet
##########################################################################

# Configuration ----------------------------------------------------------

file_E260706_report <- "E260706_report.parquet"
file_E260718_report <- "E260718_report.parquet"
file_Savitski_report <- "Savitski_report.parquet"

output_dir <- "precursor_dataset_comparison"

# QC thresholds applied only if the corresponding column is present.
# Set to NA to skip filtering on that column.
q_value_threshold <- 0.01
pg_q_value_threshold <- 0.01

# ---- COLUMN MAPPING: EDIT THIS TO MATCH YOUR report.parquet SCHEMA -----
# Left side = canonical name used throughout this script.
# Right side = the column name as it actually appears in your parquet
# file. Defaults below assume a standard DIA-NN main report. If your
# files use different names (e.g. from Spectronaut or a renamed export),
# change the right-hand values only.
column_map <- c(
  Run                = "Run",
  Protein_group       = "Protein.Group",
  Genes               = "Genes",
  Precursor_id        = "Precursor.Id",
  Modified_sequence   = "Modified.Sequence",
  Stripped_sequence   = "Stripped.Sequence",
  Precursor_charge    = "Precursor.Charge",
  Precursor_quantity  = "Precursor.Quantity",
  Q_value             = "Q.Value",
  PG_Q_value          = "PG.Q.Value"
)

# Columns that MUST be present (after renaming) for the script to run.
# Genes, Q_value, PG_Q_value are optional and used only if available.
required_canonical_columns <- c(
  "Run",
  "Protein_group",
  "Precursor_id",
  "Modified_sequence",
  "Stripped_sequence",
  "Precursor_charge",
  "Precursor_quantity"
)

dataset_order <- c(
  "Savitski",
  "E260706",
  "E260718"
)

# Load libraries ---------------------------------------------------------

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

# Helper functions ---------------------------------------------------------
# (same numeric helpers as the peptide-level script, kept identical so
# results are directly comparable; safe_median/safe_max always return
# double so results stay type-stable across data.table groups)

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

safe_mean <- function(x) {

  x <- x[
    !is.na(x) &
      is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  mean(x)
}

safe_max <- function(x) {

  x <- x[
    !is.na(x) &
      is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.double(max(x))
}

jaccard_similarity <- function(x, y) {

  x <- unique(x)
  y <- unique(y)

  union_size <- length(union(x, y))

  if (union_size == 0) {
    return(NA_real_)
  }

  length(intersect(x, y)) / union_size
}

benchmark_recovery <- function(test_set, benchmark_set) {

  test_set <- unique(test_set)
  benchmark_set <- unique(benchmark_set)

  if (length(benchmark_set) == 0) {
    return(NA_real_)
  }

  100 *
    length(intersect(test_set, benchmark_set)) /
    length(benchmark_set)
}

precision_against_benchmark <- function(test_set, benchmark_set) {

  test_set <- unique(test_set)
  benchmark_set <- unique(benchmark_set)

  if (length(test_set) == 0) {
    return(NA_real_)
  }

  100 *
    length(intersect(test_set, benchmark_set)) /
    length(test_set)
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

# Read + standardise one report.parquet file ------------------------------

read_and_standardise_report <- function(
    file_path,
    dataset_name,
    column_map,
    required_canonical_columns
) {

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
  }

  missing_columns <- setdiff(
    required_canonical_columns,
    names(dt)
  )

  if (length(missing_columns) > 0) {
    stop(
      dataset_name,
      " report is missing required columns after applying column_map: ",
      paste(missing_columns, collapse = ", "),
      ". Columns actually present in this file: ",
      paste(names(dt), collapse = ", "),
      ". Edit column_map at the top of this script to match this file's schema."
    )
  }

  dt[
    ,
    Dataset := dataset_name
  ]

  dt
}

# Read datasets ------------------------------------------------------------

E260706 <- read_and_standardise_report(
  file_E260706_report,
  "E260706",
  column_map,
  required_canonical_columns
)

E260718 <- read_and_standardise_report(
  file_E260718_report,
  "E260718",
  column_map,
  required_canonical_columns
)

Savitski <- read_and_standardise_report(
  file_Savitski_report,
  "Savitski",
  column_map,
  required_canonical_columns
)

# Combine --------------------------------------------------------------

all_precursors <- rbindlist(
  list(
    E260706,
    E260718,
    Savitski
  ),
  use.names = TRUE,
  fill = TRUE
)

rm(
  E260706,
  E260718,
  Savitski
)

invisible(gc())

# Standardise types --------------------------------------------------------

character_columns <- intersect(
  c(
    "Dataset",
    "Run",
    "Protein_group",
    "Genes",
    "Precursor_id",
    "Modified_sequence",
    "Stripped_sequence"
  ),
  names(all_precursors)
)

for (column_name in character_columns) {
  set(
    all_precursors,
    j = column_name,
    value = as.character(
      all_precursors[[column_name]]
    )
  )
}

numeric_columns <- intersect(
  c(
    "Precursor_charge",
    "Precursor_quantity",
    "Q_value",
    "PG_Q_value"
  ),
  names(all_precursors)
)

for (column_name in numeric_columns) {
  set(
    all_precursors,
    j = column_name,
    value = as.numeric(
      all_precursors[[column_name]]
    )
  )
}

# QC filtering (only applied if the relevant column exists) ---------------

if (
  "Q_value" %in% names(all_precursors) &&
    !is.na(q_value_threshold)
) {
  all_precursors <- all_precursors[
    is.na(Q_value) | Q_value <= q_value_threshold
  ]
}

if (
  "PG_Q_value" %in% names(all_precursors) &&
    !is.na(pg_q_value_threshold)
) {
  all_precursors <- all_precursors[
    is.na(PG_Q_value) | PG_Q_value <= pg_q_value_threshold
  ]
}

# Remove invalid rows ------------------------------------------------------

all_precursors <- all_precursors[
  !is.na(Protein_group) &
    Protein_group != "" &
    !is.na(Stripped_sequence) &
    Stripped_sequence != "" &
    !is.na(Precursor_charge)
]

all_precursors <- all_precursors[
  !is.na(Precursor_quantity) &
    is.finite(Precursor_quantity) &
    Precursor_quantity > 0
]

if (nrow(all_precursors) == 0) {
  stop(
    "No valid precursor rows remain after filtering. ",
    "Check column_map and QC thresholds at the top of this script."
  )
}

# Create identifiers ---------------------------------------------------
#
# Peptide_key mirrors the peptide-level script (Protein_group + stripped
# sequence), so results here can be joined back to that analysis.
#
# Precursor_key is the canonical, cross-dataset-comparable precursor
# identity: protein + modified sequence + charge. Raw Precursor.Id
# strings are kept for reference but are not used for cross-dataset
# comparison, since exact ID formatting can differ between search
# engines or software versions.

all_precursors[
  ,
  Peptide_key := paste(
    Protein_group,
    Stripped_sequence,
    sep = "||"
  )
]

all_precursors[
  ,
  Precursor_key := paste(
    Protein_group,
    Modified_sequence,
    Precursor_charge,
    sep = "||"
  )
]

# Check + collapse duplicate rows -----------------------------------------

duplicate_check <- all_precursors[
  ,
  .N,
  by = .(
    Dataset,
    Run,
    Precursor_key
  )
][
  N > 1
]

fwrite(
  duplicate_check,
  file.path(
    output_dir,
    "duplicated_precursor_rows.csv"
  )
)

if (nrow(duplicate_check) > 0) {
  warning(
    nrow(duplicate_check),
    " duplicated dataset-run-precursor combinations were found. ",
    "They will be collapsed (summed quantity) before downstream analysis."
  )
}

message("Collapsing duplicate precursor rows...")

precursor_data <- all_precursors[
  ,
  .(
    Genes = if ("Genes" %in% names(all_precursors)) {
      paste(
        unique(
          Genes[
            !is.na(Genes) &
              Genes != ""
          ]
        ),
        collapse = ";"
      )
    } else {
      NA_character_
    },

    Precursor_id = paste(
      unique(Precursor_id),
      collapse = ";"
    ),

    Precursor_quantity = sum(
      Precursor_quantity,
      na.rm = TRUE
    )
  ),
  by = .(
    Dataset,
    Run,
    Protein_group,
    Peptide_key,
    Precursor_key,
    Modified_sequence,
    Stripped_sequence,
    Precursor_charge
  )
]

rm(all_precursors)
invisible(gc())

# Dataset-level summary ----------------------------------------------------

message("Calculating precursors per peptide...")

precursors_per_peptide_by_dataset <- precursor_data[
  ,
  .(N_precursors_per_peptide = uniqueN(Precursor_key)),
  by = .(Dataset, Peptide_key)
]

median_precursors_per_peptide <- precursors_per_peptide_by_dataset[
  ,
  .(
    Median_precursors_per_peptide = safe_median(N_precursors_per_peptide)
  ),
  by = Dataset
]

message("Calculating precursor dataset summaries...")

precursor_dataset_summary <- precursor_data[
  ,
  .(
    N_runs = uniqueN(Run),

    N_proteins = uniqueN(Protein_group),

    N_peptides = uniqueN(Peptide_key),

    N_precursors = uniqueN(Precursor_key),

    N_modified_sequences = uniqueN(Modified_sequence),

    N_stripped_sequences = uniqueN(Stripped_sequence),

    N_charge_states_observed = uniqueN(Precursor_charge),

    Median_precursor_quantity = safe_median(Precursor_quantity)
  ),
  by = Dataset
]

precursor_dataset_summary <- merge(
  precursor_dataset_summary,
  median_precursors_per_peptide,
  by = "Dataset",
  all.x = TRUE
)

precursor_dataset_summary[
  ,
  Dataset_order := match(Dataset, dataset_order)
]

setorder(
  precursor_dataset_summary,
  Dataset_order,
  na.last = TRUE
)

precursor_dataset_summary[
  ,
  Dataset_order := NULL
]

precursor_dataset_summary[
  ,
  Dataset_order := match(Dataset, dataset_order)
]

setorder(
  precursor_dataset_summary,
  Dataset_order,
  na.last = TRUE
)

precursor_dataset_summary[
  ,
  Dataset_order := NULL
]

fwrite(
  precursor_dataset_summary,
  file.path(
    output_dir,
    "precursor_dataset_summary.csv"
  )
)

print(precursor_dataset_summary)

# Precursor sets per dataset -------------------------------------------

precursor_sets <- lapply(
  dataset_order,
  function(dataset_name) {
    unique(
      precursor_data[
        Dataset == dataset_name,
        Precursor_key
      ]
    )
  }
)
names(precursor_sets) <- dataset_order

peptide_sets <- lapply(
  dataset_order,
  function(dataset_name) {
    unique(
      precursor_data[
        Dataset == dataset_name,
        Peptide_key
      ]
    )
  }
)
names(peptide_sets) <- dataset_order

# Savitski benchmark recovery at the precursor level -----------------------

message("Calculating Savitski precursor-level benchmark recovery...")

precursor_benchmark_recovery <- rbindlist(
  lapply(
    c("E260706", "E260718"),
    function(test_dataset) {

      data.table(
        Dataset = test_dataset,

        Precursors_detected = length(precursor_sets[[test_dataset]]),

        Savitski_precursors = length(precursor_sets[["Savitski"]]),

        Shared_precursors = length(
          intersect(
            precursor_sets[[test_dataset]],
            precursor_sets[["Savitski"]]
          )
        ),

        Precursor_benchmark_recovery_percent = benchmark_recovery(
          precursor_sets[[test_dataset]],
          precursor_sets[["Savitski"]]
        ),

        Precursor_precision_percent = precision_against_benchmark(
          precursor_sets[[test_dataset]],
          precursor_sets[["Savitski"]]
        )
      )
    }
  )
)

fwrite(
  precursor_benchmark_recovery,
  file.path(
    output_dir,
    "Savitski_precursor_benchmark_recovery.csv"
  )
)

print(precursor_benchmark_recovery)

# Charge-state distribution comparison -------------------------------------

message("Calculating charge-state distributions...")

charge_state_counts <- precursor_data[
  ,
  .(N_precursors = uniqueN(Precursor_key)),
  by = .(Dataset, Precursor_charge)
]

charge_state_totals <- charge_state_counts[
  ,
  .(Total_precursors = sum(N_precursors)),
  by = Dataset
]

charge_state_summary <- merge(
  charge_state_counts,
  charge_state_totals,
  by = "Dataset"
)

charge_state_summary[
  ,
  Percent_of_dataset := 100 * N_precursors / Total_precursors
]

fwrite(
  charge_state_summary,
  file.path(
    output_dir,
    "charge_state_summary.csv"
  )
)

# Charge-state overlap for peptides shared across datasets -----------------
#
# For every peptide (protein + stripped sequence) observed in both a test
# dataset and Savitski, compare the SET of charge states seen in each.
# A Jaccard of 1 means identical charge states were used; lower values
# flag peptides where charge-state selection differs between datasets.

message("Calculating charge-state overlap for shared peptides...")

charge_sets_by_peptide <- lapply(
  dataset_order,
  function(dataset_name) {
    precursor_data[
      Dataset == dataset_name,
      .(Charges = list(sort(unique(Precursor_charge)))),
      by = Peptide_key
    ]
  }
)
names(charge_sets_by_peptide) <- dataset_order

peptide_charge_overlap <- rbindlist(
  lapply(
    c("E260706", "E260718"),
    function(test_dataset) {

      merged <- merge(
        charge_sets_by_peptide[[test_dataset]],
        charge_sets_by_peptide[["Savitski"]],
        by = "Peptide_key",
        suffixes = c(
          paste0("_", test_dataset),
          "_Savitski"
        )
      )

      test_col <- paste0("Charges_", test_dataset)
      savitski_col <- "Charges_Savitski"

      merged[
        ,
        Charge_Jaccard := mapply(
          jaccard_similarity,
          get(test_col),
          get(savitski_col)
        )
      ]

      merged[
        ,
        Dataset := test_dataset
      ]

      merged[
        ,
        .(
          Dataset,
          Peptide_key,
          Charge_Jaccard
        )
      ]
    }
  )
)

fwrite(
  peptide_charge_overlap,
  file.path(
    output_dir,
    "peptide_charge_state_overlap.csv"
  )
)

charge_overlap_summary <- peptide_charge_overlap[
  ,
  .(
    N_shared_peptides = .N,
    Median_charge_Jaccard = safe_median(Charge_Jaccard),
    Percent_identical_charge_sets = 100 * mean(
      Charge_Jaccard == 1,
      na.rm = TRUE
    )
  ),
  by = Dataset
]

fwrite(
  charge_overlap_summary,
  file.path(
    output_dir,
    "charge_state_overlap_summary.csv"
  )
)

print(charge_overlap_summary)

# Precursor presence matrix ------------------------------------------------

precursor_presence <- unique(
  precursor_data[
    ,
    .(Precursor_key, Peptide_key, Protein_group, Dataset)
  ]
)

precursor_presence[
  ,
  Present := TRUE
]

precursor_presence <- dcast(
  precursor_presence,
  Precursor_key + Peptide_key + Protein_group ~ Dataset,
  value.var = "Present",
  fill = FALSE
)

for (dataset_name in dataset_order) {
  if (!dataset_name %in% names(precursor_presence)) {
    precursor_presence[
      ,
      (dataset_name) := FALSE
    ]
  }
}

precursor_presence[
  ,
  Presence_pattern := fcase(
    Savitski & E260706 & E260718, "All three datasets",
    Savitski & E260706 & !E260718, "Savitski + E260706",
    Savitski & !E260706 & E260718, "Savitski + E260718",
    !Savitski & E260706 & E260718, "E260706 + E260718",
    Savitski & !E260706 & !E260718, "Savitski only",
    !Savitski & E260706 & !E260718, "E260706 only",
    !Savitski & !E260706 & E260718, "E260718 only",
    default = "Other"
  )
]

precursor_pattern_counts <- precursor_presence[
  ,
  .N,
  by = Presence_pattern
][
  order(-N)
]

fwrite(
  precursor_presence,
  file.path(
    output_dir,
    "precursor_presence_matrix.csv"
  )
)

fwrite(
  precursor_pattern_counts,
  file.path(
    output_dir,
    "precursor_presence_pattern_counts.csv"
  )
)

# Common-precursor quantity correlation vs Savitski -------------------------

message("Calculating common-precursor quantity correlations...")

precursor_dataset_quantity <- precursor_data[
  ,
  .(Median_precursor_quantity = safe_median(Precursor_quantity)),
  by = .(Dataset, Precursor_key, Peptide_key, Protein_group)
]

common_precursors_all <- Reduce(
  intersect,
  precursor_sets[c("Savitski", "E260706", "E260718")]
)

common_precursor_quantity_wide <- dcast(
  precursor_dataset_quantity[
    Precursor_key %in% common_precursors_all
  ],
  Protein_group + Peptide_key + Precursor_key ~ Dataset,
  value.var = "Median_precursor_quantity"
)

fwrite(
  common_precursor_quantity_wide,
  file.path(
    output_dir,
    "common_precursor_median_quantities.csv"
  )
)

precursor_correlation_results <- rbindlist(
  lapply(
    c("E260706", "E260718"),
    function(test_dataset) {

      required_columns <- c(test_dataset, "Savitski")

      if (!all(
        required_columns %in% names(common_precursor_quantity_wide)
      )) {
        return(
          data.table(
            Dataset = test_dataset,
            N_common_precursors = 0,
            Pearson_r = NA_real_,
            Spearman_rho = NA_real_
          )
        )
      }

      x <- common_precursor_quantity_wide[
        !is.na(get(test_dataset)) &
          !is.na(Savitski) &
          get(test_dataset) > 0 &
          Savitski > 0
      ]

      if (nrow(x) < 3) {
        return(
          data.table(
            Dataset = test_dataset,
            N_common_precursors = nrow(x),
            Pearson_r = NA_real_,
            Spearman_rho = NA_real_
          )
        )
      }

      data.table(
        Dataset = test_dataset,
        N_common_precursors = nrow(x),
        Pearson_r = cor(
          log2(x[[test_dataset]]),
          log2(x[["Savitski"]]),
          method = "pearson",
          use = "complete.obs"
        ),
        Spearman_rho = cor(
          log2(x[[test_dataset]]),
          log2(x[["Savitski"]]),
          method = "spearman",
          use = "complete.obs"
        )
      )
    }
  )
)

fwrite(
  precursor_correlation_results,
  file.path(
    output_dir,
    "common_precursor_quantity_correlations.csv"
  )
)

##########################################################################
# Plots
##########################################################################

# Plot 1: charge-state distribution by dataset -----------------------------

p_charge_distribution <- ggplot(
  charge_state_summary,
  aes(
    x = factor(Precursor_charge),
    y = Percent_of_dataset,
    fill = Dataset
  )
) +
  geom_col(position = position_dodge(width = 0.8)) +
  labs(
    title = "Precursor charge-state distribution",
    x = "Precursor charge",
    y = "Percent of dataset precursors",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

save_plot(p_charge_distribution, "01_charge_state_distribution.png")

# Plot 2: precursor benchmark recovery --------------------------------------

p_precursor_recovery <- ggplot(
  precursor_benchmark_recovery,
  aes(
    x = Dataset,
    y = Precursor_benchmark_recovery_percent
  )
) +
  geom_col() +
  geom_hline(yintercept = 100, linetype = "dashed") +
  labs(
    title = "Precursor-level recovery of the Savitski benchmark",
    x = NULL,
    y = "Savitski precursors recovered (%)"
  ) +
  theme_classic(base_size = 12)

save_plot(p_precursor_recovery, "02_precursor_benchmark_recovery.png")

# Plot 3: precursors per peptide --------------------------------------------

precursors_per_peptide <- precursors_per_peptide_by_dataset

depth_limit <- quantile(
  precursors_per_peptide$N_precursors_per_peptide,
  0.99,
  na.rm = TRUE
)

p_precursors_per_peptide <- ggplot(
  precursors_per_peptide[N_precursors_per_peptide <= depth_limit],
  aes(x = Dataset, y = N_precursors_per_peptide)
) +
  geom_boxplot(outlier.shape = NA) +
  labs(
    title = "Distinct precursors (charge/mod-sequence variants) per peptide",
    subtitle = "Top 1% removed from the display only",
    x = NULL,
    y = "Distinct precursors per peptide"
  ) +
  theme_classic(base_size = 12)

save_plot(p_precursors_per_peptide, "03_precursors_per_peptide.png")

# Plot 4: charge-state Jaccard overlap for shared peptides ------------------

p_charge_jaccard <- ggplot(
  peptide_charge_overlap,
  aes(x = Charge_Jaccard, linetype = Dataset)
) +
  geom_density(linewidth = 0.9, na.rm = TRUE) +
  labs(
    title = "Charge-state agreement for peptides shared with Savitski",
    subtitle = "1.0 = identical charge states observed in both datasets",
    x = "Charge-state Jaccard similarity",
    y = "Density",
    linetype = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

save_plot(p_charge_jaccard, "04_charge_state_overlap.png")

# Plot 5: common precursor quantity vs Savitski -----------------------------

for (test_dataset in c("E260706", "E260718")) {

  if (all(
    c(test_dataset, "Savitski") %in% names(common_precursor_quantity_wide)
  )) {

    plot_data <- common_precursor_quantity_wide[
      !is.na(get(test_dataset)) &
        !is.na(Savitski) &
        get(test_dataset) > 0 &
        Savitski > 0
    ]

    if (nrow(plot_data) >= 3) {

      pearson_r <- cor(
        log2(plot_data[[test_dataset]]),
        log2(plot_data[["Savitski"]]),
        method = "pearson",
        use = "complete.obs"
      )

      p_common_precursor <- ggplot(
        plot_data,
        aes(
          x = log2(Savitski),
          y = log2(.data[[test_dataset]])
        )
      ) +
        geom_point(alpha = 0.25, size = 0.8) +
        geom_smooth(method = "lm", se = FALSE) +
        labs(
          title = paste(test_dataset, "versus Savitski common precursors"),
          subtitle = paste0(
            "Pearson r = ",
            round(pearson_r, 3),
            "; n = ",
            nrow(plot_data),
            " precursors"
          ),
          x = "Savitski median log2 precursor quantity",
          y = paste0(test_dataset, " median log2 precursor quantity")
        ) +
        theme_classic(base_size = 12)

      save_plot(
        p_common_precursor,
        paste0(
          "05_",
          test_dataset,
          "_vs_Savitski_common_precursors.png"
        )
      )
    }
  }
}

# Plot 6: precursor presence patterns ---------------------------------------

p_precursor_patterns <- ggplot(
  precursor_pattern_counts,
  aes(x = reorder(Presence_pattern, N), y = N)
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Precursor presence across datasets",
    x = NULL,
    y = "Number of distinct precursors"
  ) +
  theme_classic(base_size = 12)

save_plot(p_precursor_patterns, "06_precursor_presence_patterns.png")

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("Precursor / charge-state comparison completed\n")
cat("============================================================\n")
cat("\n")

cat("Output directory:\n")
cat(normalizePath(output_dir), "\n\n")

cat("Most important output files:\n")
cat("1. precursor_dataset_summary.csv\n")
cat("2. Savitski_precursor_benchmark_recovery.csv\n")
cat("3. charge_state_summary.csv\n")
cat("4. peptide_charge_state_overlap.csv\n")
cat("5. charge_state_overlap_summary.csv\n")
cat("6. precursor_presence_pattern_counts.csv\n")
cat("7. common_precursor_quantity_correlations.csv\n")
cat("\n")

cat(
  "Precursor identities, charge states, and modified sequences ARE\n",
  "compared in this script, using Precursor.Id / Modified.Sequence /\n",
  "Precursor.Charge from the report.parquet files. This replaces the\n",
  "earlier limitation that applied only to the peptide-quant CSV files.\n"
)