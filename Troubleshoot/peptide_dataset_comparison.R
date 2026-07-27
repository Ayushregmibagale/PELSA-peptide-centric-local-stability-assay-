##########################################################################

# Compare peptide-quantification datasets against the Savitski benchmark

#

# Input files:

# E260706_peptide_quant_paper.csv.gz

# E260718_peptide_quant_paper.csv.gz

# Savitski_peptide_quant.csv.gz

#

# Comparisons:

# - Protein coverage

# - Peptide coverage

# - Precursor support per peptide

# - Savitski benchmark recovery

# - Dataset-specific proteins and peptides

# - Peptides per protein

# - Missingness and detection consistency

# - Replicate CV

# - Common-peptide abundance correlations

#

# Important limitation:

# These peptide tables contain N_precursors but not Precursor.Id.

# Therefore, precursor support can be compared, but individual precursor

# identities, charge states and modified sequences cannot be compared.

##########################################################################

# Configuration ----------------------------------------------------------

file_E260706 <- "E260706_peptide_quant_paper.csv.gz"
file_E260718 <- "E260718_peptide_quant_paper.csv.gz"
file_Savitski <- "Savitski_peptide_quant.csv.gz"

output_dir <- "peptide_dataset_comparison"

consistent_detection_fraction <- 0.50

# Load libraries ---------------------------------------------------------

library(data.table)
library(ggplot2)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Helper functions -------------------------------------------------------

check_required_columns <- function(dt, dataset_name) {

  required_columns <- c(
    "Run",
    "Sample",
    "Condition",
    "Replicate",
    "Protein_group",
    "Genes",
    "Peptide_sequence",
    "Peptide_LFQ",
    "Peptide_Intensity",
    "N_precursors"
  )

  missing_columns <- setdiff(
    required_columns,
    names(dt)
  )

  if (length(missing_columns) > 0) {
    stop(
      dataset_name,
      " is missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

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

safe_cv <- function(x) {

  x <- x[
    !is.na(x) &
      is.finite(x) &
      x > 0
  ]

  if (length(x) < 2) {
    return(NA_real_)
  }

  mean_x <- mean(x)

  if (mean_x == 0) {
    return(NA_real_)
  }

  100 * sd(x) / mean_x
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

# Read datasets ----------------------------------------------------------

message("Reading E260706...")
E260706 <- fread(file_E260706)

message("Reading E260718...")
E260718 <- fread(file_E260718)

message("Reading Savitski benchmark...")
Savitski <- fread(file_Savitski)

check_required_columns(
  E260706,
  "E260706"
)

check_required_columns(
  E260718,
  "E260718"
)

check_required_columns(
  Savitski,
  "Savitski"
)

# Add dataset identifiers ------------------------------------------------

E260706[
  ,
  Dataset := "E260706"
]

E260718[
  ,
  Dataset := "E260718"
]

Savitski[
  ,
  Dataset := "Savitski"
]

# Combine datasets -------------------------------------------------------

all_data <- rbindlist(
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

# Standardise columns ----------------------------------------------------

character_columns <- intersect(
  c(
    "Run",
    "Sample",
    "Condition",
    "Replicate",
    "Protein_group",
    "Genes",
    "Protein_names",
    "Peptide_sequence",
    "Dataset"
  ),
  names(all_data)
)

for (column_name in character_columns) {

  set(
    all_data,
    j = column_name,
    value = as.character(
      all_data[[column_name]]
    )
  )
}

numeric_columns <- intersect(
  c(
    "Peptide_LFQ",
    "Peptide_Intensity",
    "N_precursors",
    "N_precursors_proteotypic"
  ),
  names(all_data)
)

for (column_name in numeric_columns) {

  set(
    all_data,
    j = column_name,
    value = as.numeric(
      all_data[[column_name]]
    )
  )
}

# Remove invalid rows ----------------------------------------------------

all_data <- all_data[
  !is.na(Protein_group) &
    Protein_group != "" &
    !is.na(Peptide_sequence) &
    Peptide_sequence != ""
]

all_data <- all_data[
  !is.na(Peptide_Intensity) &
    is.finite(Peptide_Intensity) &
    Peptide_Intensity > 0
]

if (nrow(all_data) == 0) {
  stop(
    "No valid peptide rows remain after filtering."
  )
}

# Create identifiers -----------------------------------------------------

all_data[
  ,
  Peptide_key := paste(
    Protein_group,
    Peptide_sequence,
    sep = "||"
  )
]

all_data[
  ,
  Sequence_key := Peptide_sequence
]

all_data[
  ,
  Dataset_sample := paste(
    Dataset,
    Sample,
    sep = "||"
  )
]

# Check duplicate peptide rows ------------------------------------------

duplicate_check <- all_data[
  ,
  .N,
  by = .(
    Dataset,
    Run,
    Protein_group,
    Peptide_sequence
  )
][
  N > 1
]

fwrite(
  duplicate_check,
  file.path(
    output_dir,
    "duplicated_peptide_rows.csv"
  )
)

if (nrow(duplicate_check) > 0) {

  warning(
    nrow(duplicate_check),
    " duplicated dataset-run-protein-peptide combinations were found. ",
    "They will be collapsed before downstream analysis."
  )
}

# Collapse duplicate rows ------------------------------------------------

message("Collapsing duplicate peptide rows...")

peptide_data <- all_data[
  ,
  .(
    Genes = paste(
      unique(
        Genes[
          !is.na(Genes) &
            Genes != ""
        ]
      ),
      collapse = ";"
    ),

    Protein_names = if (
      "Protein_names" %in% names(all_data)
    ) {
      paste(
        unique(
          Protein_names[
            !is.na(Protein_names) &
              Protein_names != ""
          ]
        ),
        collapse = ";"
      )
    } else {
      NA_character_
    },

    Peptide_LFQ = safe_median(
      Peptide_LFQ
    ),

    Peptide_Intensity = sum(
      Peptide_Intensity,
      na.rm = TRUE
    ),

    N_precursors = sum(
      N_precursors,
      na.rm = TRUE
    ),

    N_precursors_proteotypic = if (
      "N_precursors_proteotypic" %in% names(all_data)
    ) {
      sum(
        N_precursors_proteotypic,
        na.rm = TRUE
      )
    } else {
      NA_real_
    }
  ),
  by = .(
    Dataset,
    Run,
    Sample,
    Condition,
    Replicate,
    Protein_group,
    Peptide_sequence,
    Peptide_key,
    Sequence_key,
    Dataset_sample
  )
]

rm(all_data)

invisible(gc())

# Dataset sample counts --------------------------------------------------

sample_counts <- peptide_data[
  ,
  .(
    N_samples = uniqueN(Sample),
    N_runs = uniqueN(Run)
  ),
  by = Dataset
]

# Overall dataset summary ------------------------------------------------

message("Calculating dataset summaries...")

dataset_summary <- peptide_data[
  ,
  .(
    N_runs = uniqueN(Run),

    N_samples = uniqueN(Sample),

    N_conditions = uniqueN(Condition),

    N_proteins = uniqueN(
      Protein_group
    ),

    N_peptide_protein_pairs = uniqueN(
      Peptide_key
    ),

    N_unique_sequences = uniqueN(
      Peptide_sequence
    ),

    N_peptide_sample_observations = .N,

    Total_precursor_observations = sum(
      N_precursors,
      na.rm = TRUE
    ),

    Median_peptide_LFQ = safe_median(
      Peptide_LFQ
    ),

    Median_peptide_intensity = safe_median(
      Peptide_Intensity
    ),

    Median_precursors_per_peptide_observation =
      safe_median(
        N_precursors
      )
  ),
  by = Dataset
]

# Correct dataset ordering -----------------------------------------------

dataset_order <- c(
  "Savitski",
  "E260706",
  "E260718"
)

dataset_summary[
  ,
  Dataset_order := match(
    Dataset,
    dataset_order
  )
]

setorder(
  dataset_summary,
  Dataset_order,
  na.last = TRUE
)

dataset_summary[
  ,
  Dataset_order := NULL
]

fwrite(
  dataset_summary,
  file.path(
    output_dir,
    "dataset_summary.csv"
  )
)

print(dataset_summary)

# Sample/run-level coverage ---------------------------------------------

message("Calculating sample-level summaries...")

sample_summary <- peptide_data[
  ,
  .(
    N_proteins = uniqueN(
      Protein_group
    ),

    N_peptide_protein_pairs = uniqueN(
      Peptide_key
    ),

    N_unique_sequences = uniqueN(
      Peptide_sequence
    ),

    Total_precursor_observations = sum(
      N_precursors,
      na.rm = TRUE
    ),

    Median_precursors_per_peptide = safe_median(
      N_precursors
    ),

    Median_peptide_intensity = safe_median(
      Peptide_Intensity
    ),

    Total_peptide_intensity = sum(
      Peptide_Intensity,
      na.rm = TRUE
    )
  ),
  by = .(
    Dataset,
    Run,
    Sample,
    Condition,
    Replicate
  )
]

sample_summary[
  ,
  Dataset_order := match(
    Dataset,
    dataset_order
  )
]

setorder(
  sample_summary,
  Dataset_order,
  Condition,
  Replicate,
  Sample,
  na.last = TRUE
)

sample_summary[
  ,
  Dataset_order := NULL
]

fwrite(
  sample_summary,
  file.path(
    output_dir,
    "sample_level_summary.csv"
  )
)

# Protein-level run summary ---------------------------------------------

message("Calculating protein-level summaries...")

protein_run <- peptide_data[
  ,
  .(
    Genes = paste(
      unique(
        Genes[
          !is.na(Genes) &
            Genes != ""
        ]
      ),
      collapse = ";"
    ),

    N_peptides = uniqueN(
      Peptide_key
    ),

    N_unique_sequences = uniqueN(
      Peptide_sequence
    ),

    Total_protein_intensity = sum(
      Peptide_Intensity,
      na.rm = TRUE
    ),

    Median_peptide_LFQ = safe_median(
      Peptide_LFQ
    ),

    Total_precursor_observations = sum(
      N_precursors,
      na.rm = TRUE
    ),

    Median_precursors_per_peptide = safe_median(
      N_precursors
    )
  ),
  by = .(
    Dataset,
    Run,
    Sample,
    Condition,
    Replicate,
    Protein_group
  )
]

fwrite(
  protein_run,
  file.path(
    output_dir,
    "protein_by_run_summary.csv"
  )
)

# Protein dataset summary ------------------------------------------------

protein_dataset <- protein_run[
  ,
  .(
    Genes = paste(
      unique(
        Genes[
          !is.na(Genes) &
            Genes != ""
        ]
      ),
      collapse = ";"
    ),

    N_samples_detected = uniqueN(
      Sample
    ),

    Median_peptides_per_sample = safe_median(
      N_peptides
    ),

    Maximum_peptides_in_any_sample = safe_max(
      N_peptides
    ),

    Median_protein_intensity = safe_median(
      Total_protein_intensity
    ),

    Median_precursor_observations = safe_median(
      Total_precursor_observations
    )
  ),
  by = .(
    Dataset,
    Protein_group
  )
]

protein_dataset <- merge(
  protein_dataset,
  sample_counts[
    ,
    .(
      Dataset,
      N_total_samples = N_samples
    )
  ],
  by = "Dataset",
  all.x = TRUE
)

protein_dataset[
  ,
  Detection_fraction :=
    N_samples_detected /
    N_total_samples
]

fwrite(
  protein_dataset,
  file.path(
    output_dir,
    "protein_dataset_summary.csv"
  )
)

# Peptide dataset summary ------------------------------------------------

message("Calculating peptide-level summaries...")

peptide_dataset <- peptide_data[
  ,
  .(
    Genes = paste(
      unique(
        Genes[
          !is.na(Genes) &
            Genes != ""
        ]
      ),
      collapse = ";"
    ),

    N_samples_detected = uniqueN(
      Sample
    ),

    Median_peptide_LFQ = safe_median(
      Peptide_LFQ
    ),

    Median_peptide_intensity = safe_median(
      Peptide_Intensity
    ),

    Median_precursors = safe_median(
      N_precursors
    ),

    Maximum_precursors = safe_max(
      N_precursors
    )
  ),
  by = .(
    Dataset,
    Protein_group,
    Peptide_sequence,
    Peptide_key
  )
]

peptide_dataset <- merge(
  peptide_dataset,
  sample_counts[
    ,
    .(
      Dataset,
      N_total_samples = N_samples
    )
  ],
  by = "Dataset",
  all.x = TRUE
)

peptide_dataset[
  ,
  Detection_fraction :=
    N_samples_detected /
    N_total_samples
]

fwrite(
  peptide_dataset,
  file.path(
    output_dir,
    "peptide_dataset_summary.csv"
  )
)

# Peptides per protein ---------------------------------------------------

peptides_per_protein <- peptide_dataset[
  ,
  .(
    N_peptides = uniqueN(
      Peptide_key
    ),

    N_consistent_peptides = uniqueN(
      Peptide_key[
        Detection_fraction >=
          consistent_detection_fraction
      ]
    )
  ),
  by = .(
    Dataset,
    Protein_group
  )
]

peptides_per_protein_summary <- peptides_per_protein[
  ,
  .(
    N_proteins = .N,

    Median_peptides_per_protein = as.double(median(
      N_peptides,
      na.rm = TRUE
    )),

    Mean_peptides_per_protein = mean(
      N_peptides,
      na.rm = TRUE
    ),

    Proteins_with_1_peptide = sum(
      N_peptides == 1,
      na.rm = TRUE
    ),

    Proteins_with_2plus_peptides = sum(
      N_peptides >= 2,
      na.rm = TRUE
    ),

    Proteins_with_3plus_peptides = sum(
      N_peptides >= 3,
      na.rm = TRUE
    ),

    Percent_with_2plus_peptides =
      100 *
      mean(
        N_peptides >= 2,
        na.rm = TRUE
      ),

    Percent_with_3plus_peptides =
      100 *
      mean(
        N_peptides >= 3,
        na.rm = TRUE
      )
  ),
  by = Dataset
]

peptides_per_protein_summary[
  ,
  Dataset_order := match(
    Dataset,
    dataset_order
  )
]

setorder(
  peptides_per_protein_summary,
  Dataset_order,
  na.last = TRUE
)

peptides_per_protein_summary[
  ,
  Dataset_order := NULL
]

fwrite(
  peptides_per_protein_summary,
  file.path(
    output_dir,
    "peptides_per_protein_summary.csv"
  )
)

# Create dataset sets ----------------------------------------------------

protein_sets <- lapply(
  dataset_order,
  function(dataset_name) {
    unique(
      peptide_data[
        Dataset == dataset_name,
        Protein_group
      ]
    )
  }
)

names(protein_sets) <- dataset_order

peptide_sets <- lapply(
  dataset_order,
  function(dataset_name) {
    unique(
      peptide_data[
        Dataset == dataset_name,
        Peptide_key
      ]
    )
  }
)

names(peptide_sets) <- dataset_order

sequence_sets <- lapply(
  dataset_order,
  function(dataset_name) {
    unique(
      peptide_data[
        Dataset == dataset_name,
        Sequence_key
      ]
    )
  }
)

names(sequence_sets) <- dataset_order

# Pairwise overlap -------------------------------------------------------

dataset_pairs <- data.table(
  Dataset_1 = c(
    "Savitski",
    "Savitski",
    "E260706"
  ),
  Dataset_2 = c(
    "E260706",
    "E260718",
    "E260718"
  )
)

pairwise_overlap <- dataset_pairs[
  ,
  {
    protein_1 <- protein_sets[[Dataset_1]]
    protein_2 <- protein_sets[[Dataset_2]]

    peptide_1 <- peptide_sets[[Dataset_1]]
    peptide_2 <- peptide_sets[[Dataset_2]]

    sequence_1 <- sequence_sets[[Dataset_1]]
    sequence_2 <- sequence_sets[[Dataset_2]]

    list(
      Protein_overlap = length(
        intersect(
          protein_1,
          protein_2
        )
      ),

      Protein_Jaccard = jaccard_similarity(
        protein_1,
        protein_2
      ),

      Peptide_overlap = length(
        intersect(
          peptide_1,
          peptide_2
        )
      ),

      Peptide_Jaccard = jaccard_similarity(
        peptide_1,
        peptide_2
      ),

      Sequence_overlap = length(
        intersect(
          sequence_1,
          sequence_2
        )
      ),

      Sequence_Jaccard = jaccard_similarity(
        sequence_1,
        sequence_2
      )
    )
  },
  by = .(
    Dataset_1,
    Dataset_2
  )
]

fwrite(
  pairwise_overlap,
  file.path(
    output_dir,
    "pairwise_overlap.csv"
  )
)

# Savitski benchmark recovery -------------------------------------------

message("Calculating Savitski benchmark recovery...")

benchmark_recovery_table <- rbindlist(
  lapply(
    c(
      "E260706",
      "E260718"
    ),
    function(test_dataset) {

      data.table(
        Dataset = test_dataset,

        Proteins_detected = length(
          protein_sets[[test_dataset]]
        ),

        Savitski_proteins = length(
          protein_sets[["Savitski"]]
        ),

        Shared_proteins = length(
          intersect(
            protein_sets[[test_dataset]],
            protein_sets[["Savitski"]]
          )
        ),

        Protein_benchmark_recovery_percent =
          benchmark_recovery(
            protein_sets[[test_dataset]],
            protein_sets[["Savitski"]]
          ),

        Protein_precision_percent =
          precision_against_benchmark(
            protein_sets[[test_dataset]],
            protein_sets[["Savitski"]]
          ),

        Peptides_detected = length(
          peptide_sets[[test_dataset]]
        ),

        Savitski_peptides = length(
          peptide_sets[["Savitski"]]
        ),

        Shared_peptides = length(
          intersect(
            peptide_sets[[test_dataset]],
            peptide_sets[["Savitski"]]
          )
        ),

        Peptide_benchmark_recovery_percent =
          benchmark_recovery(
            peptide_sets[[test_dataset]],
            peptide_sets[["Savitski"]]
          ),

        Peptide_precision_percent =
          precision_against_benchmark(
            peptide_sets[[test_dataset]],
            peptide_sets[["Savitski"]]
          ),

        Sequences_detected = length(
          sequence_sets[[test_dataset]]
        ),

        Savitski_sequences = length(
          sequence_sets[["Savitski"]]
        ),

        Shared_sequences = length(
          intersect(
            sequence_sets[[test_dataset]],
            sequence_sets[["Savitski"]]
          )
        ),

        Sequence_benchmark_recovery_percent =
          benchmark_recovery(
            sequence_sets[[test_dataset]],
            sequence_sets[["Savitski"]]
          )
      )
    }
  )
)

fwrite(
  benchmark_recovery_table,
  file.path(
    output_dir,
    "Savitski_benchmark_recovery.csv"
  )
)

print(benchmark_recovery_table)

# Protein presence matrix ------------------------------------------------

protein_presence <- unique(
  peptide_data[
    ,
    .(
      Protein_group,
      Dataset
    )
  ]
)

protein_presence[
  ,
  Present := TRUE
]

protein_presence <- dcast(
  protein_presence,
  Protein_group ~ Dataset,
  value.var = "Present",
  fill = FALSE
)

for (dataset_name in dataset_order) {

  if (!dataset_name %in% names(protein_presence)) {
    protein_presence[
      ,
      (dataset_name) := FALSE
    ]
  }
}

protein_presence[
  ,
  Presence_pattern := fcase(
    Savitski &
      E260706 &
      E260718,
    "All three datasets",

    Savitski &
      E260706 &
      !E260718,
    "Savitski + E260706",

    Savitski &
      !E260706 &
      E260718,
    "Savitski + E260718",

    !Savitski &
      E260706 &
      E260718,
    "E260706 + E260718",

    Savitski &
      !E260706 &
      !E260718,
    "Savitski only",

    !Savitski &
      E260706 &
      !E260718,
    "E260706 only",

    !Savitski &
      !E260706 &
      E260718,
    "E260718 only",

    default = "Other"
  )
]

protein_pattern_counts <- protein_presence[
  ,
  .N,
  by = Presence_pattern
][
  order(-N)
]

fwrite(
  protein_presence,
  file.path(
    output_dir,
    "protein_presence_matrix.csv"
  )
)

fwrite(
  protein_pattern_counts,
  file.path(
    output_dir,
    "protein_presence_pattern_counts.csv"
  )
)

# Peptide presence matrix ------------------------------------------------

peptide_presence <- unique(
  peptide_data[
    ,
    .(
      Peptide_key,
      Protein_group,
      Peptide_sequence,
      Dataset
    )
  ]
)

peptide_presence[
  ,
  Present := TRUE
]

peptide_presence <- dcast(
  peptide_presence,
  Peptide_key +
    Protein_group +
    Peptide_sequence ~ Dataset,
  value.var = "Present",
  fill = FALSE
)

for (dataset_name in dataset_order) {

  if (!dataset_name %in% names(peptide_presence)) {
    peptide_presence[
      ,
      (dataset_name) := FALSE
    ]
  }
}

peptide_presence[
  ,
  Presence_pattern := fcase(
    Savitski &
      E260706 &
      E260718,
    "All three datasets",

    Savitski &
      E260706 &
      !E260718,
    "Savitski + E260706",

    Savitski &
      !E260706 &
      E260718,
    "Savitski + E260718",

    !Savitski &
      E260706 &
      E260718,
    "E260706 + E260718",

    Savitski &
      !E260706 &
      !E260718,
    "Savitski only",

    !Savitski &
      E260706 &
      !E260718,
    "E260706 only",

    !Savitski &
      !E260706 &
      E260718,
    "E260718 only",

    default = "Other"
  )
]

peptide_pattern_counts <- peptide_presence[
  ,
  .N,
  by = Presence_pattern
][
  order(-N)
]

fwrite(
  peptide_presence,
  file.path(
    output_dir,
    "peptide_presence_matrix.csv"
  )
)

fwrite(
  peptide_pattern_counts,
  file.path(
    output_dir,
    "peptide_presence_pattern_counts.csv"
  )
)

# Missing Savitski proteins and peptides ---------------------------------

for (test_dataset in c(
  "E260706",
  "E260718"
)) {

  missing_proteins <- setdiff(
    protein_sets[["Savitski"]],
    protein_sets[[test_dataset]]
  )

  missing_protein_table <- unique(
    peptide_data[
      Dataset == "Savitski" &
        Protein_group %in% missing_proteins,
      .(
        Protein_group,
        Genes
      )
    ]
  )

  fwrite(
    missing_protein_table,
    file.path(
      output_dir,
      paste0(
        "Savitski_proteins_missing_from_",
        test_dataset,
        ".csv"
      )
    )
  )

  missing_peptides <- setdiff(
    peptide_sets[["Savitski"]],
    peptide_sets[[test_dataset]]
  )

  missing_peptide_table <- unique(
    peptide_data[
      Dataset == "Savitski" &
        Peptide_key %in% missing_peptides,
      .(
        Protein_group,
        Genes,
        Peptide_sequence,
        Peptide_key
      )
    ]
  )

  fwrite(
    missing_peptide_table,
    file.path(
      output_dir,
      paste0(
        "Savitski_peptides_missing_from_",
        test_dataset,
        ".csv"
      )
    )
  )

  unique_proteins <- setdiff(
    protein_sets[[test_dataset]],
    protein_sets[["Savitski"]]
  )

  unique_protein_table <- unique(
    peptide_data[
      Dataset == test_dataset &
        Protein_group %in% unique_proteins,
      .(
        Protein_group,
        Genes
      )
    ]
  )

  fwrite(
    unique_protein_table,
    file.path(
      output_dir,
      paste0(
        test_dataset,
        "_proteins_not_in_Savitski.csv"
      )
    )
  )

  unique_peptides <- setdiff(
    peptide_sets[[test_dataset]],
    peptide_sets[["Savitski"]]
  )

  unique_peptide_table <- unique(
    peptide_data[
      Dataset == test_dataset &
        Peptide_key %in% unique_peptides,
      .(
        Protein_group,
        Genes,
        Peptide_sequence,
        Peptide_key
      )
    ]
  )

  fwrite(
    unique_peptide_table,
    file.path(
      output_dir,
      paste0(
        test_dataset,
        "_peptides_not_in_Savitski.csv"
      )
    )
  )
}

# Missingness ------------------------------------------------------------

protein_missingness <- copy(
  protein_dataset
)

protein_missingness[
  ,
  Missing_fraction :=
    1 - Detection_fraction
]

fwrite(
  protein_missingness,
  file.path(
    output_dir,
    "protein_missingness.csv"
  )
)

peptide_missingness <- copy(
  peptide_dataset
)

peptide_missingness[
  ,
  Missing_fraction :=
    1 - Detection_fraction
]

fwrite(
  peptide_missingness,
  file.path(
    output_dir,
    "peptide_missingness.csv"
  )
)

missingness_summary <- rbindlist(
  list(
    protein_missingness[
      ,
      .(
        Entity = "Protein",

        Median_detection_fraction = median(
          Detection_fraction,
          na.rm = TRUE
        ),

        Median_missing_fraction = median(
          Missing_fraction,
          na.rm = TRUE
        ),

        Percent_detected_in_at_least_half_samples =
          100 *
          mean(
            Detection_fraction >= 0.5,
            na.rm = TRUE
          ),

        Percent_detected_in_all_samples =
          100 *
          mean(
            Detection_fraction == 1,
            na.rm = TRUE
          )
      ),
      by = Dataset
    ],

    peptide_missingness[
      ,
      .(
        Entity = "Peptide",

        Median_detection_fraction = median(
          Detection_fraction,
          na.rm = TRUE
        ),

        Median_missing_fraction = median(
          Missing_fraction,
          na.rm = TRUE
        ),

        Percent_detected_in_at_least_half_samples =
          100 *
          mean(
            Detection_fraction >= 0.5,
            na.rm = TRUE
          ),

        Percent_detected_in_all_samples =
          100 *
          mean(
            Detection_fraction == 1,
            na.rm = TRUE
          )
      ),
      by = Dataset
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  missingness_summary,
  file.path(
    output_dir,
    "missingness_summary.csv"
  )
)

# Replicate CV -----------------------------------------------------------

message("Calculating replicate CVs...")

protein_cv <- protein_run[
  ,
  .(
    N_replicates = uniqueN(
      Replicate
    ),

    Protein_CV_percent = safe_cv(
      Total_protein_intensity
    ),

    Mean_protein_intensity = safe_mean(
      Total_protein_intensity
    )
  ),
  by = .(
    Dataset,
    Condition,
    Protein_group
  )
]

protein_cv <- protein_cv[
  N_replicates >= 2 &
    !is.na(Protein_CV_percent)
]

fwrite(
  protein_cv,
  file.path(
    output_dir,
    "protein_replicate_CV.csv"
  )
)

protein_cv_summary <- protein_cv[
  ,
  .(
    N_proteins_with_CV = .N,

    Median_CV_percent = median(
      Protein_CV_percent,
      na.rm = TRUE
    ),

    Mean_CV_percent = mean(
      Protein_CV_percent,
      na.rm = TRUE
    ),

    Percent_CV_below_10 =
      100 *
      mean(
        Protein_CV_percent < 10,
        na.rm = TRUE
      ),

    Percent_CV_below_20 =
      100 *
      mean(
        Protein_CV_percent < 20,
        na.rm = TRUE
      ),

    Percent_CV_below_30 =
      100 *
      mean(
        Protein_CV_percent < 30,
        na.rm = TRUE
      )
  ),
  by = .(
    Dataset,
    Condition
  )
]

fwrite(
  protein_cv_summary,
  file.path(
    output_dir,
    "protein_replicate_CV_summary.csv"
  )
)

peptide_cv <- peptide_data[
  ,
  .(
    N_replicates = uniqueN(
      Replicate
    ),

    Peptide_CV_percent = safe_cv(
      Peptide_Intensity
    ),

    Mean_peptide_intensity = safe_mean(
      Peptide_Intensity
    )
  ),
  by = .(
    Dataset,
    Condition,
    Protein_group,
    Peptide_sequence,
    Peptide_key
  )
]

peptide_cv <- peptide_cv[
  N_replicates >= 2 &
    !is.na(Peptide_CV_percent)
]

fwrite(
  peptide_cv,
  file.path(
    output_dir,
    "peptide_replicate_CV.csv"
  )
)

peptide_cv_summary <- peptide_cv[
  ,
  .(
    N_peptides_with_CV = .N,

    Median_CV_percent = median(
      Peptide_CV_percent,
      na.rm = TRUE
    ),

    Mean_CV_percent = mean(
      Peptide_CV_percent,
      na.rm = TRUE
    ),

    Percent_CV_below_10 =
      100 *
      mean(
        Peptide_CV_percent < 10,
        na.rm = TRUE
      ),

    Percent_CV_below_20 =
      100 *
      mean(
        Peptide_CV_percent < 20,
        na.rm = TRUE
      ),

    Percent_CV_below_30 =
      100 *
      mean(
        Peptide_CV_percent < 30,
        na.rm = TRUE
      )
  ),
  by = .(
    Dataset,
    Condition
  )
]

fwrite(
  peptide_cv_summary,
  file.path(
    output_dir,
    "peptide_replicate_CV_summary.csv"
  )
)

# Common peptides across all datasets -----------------------------------

common_all_peptides <- Reduce(
  intersect,
  peptide_sets[
    c(
      "Savitski",
      "E260706",
      "E260718"
    )
  ]
)

common_peptide_abundance <- peptide_dataset[
  Peptide_key %in% common_all_peptides,
  .(
    Dataset,
    Protein_group,
    Peptide_sequence,
    Peptide_key,
    Median_peptide_intensity,
    Median_peptide_LFQ,
    Median_precursors
  )
]

common_peptide_intensity_wide <- dcast(
  common_peptide_abundance,
  Protein_group +
    Peptide_sequence +
    Peptide_key ~ Dataset,
  value.var = "Median_peptide_intensity"
)

fwrite(
  common_peptide_intensity_wide,
  file.path(
    output_dir,
    "common_peptide_median_intensities.csv"
  )
)

# Common-peptide intensity correlations ---------------------------------

correlation_results <- rbindlist(
  lapply(
    c(
      "E260706",
      "E260718"
    ),
    function(test_dataset) {

      required_columns <- c(
        test_dataset,
        "Savitski"
      )

      if (!all(
        required_columns %in%
          names(common_peptide_intensity_wide)
      )) {

        return(
          data.table(
            Dataset = test_dataset,
            N_common_peptides = 0,
            Pearson_r = NA_real_,
            Spearman_rho = NA_real_
          )
        )
      }

      x <- common_peptide_intensity_wide[
        !is.na(get(test_dataset)) &
          !is.na(Savitski) &
          get(test_dataset) > 0 &
          Savitski > 0
      ]

      if (nrow(x) < 3) {

        return(
          data.table(
            Dataset = test_dataset,
            N_common_peptides = nrow(x),
            Pearson_r = NA_real_,
            Spearman_rho = NA_real_
          )
        )
      }

      data.table(
        Dataset = test_dataset,

        N_common_peptides = nrow(x),

        Pearson_r = cor(
          log2(
            x[[test_dataset]]
          ),
          log2(
            x[["Savitski"]]
          ),
          method = "pearson",
          use = "complete.obs"
        ),

        Spearman_rho = cor(
          log2(
            x[[test_dataset]]
          ),
          log2(
            x[["Savitski"]]
          ),
          method = "spearman",
          use = "complete.obs"
        )
      )
    }
  )
)

fwrite(
  correlation_results,
  file.path(
    output_dir,
    "common_peptide_intensity_correlations.csv"
  )
)

# Shared protein peptide depth ------------------------------------------

shared_proteins_all <- Reduce(
  intersect,
  protein_sets[
    c(
      "Savitski",
      "E260706",
      "E260718"
    )
  ]
)

shared_protein_depth <- peptides_per_protein[
  Protein_group %in% shared_proteins_all
]

shared_protein_depth_wide <- dcast(
  shared_protein_depth,
  Protein_group ~ Dataset,
  value.var = "N_peptides"
)

if (
  all(
    c(
      "Savitski",
      "E260706"
    ) %in%
    names(shared_protein_depth_wide)
  )
) {

  shared_protein_depth_wide[
    ,
    E260706_minus_Savitski :=
      E260706 - Savitski
  ]
}

if (
  all(
    c(
      "Savitski",
      "E260718"
    ) %in%
    names(shared_protein_depth_wide)
  )
) {

  shared_protein_depth_wide[
    ,
    E260718_minus_Savitski :=
      E260718 - Savitski
  ]
}

fwrite(
  shared_protein_depth_wide,
  file.path(
    output_dir,
    "shared_protein_peptide_depth.csv"
  )
)

# Diagnostic summary -----------------------------------------------------

dataset_precursor_summary <- peptide_dataset[
  ,
  .(
    Median_precursors_per_peptide =
      median(
        Median_precursors,
        na.rm = TRUE
      )
  ),
  by = Dataset
]

diagnostic_summary <- merge(
  benchmark_recovery_table,
  peptides_per_protein_summary[
    ,
    .(
      Dataset,
      Median_peptides_per_protein,
      Percent_with_2plus_peptides,
      Percent_with_3plus_peptides
    )
  ],
  by = "Dataset",
  all.x = TRUE
)

diagnostic_summary <- merge(
  diagnostic_summary,
  dataset_precursor_summary,
  by = "Dataset",
  all.x = TRUE
)

diagnostic_summary[
  ,
  Coverage_interpretation := fcase(
    Protein_benchmark_recovery_percent >= 90,
    "Protein recovery is close to benchmark",

    Protein_benchmark_recovery_percent >= 75,
    "Moderate loss of benchmark proteins",

    default =
      "Substantial loss of benchmark proteins"
  )
]

diagnostic_summary[
  ,
  Peptide_interpretation := fcase(
    Peptide_benchmark_recovery_percent >= 80,
    "Peptide recovery is relatively strong",

    Peptide_benchmark_recovery_percent >= 60,
    "Moderate loss of benchmark peptides",

    default =
      "Large loss of benchmark peptides"
  )
]

diagnostic_summary[
  ,
  Suggested_focus := fcase(
    Protein_benchmark_recovery_percent < 75 &
      Peptide_benchmark_recovery_percent < 60,
    paste(
      "Investigate sample preparation, peptide recovery,",
      "injection amount, chromatography and DIA acquisition depth."
    ),

    Protein_benchmark_recovery_percent >= 75 &
      Peptide_benchmark_recovery_percent < 60,
    paste(
      "Protein coverage is acceptable but peptide depth is low;",
      "inspect digestion, peptide loss and MS/MS sampling."
    ),

    default = paste(
      "Coverage is reasonable; focus on replicate CV, missingness,",
      "intensity range and quantitative agreement."
    )
  )
]

fwrite(
  diagnostic_summary,
  file.path(
    output_dir,
    "diagnostic_summary.csv"
  )
)

print(diagnostic_summary)

##########################################################################

# Plots

##########################################################################

# Plot 1: proteins per sample --------------------------------------------

p_proteins_per_sample <- ggplot(
  sample_summary,
  aes(
    x = Dataset,
    y = N_proteins
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0
  ) +
  labs(
    title = "Protein coverage per sample",
    x = NULL,
    y = "Number of protein groups"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_proteins_per_sample,
  "01_proteins_per_sample.png"
)

# Plot 2: peptides per sample --------------------------------------------

p_peptides_per_sample <- ggplot(
  sample_summary,
  aes(
    x = Dataset,
    y = N_peptide_protein_pairs
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0
  ) +
  labs(
    title = "Peptide coverage per sample",
    x = NULL,
    y = "Number of peptide-protein pairs"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_peptides_per_sample,
  "02_peptides_per_sample.png"
)

# Plot 3: precursor observations per sample ------------------------------

p_precursors_per_sample <- ggplot(
  sample_summary,
  aes(
    x = Dataset,
    y = Total_precursor_observations
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0
  ) +
  labs(
    title = "Precursor observations supporting peptide quantification",
    subtitle = "Based on N_precursors, not unique Precursor.Id values",
    x = NULL,
    y = "Total precursor observations"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_precursors_per_sample,
  "03_precursor_observations_per_sample.png"
)

# Plot 4: benchmark recovery ---------------------------------------------

benchmark_metrics_long <- melt(
  benchmark_recovery_table,
  id.vars = "Dataset",
  measure.vars = c(
    "Protein_benchmark_recovery_percent",
    "Peptide_benchmark_recovery_percent",
    "Sequence_benchmark_recovery_percent"
  ),
  variable.name = "Metric",
  value.name = "Value"
)

p_benchmark_recovery <- ggplot(
  benchmark_metrics_long,
  aes(
    x = Dataset,
    y = Value,
    fill = Metric
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.8
    )
  ) +
  geom_hline(
    yintercept = 100,
    linetype = "dashed"
  ) +
  labs(
    title = "Recovery of the Savitski benchmark",
    x = NULL,
    y = "Savitski entities recovered (%)",
    fill = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom"
  )

save_plot(
  p_benchmark_recovery,
  "04_Savitski_benchmark_recovery.png",
  width = 10,
  height = 6
)

# Plot 5: peptides per protein -------------------------------------------

peptide_depth_limit <- quantile(
  peptides_per_protein$N_peptides,
  0.99,
  na.rm = TRUE
)

p_peptides_per_protein <- ggplot(
  peptides_per_protein[
    N_peptides <= peptide_depth_limit
  ],
  aes(
    x = Dataset,
    y = N_peptides
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  labs(
    title = "Peptide depth per protein",
    subtitle = "Top 1% removed from the display only",
    x = NULL,
    y = "Distinct peptides per protein"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_peptides_per_protein,
  "05_peptides_per_protein.png"
)

# Plot 6: peptide intensity distributions --------------------------------

p_intensity_distribution <- ggplot(
  peptide_data,
  aes(
    x = log2(
      Peptide_Intensity
    ),
    group = Dataset,
    linetype = Dataset
  )
) +
  geom_density(
    linewidth = 0.9,
    na.rm = TRUE
  ) +
  labs(
    title = "Peptide intensity distributions",
    x = "log2 peptide intensity",
    y = "Density",
    linetype = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom"
  )

save_plot(
  p_intensity_distribution,
  "06_peptide_intensity_distribution.png"
)

# Plot 7: precursor support ----------------------------------------------

precursor_limit <- quantile(
  peptide_data$N_precursors,
  0.99,
  na.rm = TRUE
)

p_precursor_support <- ggplot(
  peptide_data[
    N_precursors <= precursor_limit
  ],
  aes(
    x = Dataset,
    y = N_precursors
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  labs(
    title = "Precursor observations per peptide",
    subtitle = "Top 1% removed from the display only",
    x = NULL,
    y = "N_precursors"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_precursor_support,
  "07_precursor_support_per_peptide.png"
)

# Plot 8: protein detection fraction ------------------------------------

p_protein_detection <- ggplot(
  protein_missingness,
  aes(
    x = Detection_fraction,
    linetype = Dataset
  )
) +
  geom_density(
    linewidth = 0.9,
    na.rm = TRUE
  ) +
  labs(
    title = "Protein detection consistency",
    x = "Fraction of samples containing the protein",
    y = "Density",
    linetype = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom"
  )

save_plot(
  p_protein_detection,
  "08_protein_detection_fraction.png"
)

# Plot 9: peptide detection fraction ------------------------------------

p_peptide_detection <- ggplot(
  peptide_missingness,
  aes(
    x = Detection_fraction,
    linetype = Dataset
  )
) +
  geom_density(
    linewidth = 0.9,
    na.rm = TRUE
  ) +
  labs(
    title = "Peptide detection consistency",
    x = "Fraction of samples containing the peptide",
    y = "Density",
    linetype = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom"
  )

save_plot(
  p_peptide_detection,
  "09_peptide_detection_fraction.png"
)

# Plot 10: protein replicate CV -----------------------------------------

if (nrow(protein_cv) > 0) {

  protein_cv_limit <- quantile(
    protein_cv$Protein_CV_percent,
    0.95,
    na.rm = TRUE
  )

  p_protein_cv <- ggplot(
    protein_cv[
      Protein_CV_percent <=
        protein_cv_limit
    ],
    aes(
      x = Dataset,
      y = Protein_CV_percent
    )
  ) +
    geom_boxplot(
      outlier.shape = NA
    ) +
    geom_hline(
      yintercept = 20,
      linetype = "dashed"
    ) +
    labs(
      title = "Protein-level replicate variability",
      subtitle = "Top 5% removed from the display only",
      x = NULL,
      y = "Protein CV (%)"
    ) +
    theme_classic(
      base_size = 12
    )

  save_plot(
    p_protein_cv,
    "10_protein_replicate_CV.png"
  )
}

# Plot 11: peptide replicate CV -----------------------------------------

if (nrow(peptide_cv) > 0) {

  peptide_cv_limit <- quantile(
    peptide_cv$Peptide_CV_percent,
    0.95,
    na.rm = TRUE
  )

  p_peptide_cv <- ggplot(
    peptide_cv[
      Peptide_CV_percent <=
        peptide_cv_limit
    ],
    aes(
      x = Dataset,
      y = Peptide_CV_percent
    )
  ) +
    geom_boxplot(
      outlier.shape = NA
    ) +
    geom_hline(
      yintercept = 20,
      linetype = "dashed"
    ) +
    labs(
      title = "Peptide-level replicate variability",
      subtitle = "Top 5% removed from the display only",
      x = NULL,
      y = "Peptide CV (%)"
    ) +
    theme_classic(
      base_size = 12
    )

  save_plot(
    p_peptide_cv,
    "11_peptide_replicate_CV.png"
  )
}

# Plot 12: common peptide abundance versus Savitski ----------------------

for (test_dataset in c(
  "E260706",
  "E260718"
)) {

  if (
    all(
      c(
        test_dataset,
        "Savitski"
      ) %in%
      names(
        common_peptide_intensity_wide
      )
    )
  ) {

    plot_data <- common_peptide_intensity_wide[
      !is.na(get(test_dataset)) &
        !is.na(Savitski) &
        get(test_dataset) > 0 &
        Savitski > 0
    ]

    if (nrow(plot_data) >= 3) {

      pearson_r <- cor(
        log2(
          plot_data[[test_dataset]]
        ),
        log2(
          plot_data[["Savitski"]]
        ),
        method = "pearson",
        use = "complete.obs"
      )

      p_common_intensity <- ggplot(
        plot_data,
        aes(
          x = log2(Savitski),
          y = log2(
            .data[[test_dataset]]
          )
        )
      ) +
        geom_point(
          alpha = 0.25,
          size = 0.8
        ) +
        geom_smooth(
          method = "lm",
          se = FALSE
        ) +
        labs(
          title = paste(
            test_dataset,
            "versus Savitski common peptides"
          ),

          subtitle = paste0(
            "Pearson r = ",
            round(
              pearson_r,
              3
            ),
            "; n = ",
            nrow(plot_data),
            " peptides"
          ),

          x = "Savitski median log2 peptide intensity",

          y = paste0(
            test_dataset,
            " median log2 peptide intensity"
          )
        ) +
        theme_classic(
          base_size = 12
        )

      save_plot(
        p_common_intensity,
        paste0(
          "12_",
          test_dataset,
          "_vs_Savitski_common_peptides.png"
        )
      )
    }
  }
}

# Plot 13: protein presence patterns ------------------------------------

p_protein_patterns <- ggplot(
  protein_pattern_counts,
  aes(
    x = reorder(
      Presence_pattern,
      N
    ),
    y = N
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Protein presence across datasets",
    x = NULL,
    y = "Number of protein groups"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_protein_patterns,
  "13_protein_presence_patterns.png"
)

# Plot 14: peptide presence patterns ------------------------------------

p_peptide_patterns <- ggplot(
  peptide_pattern_counts,
  aes(
    x = reorder(
      Presence_pattern,
      N
    ),
    y = N
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Peptide presence across datasets",
    x = NULL,
    y = "Number of peptide-protein pairs"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot(
  p_peptide_patterns,
  "14_peptide_presence_patterns.png"
)

# Final console summary --------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("Peptide dataset comparison completed\n")
cat("============================================================\n")
cat("\n")

cat("Output directory:\n")
cat(
  normalizePath(
    output_dir
  ),
  "\n\n"
)

cat("Most important output files:\n")
cat("1. Savitski_benchmark_recovery.csv\n")
cat("2. diagnostic_summary.csv\n")
cat("3. dataset_summary.csv\n")
cat("4. sample_level_summary.csv\n")
cat("5. peptides_per_protein_summary.csv\n")
cat("6. protein_replicate_CV_summary.csv\n")
cat("7. peptide_replicate_CV_summary.csv\n")
cat("8. pairwise_overlap.csv\n")
cat("9. Savitski_proteins_missing_from_E260706.csv\n")
cat("10. Savitski_proteins_missing_from_E260718.csv\n")
cat("11. common_peptide_intensity_correlations.csv\n")
cat("\n")

cat(
  "Important limitation: the peptide quantification files contain ",
  "N_precursors but not Precursor.Id. Therefore, precursor identities, ",
  "charge-state overlap and precursor-specific recovery cannot be compared ",
  "from these files alone.\n"
)