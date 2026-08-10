#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tidyr)
library(ggplot2)

set.seed(123)

n_permutations <- 10000
p_value_threshold <- 0.05
minimum_person_edges <- 2L

output_dir <- file.path("output", "TODO-04-plate-effect")
relatedness_dir <- file.path("output", "relatedness")
task05_dir <- file.path("output", "TODO-05-location-era-stratified")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

#### HELPERS ####
clean_text <- function(x) {
  x <- str_squish(as.character(x))
  na_if(x, "")
}

normalize_individual_key <- function(x) {
  x <- clean_text(x)
  normalized <- x %>%
    str_to_upper() %>%
    str_replace_all("[^A-Z0-9]", "") %>%
    str_remove("^OCH")
  na_if(normalized, "")
}

first_nonmissing <- function(x) {
  values <- clean_text(x)
  values <- values[!is.na(values)]
  if (length(values) == 0) NA_character_ else values[[1]]
}

safe_mean <- function(x) {
  values <- x[!is.na(x)]
  if (length(values) == 0) NA_real_ else mean(values)
}

safe_median <- function(x) {
  values <- x[!is.na(x)]
  if (length(values) == 0) NA_real_ else median(values)
}

safe_max <- function(x) {
  values <- x[!is.na(x)]
  if (length(values) == 0) NA_real_ else max(values)
}

safe_quantile <- function(x, probability) {
  values <- x[!is.na(x)]
  if (length(values) == 0) {
    return(NA_real_)
  }
  as.numeric(quantile(values, probability, names = FALSE))
}

summarise_permutation <- function(null_values, observed_value) {
  valid <- null_values[!is.na(null_values)]
  if (is.na(observed_value) || length(valid) == 0) {
    return(tibble(
      n_valid_permutations = length(valid),
      permutation_mean = NA_real_,
      permutation_sd = NA_real_,
      permutation_lower_95 = NA_real_,
      permutation_upper_95 = NA_real_,
      enrichment_p_value = NA_real_,
      two_sided_p_value = NA_real_
    ))
  }

  permutation_mean <- mean(valid)
  tibble(
    n_valid_permutations = length(valid),
    permutation_mean = permutation_mean,
    permutation_sd = sd(valid),
    permutation_lower_95 = safe_quantile(valid, 0.025),
    permutation_upper_95 = safe_quantile(valid, 0.975),
    enrichment_p_value =
      (sum(valid >= observed_value) + 1) /
      (length(valid) + 1),
    two_sided_p_value =
      (
        sum(
          abs(valid - permutation_mean) >=
            abs(observed_value - permutation_mean)
        ) + 1
      ) /
      (length(valid) + 1)
  )
}

#### LOAD INPUTS ####
metadata_path <- file.path(
  relatedness_dir,
  "relatedness_master_metadata.csv"
)
relatedness_path <- file.path(
  relatedness_dir,
  "ngsremix_relatedness_pairs.csv"
)
neighbor_pairs_path <- file.path(
  task05_dir,
  "extraction_plate_location_era_observed_neighbor_pairs.csv"
)
task05_diagnostics_path <- file.path(
  task05_dir,
  "extraction_plate_location_era_diagnostics.csv"
)

required_files <- c(
  metadata_path,
  relatedness_path,
  neighbor_pairs_path
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Required input file(s) not found: ",
    paste(missing_files, collapse = ", ")
  )
}

metadata_raw <- read_csv(metadata_path, show_col_types = FALSE)
relatedness_raw <- read_csv(relatedness_path, show_col_types = FALSE)
neighbor_pairs_raw <- read_csv(
  neighbor_pairs_path,
  show_col_types = FALSE
)

metadata_required <- c(
  "individual_key",
  "tube_stuffer",
  "date_extracting"
)
neighbor_required <- c(
  "plate_key",
  "era",
  "location",
  "location_era",
  "individual_key1",
  "individual_key2",
  "row1",
  "col1",
  "row2",
  "col2",
  "relatedness"
)
relatedness_required <- c(
  "individual_key1",
  "individual_key2",
  "relatedness"
)

missing_metadata <- setdiff(metadata_required, names(metadata_raw))
missing_neighbors <- setdiff(neighbor_required, names(neighbor_pairs_raw))
missing_relatedness <- setdiff(relatedness_required, names(relatedness_raw))

if (length(missing_metadata) > 0) {
  stop(
    "Metadata is missing required column(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}
if (length(missing_neighbors) > 0) {
  stop(
    "Task 05 neighbor data are missing required column(s): ",
    paste(missing_neighbors, collapse = ", ")
  )
}
if (length(missing_relatedness) > 0) {
  stop(
    "Relatedness data are missing required column(s): ",
    paste(missing_relatedness, collapse = ", ")
  )
}

#### CLEAN METADATA AND RELATEDNESS ####
metadata_key <- metadata_raw %>%
  transmute(
    individual_key = normalize_individual_key(individual_key),
    tube_stuffer = clean_text(tube_stuffer),
    extraction_date = clean_text(date_extracting)
  ) %>%
  filter(!is.na(individual_key)) %>%
  group_by(individual_key) %>%
  summarise(
    tube_stuffer = first_nonmissing(tube_stuffer),
    extraction_date = first_nonmissing(extraction_date),
    n_tube_stuffer_values = n_distinct(
      tube_stuffer[!is.na(tube_stuffer)]
    ),
    n_extraction_date_values = n_distinct(
      extraction_date[!is.na(extraction_date)]
    ),
    .groups = "drop"
  ) %>%
  mutate(
    extraction_date = str_sub(extraction_date, 1, 10)
  )

relatedness_pairs <- relatedness_raw %>%
  transmute(
    key1 = normalize_individual_key(individual_key1),
    key2 = normalize_individual_key(individual_key2),
    relatedness = as.numeric(relatedness)
  ) %>%
  filter(
    !is.na(key1),
    !is.na(key2),
    key1 != key2
  ) %>%
  mutate(
    pair_a = pmin(key1, key2),
    pair_b = pmax(key1, key2),
    pair_id = paste(pair_a, pair_b, sep = "||")
  ) %>%
  group_by(pair_id) %>%
  summarise(
    relatedness = safe_mean(relatedness),
    .groups = "drop"
  )

relatedness_lookup <- setNames(
  relatedness_pairs$relatedness,
  relatedness_pairs$pair_id
)

get_pair_relatedness <- function(key_a, key_b) {
  pair_id <- paste(
    pmin(key_a, key_b),
    pmax(key_a, key_b),
    sep = "||"
  )
  unname(relatedness_lookup[pair_id])
}

#### ANNOTATE THE TASK 05 TWO-DIMENSIONAL NEIGHBOR GRAPH ####
neighbor_pairs <- neighbor_pairs_raw %>%
  transmute(
    plate_key,
    era,
    location,
    location_era,
    individual_key1 = normalize_individual_key(individual_key1),
    individual_key2 = normalize_individual_key(individual_key2),
    row1 = as.integer(row1),
    col1 = as.integer(col1),
    row2 = as.integer(row2),
    col2 = as.integer(col2),
    relatedness = as.numeric(relatedness)
  ) %>%
  left_join(
    metadata_key %>%
      select(
        individual_key1 = individual_key,
        tube_stuffer1 = tube_stuffer,
        extraction_date1 = extraction_date
      ),
    by = "individual_key1"
  ) %>%
  left_join(
    metadata_key %>%
      select(
        individual_key2 = individual_key,
        tube_stuffer2 = tube_stuffer,
        extraction_date2 = extraction_date
      ),
    by = "individual_key2"
  ) %>%
  mutate(
    same_tube_stuffer = case_when(
      is.na(tube_stuffer1) | is.na(tube_stuffer2) ~ NA,
      TRUE ~ tube_stuffer1 == tube_stuffer2
    ),
    same_extraction_date = case_when(
      is.na(extraction_date1) | is.na(extraction_date2) ~ NA,
      TRUE ~ extraction_date1 == extraction_date2
    ),
    plate_stratum = paste(
      plate_key,
      era,
      location,
      sep = " | "
    ),
    neighbor_pair = paste0(
      LETTERS[row1],
      col1,
      "-",
      LETTERS[row2],
      col2
    )
  )

analysis_pairs <- neighbor_pairs %>%
  filter(
    !is.na(individual_key1),
    !is.na(individual_key2),
    !is.na(tube_stuffer1),
    !is.na(tube_stuffer2),
    !is.na(extraction_date1),
    !is.na(extraction_date2),
    same_extraction_date,
    !is.na(relatedness)
  )

plate_wells <- bind_rows(
  analysis_pairs %>%
    transmute(
      plate_key,
      era,
      location,
      location_era,
      plate_stratum,
      individual_key = individual_key1,
      plate_row_num = row1,
      plate_col_num = col1,
      tube_stuffer = tube_stuffer1,
      extraction_date = extraction_date1
    ),
  analysis_pairs %>%
    transmute(
      plate_key,
      era,
      location,
      location_era,
      plate_stratum,
      individual_key = individual_key2,
      plate_row_num = row2,
      plate_col_num = col2,
      tube_stuffer = tube_stuffer2,
      extraction_date = extraction_date2
    )
) %>%
  distinct(
    plate_key,
    era,
    location,
    individual_key,
    plate_row_num,
    plate_col_num,
    .keep_all = TRUE
  ) %>%
  arrange(
    plate_key,
    era,
    location,
    plate_row_num,
    plate_col_num
  )

if (nrow(analysis_pairs) == 0) {
  stop("No complete two-dimensional neighbor pairs remained for analysis.")
}

#### STRATUM PERMUTATION ANALYSIS ####
analyze_plate_stratum <- function(stratum_pairs) {
  plate_key_value <- stratum_pairs$plate_key[[1]]
  era_value <- stratum_pairs$era[[1]]
  location_value <- stratum_pairs$location[[1]]
  location_era_value <- stratum_pairs$location_era[[1]]
  plate_stratum_value <- stratum_pairs$plate_stratum[[1]]

  nodes <- bind_rows(
    stratum_pairs %>%
      transmute(
        individual_key = individual_key1,
        plate_row_num = row1,
        plate_col_num = col1,
        tube_stuffer = tube_stuffer1,
        extraction_date = extraction_date1
      ),
    stratum_pairs %>%
      transmute(
        individual_key = individual_key2,
        plate_row_num = row2,
        plate_col_num = col2,
        tube_stuffer = tube_stuffer2,
        extraction_date = extraction_date2
      )
  ) %>%
    distinct(
      individual_key,
      plate_row_num,
      plate_col_num,
      .keep_all = TRUE
    ) %>%
    arrange(plate_row_num, plate_col_num) %>%
    mutate(node_index = row_number())

  node_id <- paste(
    nodes$individual_key,
    nodes$plate_row_num,
    nodes$plate_col_num,
    sep = "||"
  )
  source_id <- paste(
    stratum_pairs$individual_key1,
    stratum_pairs$row1,
    stratum_pairs$col1,
    sep = "||"
  )
  target_id <- paste(
    stratum_pairs$individual_key2,
    stratum_pairs$row2,
    stratum_pairs$col2,
    sep = "||"
  )
  source_index <- match(source_id, node_id)
  target_index <- match(target_id, node_id)

  if (any(is.na(source_index)) || any(is.na(target_index))) {
    stop("Failed to map one or more neighbor-pair endpoints to wells.")
  }

  same_stuffer_mask <-
    nodes$tube_stuffer[source_index] ==
    nodes$tube_stuffer[target_index]
  different_stuffer_mask <- !same_stuffer_mask

  observed_relatedness <- stratum_pairs$relatedness
  observed_same_mean <- safe_mean(
    observed_relatedness[same_stuffer_mask]
  )
  observed_different_mean <- safe_mean(
    observed_relatedness[different_stuffer_mask]
  )
  observed_contrast <-
    observed_same_mean - observed_different_mean
  observed_same_proportion <- mean(same_stuffer_mask)

  date_groups <- split(
    seq_len(nrow(nodes)),
    nodes$extraction_date
  )
  people <- sort(unique(nodes$tube_stuffer))
  stuffer_comparison_informative <- length(people) >= 2
  person_edge_masks <- map(
    people,
    function(person_value) {
      nodes$tube_stuffer[source_index] == person_value &
        nodes$tube_stuffer[target_index] == person_value
    }
  )

  same_mean_null <- rep(NA_real_, n_permutations)
  different_mean_null <- rep(NA_real_, n_permutations)
  contrast_null <- rep(NA_real_, n_permutations)
  same_proportion_null <- rep(NA_real_, n_permutations)
  person_mean_null <- matrix(
    NA_real_,
    nrow = n_permutations,
    ncol = length(people)
  )

  for (permutation_index in seq_len(n_permutations)) {
    permuted_keys <- nodes$individual_key
    permuted_stuffers <- nodes$tube_stuffer

    for (date_positions in date_groups) {
      permuted_keys[date_positions] <- sample(
        permuted_keys[date_positions],
        replace = FALSE
      )
      permuted_stuffers[date_positions] <- sample(
        permuted_stuffers[date_positions],
        replace = FALSE
      )
    }

    permuted_relatedness <- get_pair_relatedness(
      permuted_keys[source_index],
      permuted_keys[target_index]
    )
    same_mean_null[[permutation_index]] <- safe_mean(
      permuted_relatedness[same_stuffer_mask]
    )
    different_mean_null[[permutation_index]] <- safe_mean(
      permuted_relatedness[different_stuffer_mask]
    )
    contrast_null[[permutation_index]] <-
      same_mean_null[[permutation_index]] -
      different_mean_null[[permutation_index]]

    same_proportion_null[[permutation_index]] <- mean(
      permuted_stuffers[source_index] ==
        permuted_stuffers[target_index]
    )

    for (person_index in seq_along(people)) {
      person_mean_null[
        permutation_index,
        person_index
      ] <- safe_mean(
        permuted_relatedness[
          person_edge_masks[[person_index]]
        ]
      )
    }
  }

  stratum_summary <- tibble(
    plate_key = plate_key_value,
    era = era_value,
    location = location_value,
    location_era = location_era_value,
    plate_stratum = plate_stratum_value,
    n_wells = nrow(nodes),
    n_extraction_dates = n_distinct(nodes$extraction_date),
    n_tube_stuffers = n_distinct(nodes$tube_stuffer),
    stuffer_comparison_informative =
      stuffer_comparison_informative,
    n_neighbor_pairs = nrow(stratum_pairs),
    n_same_stuffer_pairs = sum(same_stuffer_mask),
    n_different_stuffer_pairs = sum(different_stuffer_mask),
    same_stuffer_adjacency_proportion = observed_same_proportion,
    same_stuffer_relatedness_mean = observed_same_mean,
    same_stuffer_relatedness_median = safe_median(
      observed_relatedness[same_stuffer_mask]
    ),
    same_stuffer_relatedness_maximum = safe_max(
      observed_relatedness[same_stuffer_mask]
    ),
    different_stuffer_relatedness_mean = observed_different_mean,
    same_minus_different_mean_relatedness = observed_contrast
  )

  permutation_summary <- bind_rows(
    summarise_permutation(
      same_mean_null,
      observed_same_mean
    ) %>%
      mutate(
        metric = "same_stuffer_mean_relatedness",
        observed_value = observed_same_mean,
        test_family = "genetic_identity_permutation",
        primary_metric = TRUE
      ),
    summarise_permutation(
      contrast_null,
      observed_contrast
    ) %>%
      mutate(
        metric = "same_minus_different_mean_relatedness",
        observed_value = observed_contrast,
        test_family = "genetic_identity_permutation",
        primary_metric = FALSE
      ),
    summarise_permutation(
      same_proportion_null,
      observed_same_proportion
    ) %>%
      mutate(
        metric = "same_stuffer_adjacency_proportion",
        observed_value = observed_same_proportion,
        test_family = "tube_stuffer_label_permutation",
        primary_metric = FALSE
      )
  ) %>%
    mutate(
      plate_key = plate_key_value,
      era = era_value,
      location = location_value,
      location_era = location_era_value,
      plate_stratum = plate_stratum_value,
      n_wells = nrow(nodes),
      n_neighbor_pairs = nrow(stratum_pairs),
      n_same_stuffer_pairs = sum(same_stuffer_mask),
      n_different_stuffer_pairs = sum(different_stuffer_mask),
      stuffer_comparison_informative =
        stuffer_comparison_informative,
      testable_for_issue7 = case_when(
        metric == "same_stuffer_mean_relatedness" ~
          stuffer_comparison_informative &
          sum(same_stuffer_mask) >= minimum_person_edges,
        metric == "same_minus_different_mean_relatedness" ~
          stuffer_comparison_informative &
          sum(same_stuffer_mask) >= minimum_person_edges &
          sum(different_stuffer_mask) >= minimum_person_edges,
        metric == "same_stuffer_adjacency_proportion" ~
          stuffer_comparison_informative,
        TRUE ~ FALSE
      ),
      observed_minus_permutation =
        observed_value - permutation_mean,
      .before = 1
    )

  permutation_distribution <- tibble(
    permutation = seq_len(n_permutations),
    same_stuffer_mean_relatedness = same_mean_null,
    same_minus_different_mean_relatedness = contrast_null,
    same_stuffer_adjacency_proportion = same_proportion_null
  ) %>%
    pivot_longer(
      cols = -permutation,
      names_to = "metric",
      values_to = "permuted_value"
    ) %>%
    mutate(
      plate_key = plate_key_value,
      era = era_value,
      location = location_value,
      location_era = location_era_value,
      plate_stratum = plate_stratum_value,
      .before = 1
    )

  person_summary <- map_dfr(
    seq_along(people),
    function(person_index) {
      person_value <- people[[person_index]]
      person_mask <- person_edge_masks[[person_index]]
      observed_value <- safe_mean(
        observed_relatedness[person_mask]
      )
      null_summary <- summarise_permutation(
        person_mean_null[, person_index],
        observed_value
      )

      null_summary %>%
        mutate(
          plate_key = plate_key_value,
          era = era_value,
          location = location_value,
          location_era = location_era_value,
          plate_stratum = plate_stratum_value,
          tube_stuffer = person_value,
          n_wells = sum(nodes$tube_stuffer == person_value),
          n_same_stuffer_pairs = sum(person_mask),
          sufficient_pairs =
            sum(person_mask) >= minimum_person_edges,
          stuffer_comparison_informative =
            stuffer_comparison_informative,
          observed_value = observed_value,
          observed_minus_permutation =
            observed_value - permutation_mean,
          .before = 1
        )
    }
  )

  list(
    stratum_summary = stratum_summary,
    permutation_summary = permutation_summary,
    permutation_distribution = permutation_distribution,
    person_summary = person_summary
  )
}

plate_strata <- analysis_pairs %>%
  group_by(
    plate_key,
    era,
    location,
    location_era,
    plate_stratum
  ) %>%
  group_split()

message(
  "Running ",
  n_permutations,
  " permutations for ",
  length(plate_strata),
  " extraction-plate strata."
)

plate_results <- map(plate_strata, analyze_plate_stratum)

stratum_summary <- map_dfr(plate_results, "stratum_summary")
permutation_summary <- map_dfr(
  plate_results,
  "permutation_summary"
) %>%
  group_by(metric) %>%
  mutate(
    enrichment_q_value = p.adjust(
      if_else(
        testable_for_issue7,
        enrichment_p_value,
        NA_real_
      ),
      method = "BH"
    ),
    enrichment_flag =
      testable_for_issue7 &
      !is.na(enrichment_p_value) &
      enrichment_p_value <= p_value_threshold,
    enrichment_fdr_flag =
      testable_for_issue7 &
      !is.na(enrichment_q_value) &
      enrichment_q_value <= p_value_threshold
  ) %>%
  ungroup()

permutation_distributions <- map_dfr(
  plate_results,
  "permutation_distribution"
)

person_summary <- map_dfr(
  plate_results,
  "person_summary"
) %>%
  mutate(
    enrichment_q_value = if_else(
      sufficient_pairs & stuffer_comparison_informative,
      p.adjust(
        if_else(
          sufficient_pairs & stuffer_comparison_informative,
          enrichment_p_value,
          NA_real_
        ),
        method = "BH"
      ),
      NA_real_
    ),
    enrichment_flag =
      sufficient_pairs &
      stuffer_comparison_informative &
      !is.na(enrichment_p_value) &
      enrichment_p_value <= p_value_threshold,
    enrichment_fdr_flag =
      sufficient_pairs &
      stuffer_comparison_informative &
      !is.na(enrichment_q_value) &
      enrichment_q_value <= p_value_threshold
  )

#### DIAGNOSTICS ####
diagnostics <- bind_rows(
  tibble(
    diagnostic = "task05_neighbor_pairs",
    count = nrow(neighbor_pairs),
    examples = ""
  ),
  tibble(
    diagnostic = "pairs_missing_tube_stuffer",
    count = sum(
      is.na(neighbor_pairs$tube_stuffer1) |
        is.na(neighbor_pairs$tube_stuffer2)
    ),
    examples = paste(
      head(
        neighbor_pairs$neighbor_pair[
          is.na(neighbor_pairs$tube_stuffer1) |
            is.na(neighbor_pairs$tube_stuffer2)
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "pairs_with_different_extraction_dates",
    count = sum(
      !neighbor_pairs$same_extraction_date,
      na.rm = TRUE
    ),
    examples = paste(
      head(
        neighbor_pairs$neighbor_pair[
          !is.na(neighbor_pairs$same_extraction_date) &
            !neighbor_pairs$same_extraction_date
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "pairs_used_in_analysis",
    count = nrow(analysis_pairs),
    examples = ""
  ),
  tibble(
    diagnostic = "same_tube_stuffer_pairs",
    count = sum(analysis_pairs$same_tube_stuffer),
    examples = ""
  ),
  tibble(
    diagnostic = "different_tube_stuffer_pairs",
    count = sum(!analysis_pairs$same_tube_stuffer),
    examples = ""
  ),
  tibble(
    diagnostic = "unique_wells_in_neighbor_graph",
    count = nrow(plate_wells),
    examples = ""
  ),
  tibble(
    diagnostic = "metadata_ids_with_multiple_tube_stuffers",
    count = sum(metadata_key$n_tube_stuffer_values > 1),
    examples = paste(
      head(
        metadata_key$individual_key[
          metadata_key$n_tube_stuffer_values > 1
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "metadata_ids_with_multiple_extraction_dates",
    count = sum(metadata_key$n_extraction_date_values > 1),
    examples = paste(
      head(
        metadata_key$individual_key[
          metadata_key$n_extraction_date_values > 1
        ],
        10
      ),
      collapse = ";"
    )
  )
)

if (file.exists(task05_diagnostics_path)) {
  task05_diagnostics <- read_csv(
    task05_diagnostics_path,
    show_col_types = FALSE
  ) %>%
    transmute(
      diagnostic = paste0("inherited_task05_", diagnostic),
      count,
      examples
    )
  diagnostics <- bind_rows(diagnostics, task05_diagnostics)
}

#### EXPORT TABLES ####
write_csv(
  neighbor_pairs,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_neighbor_pairs.csv"
  )
)
write_csv(
  plate_wells,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_wells.csv"
  )
)
write_csv(
  stratum_summary,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_stratum_summary.csv"
  )
)
write_csv(
  permutation_summary,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_permutation_summary.csv"
  )
)
write_csv(
  permutation_distributions,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_permutation_distributions.csv"
  )
)
write_csv(
  person_summary,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_person_summary.csv"
  )
)
write_csv(
  diagnostics,
  file.path(
    output_dir,
    "extraction_plate_tube_stuffer_diagnostics.csv"
  )
)

#### FIGURE 1: TUBE-STUFFER PLATE MAP ####
plate_row_levels <- sort(unique(plate_wells$plate_row_num))
plate_row_labels <- LETTERS[plate_row_levels]
plate_col_levels <- sort(unique(plate_wells$plate_col_num))

plate_map <- ggplot(
  plate_wells,
  aes(
    x = plate_col_num,
    y = plate_row_num,
    fill = tube_stuffer
  )
) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_wrap(~plate_stratum) +
  coord_equal() +
  scale_x_continuous(breaks = plate_col_levels) +
  scale_y_reverse(
    breaks = plate_row_levels,
    labels = plate_row_labels
  ) +
  labs(
    title = "Tube-Stuffer Layout on Extraction Plates",
    subtitle = paste0(
      "Occupied wells contributing to same-location and same-era ",
      "orthogonal neighbor pairs"
    ),
    x = "Plate column",
    y = "Plate row",
    fill = "Tube stuffer"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_tube_stuffer_layout.png"
  ),
  plot = plate_map,
  width = 13,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### FIGURE 2: PRIMARY OBSERVED VERSUS PERMUTED RESULT ####
primary_plot_data <- permutation_summary %>%
  filter(primary_metric, testable_for_issue7) %>%
  mutate(
    stratum_label = paste(era, location, sep = " | ")
  )

observed_vs_permuted_plot <- ggplot(
  primary_plot_data,
  aes(
    x = permutation_mean,
    y = observed_value,
    color = stratum_label,
    shape = enrichment_fdr_flag
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_segment(
    aes(
      x = permutation_lower_95,
      xend = permutation_upper_95,
      y = observed_value,
      yend = observed_value
    ),
    linewidth = 0.7,
    alpha = 0.7
  ) +
  geom_point(
    aes(size = n_same_stuffer_pairs),
    alpha = 0.9
  ) +
  geom_text(
    aes(label = plate_key),
    vjust = -0.8,
    size = 3,
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  labs(
    title = paste0(
      "Relatedness of Same-Tube-Stuffer ",
      "Two-Dimensional Neighbors"
    ),
    subtitle = paste0(
      "Horizontal segments show the central 95% identity-permutation ",
      "interval; identity line indicates observed = expected"
    ),
    x = "Permuted mean relatedness",
    y = "Observed mean relatedness",
    color = "Era | location",
    shape = "FDR significant",
    size = "Same-stuffer pairs"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_tube_stuffer_observed_vs_permuted.png"
  ),
  plot = observed_vs_permuted_plot,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### FIGURE 3: SAME- VERSUS DIFFERENT-STUFFER PAIRS ####
same_different_plot_data <- stratum_summary %>%
  select(
    plate_stratum,
    same_stuffer_relatedness_mean,
    different_stuffer_relatedness_mean
  ) %>%
  pivot_longer(
    cols = ends_with("relatedness_mean"),
    names_to = "pair_type",
    values_to = "mean_relatedness"
  ) %>%
  mutate(
    pair_type = recode(
      pair_type,
      same_stuffer_relatedness_mean = "Same tube stuffer",
      different_stuffer_relatedness_mean = "Different tube stuffers"
    )
  )

same_different_plot <- ggplot(
  same_different_plot_data,
  aes(
    x = plate_stratum,
    y = mean_relatedness,
    color = pair_type,
    group = plate_stratum
  )
) +
  geom_line(color = "grey65", linewidth = 0.5, na.rm = TRUE) +
  geom_point(size = 2.8, alpha = 0.9, na.rm = TRUE) +
  labs(
    title = "Neighbor Relatedness by Tube-Stuffer Relationship",
    subtitle = paste0(
      "Descriptive secondary comparison; only ",
      sum(!analysis_pairs$same_tube_stuffer),
      " observed pairs cross tube-stuffer boundaries"
    ),
    x = "Plate | era | location",
    y = "Mean NGSremix relatedness",
    color = "Neighbor-pair type"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_tube_stuffer_same_vs_different.png"
  ),
  plot = same_different_plot,
  width = 12,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### FIGURE 4: PERSON-SPECIFIC EFFECTS ####
person_plot_data <- person_summary %>%
  filter(sufficient_pairs, stuffer_comparison_informative) %>%
  mutate(
    fdr_result = if_else(
      enrichment_fdr_flag,
      "FDR significant",
      "Not FDR significant"
    )
  )

person_effect_plot <- ggplot(
  person_plot_data,
  aes(
    x = observed_minus_permutation,
    y = tube_stuffer,
    color = fdr_result,
    size = n_same_stuffer_pairs
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_point(alpha = 0.85) +
  facet_grid(
    era ~ location,
    scales = "free_y",
    space = "free_y"
  ) +
  labs(
    title = "Tube-Stuffer Plate-Neighbor Effects",
    subtitle = paste0(
      "Observed minus permuted mean relatedness for within-person ",
      "two-dimensional neighbor edges"
    ),
    x = "Observed minus permuted mean relatedness",
    y = "Tube stuffer",
    color = "Permutation result",
    size = "Within-person pairs"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_tube_stuffer_person_effect.png"
  ),
  plot = person_effect_plot,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
message("\nIssue 7 two-dimensional tube-stuffer analysis complete.")
message("Plate/location/era strata analyzed: ", nrow(stratum_summary))
message("Neighbor pairs analyzed: ", nrow(analysis_pairs))
message(
  "Same-stuffer neighbor pairs: ",
  sum(analysis_pairs$same_tube_stuffer)
)
message(
  "Different-stuffer neighbor pairs: ",
  sum(!analysis_pairs$same_tube_stuffer)
)
message(
  "Primary FDR-significant plate strata: ",
  sum(
    permutation_summary$primary_metric &
      permutation_summary$testable_for_issue7 &
      permutation_summary$enrichment_fdr_flag,
    na.rm = TRUE
  )
)
message("Outputs written to: ", output_dir)
