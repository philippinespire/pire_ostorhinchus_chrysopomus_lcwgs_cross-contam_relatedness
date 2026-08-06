#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(tidyr)
library(purrr)

output_dir <- file.path(
  "output",
  "TODO-12-location-era-integrated"
)
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

input_dir_03 <- file.path(
  "output",
  "TODO-03-location-era-stratified"
)
input_dir_04 <- file.path(
  "output",
  "TODO-04-location-era-stratified"
)
input_dir_05 <- file.path(
  "output",
  "TODO-05-location-era-stratified"
)
input_dir_06 <- file.path(
  "output",
  "TODO-06-location-era-stratified"
)
input_dir_07 <- file.path("output", "TODO-07")
input_dir_08 <- file.path("output", "TODO-08")
input_dir_09 <- file.path("output", "TODO-09")
input_dir_10 <- file.path("output", "TODO-10")
input_dir_11 <- file.path("output", "TODO-11")

metadata_path <- "data/Och_SSLibrariesforCapture_metadata.xlsx"

p_value_threshold <- 0.05
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25
yes_values <- c("yes", "y", "true", "1")

#### HELPER FUNCTIONS ####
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

safe_min <- function(x) {
  valid <- x[!is.na(x)]
  if (length(valid) == 0) NA_real_ else min(valid)
}

safe_max <- function(x) {
  valid <- x[!is.na(x)]
  if (length(valid) == 0) NA_real_ else max(valid)
}

first_nonmissing <- function(x) {
  x <- clean_text(x)
  valid <- x[!is.na(x)]
  if (length(valid) == 0) NA_character_ else valid[1]
}

collapse_unique <- function(x) {
  x <- clean_text(x)
  valid <- sort(unique(x[!is.na(x)]))
  if (length(valid) == 0) NA_character_ else paste(valid, collapse = ";")
}

metric_at_min_p <- function(p_values, metrics) {
  valid <- which(!is.na(p_values))
  if (length(valid) == 0) {
    return(NA_character_)
  }
  metrics[valid[which.min(p_values[valid])]]
}

check_required_columns <- function(data, required, data_label) {
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0) {
    stop(
      data_label,
      " is missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

read_required_csv <- function(path, required_columns, data_label) {
  if (!file.exists(path)) {
    stop(
      "Required input file not found: ",
      path,
      "\nRun the corresponding TODO script before TODO-12."
    )
  }
  
  data <- readr::read_csv(path, show_col_types = FALSE)
  check_required_columns(data, required_columns, data_label)
  data
}

read_optional_csv <- function(path) {
  if (file.exists(path)) {
    readr::read_csv(path, show_col_types = FALSE)
  } else {
    tibble()
  }
}

add_optional_columns <- function(data, columns) {
  for (column_name in columns) {
    if (!column_name %in% names(data)) {
      data[[column_name]] <- NA_character_
    }
  }
  data
}

ids_from_delimited_column <- function(data, column_name) {
  if (
    nrow(data) == 0 ||
    !column_name %in% names(data)
  ) {
    return(tibble(individual_key = character()))
  }
  
  data %>%
    transmute(individual_id_list = .data[[column_name]]) %>%
    filter(!is.na(individual_id_list)) %>%
    separate_rows(individual_id_list, sep = ";") %>%
    transmute(
      individual_key = normalize_individual_key(individual_id_list)
    ) %>%
    filter(!is.na(individual_key)) %>%
    distinct()
}

make_group_key <- function(data, group_columns) {
  missing_columns <- setdiff(group_columns, names(data))
  
  if (length(missing_columns) > 0) {
    stop(
      "Cannot construct group key; missing column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  cleaned_columns <- data %>%
    transmute(
      across(all_of(group_columns), clean_text)
    )
  
  group_key <- do.call(
    paste,
    c(cleaned_columns, sep = "||")
  )
  
  missing_component <- apply(
    is.na(cleaned_columns),
    1,
    any
  )
  group_key[missing_component] <- NA_character_
  group_key
}

#### INPUT FILE DEFINITIONS ####
lab_sources <- tibble(
  source = c(
    "tissue_subsampling",
    "extraction_order",
    "extraction_plate",
    "library_plate",
    "dilution_plate"
  ),
  summary_path = c(
    file.path(
      input_dir_03,
      "tissue_subsampling_location_era_permutation_summary.csv"
    ),
    file.path(
      input_dir_04,
      "extraction_order_location_era_permutation_summary.csv"
    ),
    file.path(
      input_dir_05,
      "extraction_plate_location_era_permutation_summary.csv"
    ),
    file.path(
      input_dir_06,
      "library_plate_location_era_permutation_summary.csv"
    ),
    file.path(
      input_dir_07,
      "dilution_plate_relatedness_permutation_summary.csv"
    )
  ),
  pairs_path = c(
    file.path(
      input_dir_03,
      "tissue_subsampling_location_era_observed_adjacent_pairs.csv"
    ),
    file.path(
      input_dir_04,
      "extraction_order_location_era_observed_adjacent_pairs.csv"
    ),
    file.path(
      input_dir_05,
      "extraction_plate_location_era_observed_neighbor_pairs.csv"
    ),
    file.path(
      input_dir_06,
      "library_plate_location_era_observed_neighbor_pairs.csv"
    ),
    file.path(
      input_dir_07,
      "dilution_plate_observed_neighbor_pairs.csv"
    )
  ),
  group_columns = list(
    c("batch_id", "location_era"),
    c("batch_id", "location_era"),
    c("plate_key", "location_era"),
    c("plate_key", "location_era"),
    "plate_key"
  )
)

#### LOAD BASE METADATA ####
relatedness_metadata <- read_required_csv(
  file.path(relatedness_dir, "relatedness_master_metadata.csv"),
  c("individual_key"),
  "Relatedness master metadata"
) %>%
  add_optional_columns(
    c(
      "sample",
      "individual_id",
      "era",
      "location",
      "extraction_id",
      "library_id",
      "sequence_name",
      "full_seq_decode",
      "notes"
    )
  )

individual_base <- relatedness_metadata %>%
  transmute(
    individual_key = normalize_individual_key(individual_key),
    sample = clean_text(sample),
    individual_id = clean_text(individual_id),
    era = clean_text(era),
    location = clean_text(location),
    extraction_id = clean_text(extraction_id),
    library_id = clean_text(library_id),
    sequence_name = clean_text(sequence_name),
    full_seq_decode = clean_text(full_seq_decode),
    notes = clean_text(notes)
  ) %>%
  filter(!is.na(individual_key)) %>%
  group_by(individual_key) %>%
  summarise(
    sample = collapse_unique(sample),
    individual_id = first_nonmissing(individual_id),
    era = first_nonmissing(era),
    location = first_nonmissing(location),
    extraction_ids = collapse_unique(extraction_id),
    library_ids = collapse_unique(library_id),
    sequence_names = collapse_unique(sequence_name),
    full_seq_decodes = collapse_unique(full_seq_decode),
    lab_notes = collapse_unique(notes),
    .groups = "drop"
  ) %>%
  mutate(
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    ),
    era_derived = case_when(
      str_starts(population_code, "A") ~ "historical",
      str_starts(population_code, "C") ~ "contemporary",
      TRUE ~ NA_character_
    ),
    location_derived = str_remove(
      population_code,
      "^[AC]"
    ),
    era = case_when(
      !is.na(era_derived) ~ era_derived,
      !is.na(era) ~ str_to_lower(era),
      TRUE ~ NA_character_
    ),
    location = coalesce(
      location_derived,
      str_to_upper(location)
    ),
    missing_extraction_metadata = is.na(extraction_ids),
    missing_library_metadata = is.na(library_ids),
    missing_sequence_metadata =
      is.na(sequence_names) & is.na(full_seq_decodes),
    lab_notes_flag = !is.na(lab_notes)
  ) %>%
  select(-population_code, -era_derived, -location_derived)

#### LOAD AND SUMMARIZE EACH RELATEDNESS-BASED LAB SOURCE ####
build_lab_source_evidence <- function(
    source,
    summary_path,
    pairs_path,
    group_columns
) {
  source_name <- source
  
  summary_data <- read_required_csv(
    summary_path,
    c(
      group_columns,
      "metric",
      "observed_value",
      "enrichment_p_value",
      "two_sided_p_value"
    ),
    paste(source_name, "permutation summary")
  )

  if (source_name == "tissue_subsampling") {
    summary_data <- summary_data %>%
      filter(metric == "adjacent_relatedness_mean")
  }
  
  pairs_data <- read_required_csv(
    pairs_path,
    c(
      group_columns,
      "individual_key1",
      "individual_key2",
      "relatedness"
    ),
    paste(source_name, "observed pair table")
  )
  
  if (!"enrichment_q_value" %in% names(summary_data)) {
    summary_data$enrichment_q_value <- NA_real_
  }
  
  if (!"enrichment_fdr_flag" %in% names(summary_data)) {
    summary_data$enrichment_fdr_flag <- NA
  }
  
  summary_analysis <- summary_data %>%
    mutate(
      group_key = make_group_key(., group_columns),
      metric = clean_text(metric),
      observed_value = as.numeric(observed_value),
      enrichment_p_value = as.numeric(enrichment_p_value),
      two_sided_p_value = as.numeric(two_sided_p_value),
      enrichment_q_value = as.numeric(enrichment_q_value),
      enrichment_fdr_flag = as.logical(enrichment_fdr_flag)
    ) %>%
    filter(!is.na(group_key)) %>%
    group_by(metric) %>%
    mutate(
      derived_enrichment_q_value = p.adjust(
        enrichment_p_value,
        method = "BH"
      ),
      enrichment_q_value = coalesce(
        enrichment_q_value,
        derived_enrichment_q_value
      ),
      enrichment_fdr_flag = coalesce(
        enrichment_fdr_flag,
        enrichment_q_value <= p_value_threshold
      )
    ) %>%
    ungroup()
  
  group_results <- summary_analysis %>%
    group_by(group_key) %>%
    summarise(
      metric_at_min_enrichment_p = metric_at_min_p(
        enrichment_p_value,
        metric
      ),
      metric_at_min_enrichment_q = metric_at_min_p(
        enrichment_q_value,
        metric
      ),
      min_enrichment_p = safe_min(enrichment_p_value),
      min_enrichment_q = safe_min(enrichment_q_value),
      min_two_sided_p = safe_min(two_sided_p_value),
      permutation_flag = any(
        enrichment_fdr_flag,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  pair_data <- pairs_data %>%
    transmute(
      source = source_name,
      group_key = make_group_key(., group_columns),
      individual_key1 = normalize_individual_key(individual_key1),
      individual_key2 = normalize_individual_key(individual_key2),
      relatedness = as.numeric(relatedness)
    ) %>%
    filter(
      !is.na(group_key),
      !is.na(individual_key1),
      !is.na(individual_key2)
    ) %>%
    left_join(group_results, by = "group_key")
  
  individual_results <- pair_data %>%
    select(
      source,
      group_key,
      individual_key1,
      individual_key2,
      relatedness,
      min_enrichment_p,
      min_enrichment_q,
      metric_at_min_enrichment_p,
      metric_at_min_enrichment_q,
      permutation_flag
    ) %>%
    pivot_longer(
      cols = c(individual_key1, individual_key2),
      names_to = "pair_member",
      values_to = "individual_key"
    ) %>%
    group_by(individual_key) %>%
    summarise(
      flag = any(permutation_flag, na.rm = TRUE),
      min_q_metric = metric_at_min_p(
        min_enrichment_q,
        metric_at_min_enrichment_q
      ),
      min_enrichment_p = safe_min(min_enrichment_p),
      min_enrichment_q = safe_min(min_enrichment_q),
      max_observed_relatedness = safe_max(relatedness),
      n_observed_pairs = sum(!is.na(relatedness)),
      n_pairs_ge_0_125 = sum(
        relatedness >= relatedness_threshold_low,
        na.rm = TRUE
      ),
      n_pairs_ge_0_25 = sum(
        relatedness >= relatedness_threshold_high,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  output_names <- paste0(
    source_name,
    c(
      "_flag",
      "_min_q_metric",
      "_min_enrichment_p",
      "_min_enrichment_q",
      "_max_observed_relatedness",
      "_n_observed_pairs",
      "_n_pairs_ge_0_125",
      "_n_pairs_ge_0_25"
    )
  )
  
  names(individual_results)[-1] <- output_names
  
  list(
    individual = individual_results,
    groups = group_results %>%
      mutate(
        source = source_name,
        group_definition = paste(
          group_columns,
          collapse = "+"
        ),
        .before = 1
      ),
    pairs = pair_data %>%
      mutate(
        group_definition = paste(
          group_columns,
          collapse = "+"
        ),
        .after = source
      )
  )
}

lab_results <- pmap(
  lab_sources,
  build_lab_source_evidence
)

lab_individual_tables <- map(lab_results, "individual")
lab_group_summary <- map_dfr(lab_results, "groups")
lab_pair_evidence <- map_dfr(lab_results, "pairs")

lab_source_summary <- lab_group_summary %>%
  group_by(source) %>%
  summarise(
    n_group_strata = n(),
    n_group_strata_tested = sum(
      !is.na(min_enrichment_q)
    ),
    n_fdr_significant_group_strata = sum(
      permutation_flag,
      na.rm = TRUE
    ),
    minimum_enrichment_p = safe_min(min_enrichment_p),
    minimum_enrichment_q = safe_min(min_enrichment_q),
    .groups = "drop"
  ) %>%
  left_join(
    lab_pair_evidence %>%
      group_by(source) %>%
      summarise(
        n_observed_pairs = n(),
        n_observed_pairs_with_data = sum(
          !is.na(relatedness)
        ),
        maximum_observed_relatedness = safe_max(relatedness),
        .groups = "drop"
      ),
    by = "source"
  )

#### LOAD METADATA-INTEGRITY OUTPUTS ####
index_duplicates_pool <- read_required_csv(
  file.path(input_dir_08, "index_pair_duplicates_by_pool.csv"),
  c("individual_ids"),
  "TODO-08 pool-level index duplicates"
)

index_duplicates_run <- read_required_csv(
  file.path(input_dir_08, "index_pair_duplicates_by_run.csv"),
  c("individual_ids"),
  "TODO-08 run-level index duplicates"
)

index_summary <- read_required_csv(
  file.path(input_dir_08, "index_pair_duplicate_summary.csv"),
  c(
    "level",
    "n_missing_pairs",
    "n_duplicate_pairs",
    "n_libraries_in_duplicates"
  ),
  "TODO-08 index summary"
)

seq_duplicates_pool <- read_required_csv(
  file.path(input_dir_09, "seq_name_duplicates_by_pool.csv"),
  c("individual_ids"),
  "TODO-09 pool-level sequencing-name duplicates"
)

seq_duplicates_run <- read_required_csv(
  file.path(input_dir_09, "seq_name_duplicates_by_run.csv"),
  c("individual_ids"),
  "TODO-09 run-level sequencing-name duplicates"
)

seq_summary <- read_required_csv(
  file.path(input_dir_09, "seq_name_duplicate_summary.csv"),
  c(
    "level",
    "n_missing",
    "n_duplicate_values",
    "n_libraries_in_duplicates"
  ),
  "TODO-09 sequencing-name summary"
)

decode_unmatched <- read_required_csv(
  file.path(
    input_dir_10,
    "decode_file_unmatched_decode_entries.csv"
  ),
  c("run_label", "decode_first", "decode_second"),
  "TODO-10 unmatched decode entries"
)

decode_missing <- read_required_csv(
  file.path(
    input_dir_10,
    "decode_file_missing_expected_entries.csv"
  ),
  c("run_label", "expected_first", "expected_second"),
  "TODO-10 missing expected decode entries"
)

decode_duplicate_decode <- read_required_csv(
  file.path(
    input_dir_10,
    "decode_file_duplicate_decode_pairs.csv"
  ),
  c("run_label", "decode_first", "decode_second"),
  "TODO-10 duplicate decode pairs"
)

decode_duplicate_expected <- read_required_csv(
  file.path(
    input_dir_10,
    "decode_file_duplicate_expected_pairs.csv"
  ),
  c("run_label", "expected_first", "expected_second"),
  "TODO-10 duplicate expected pairs"
)

decode_summary <- read_required_csv(
  file.path(input_dir_10, "decode_file_comparison_summary.csv"),
  c(
    "run_label",
    "n_unmatched_decode",
    "n_missing_expected",
    "n_duplicate_decode_pairs",
    "n_duplicate_expected_pairs",
    "n_unparsed_substitution_lines"
  ),
  "TODO-10 decode-file summary"
)

generode_mismatch <- read_required_csv(
  file.path(input_dir_11, "generode_symlink_mismatch.csv"),
  c("link_id_norm", "target_id_norm"),
  "TODO-11 GenErode mismatches"
)

generode_summary <- read_required_csv(
  file.path(input_dir_11, "generode_symlink_summary.csv"),
  c(
    "era",
    "n_total",
    "n_mismatches",
    "n_ids_not_parsed",
    "n_unparsed_symlink_lines",
    "n_duplicate_link_paths"
  ),
  "TODO-11 GenErode summary"
)

#### EXACT INDIVIDUALS IN DUPLICATE INDEX/NAME RECORDS ####
index_duplicate_flags <- ids_from_delimited_column(
  bind_rows(index_duplicates_pool, index_duplicates_run),
  "individual_ids"
) %>%
  mutate(index_duplicate_flag = TRUE)

seq_name_duplicate_flags <- ids_from_delimited_column(
  bind_rows(seq_duplicates_pool, seq_duplicates_run),
  "individual_ids"
) %>%
  mutate(seq_name_duplicate_flag = TRUE)

#### MAP DECODE PROBLEMS BACK TO EXPECTED INDIVIDUALS ####
if (!file.exists(metadata_path)) {
  stop("Library metadata file not found: ", metadata_path)
}

library_raw <- readxl::read_excel(
  metadata_path,
  na = c("", "NA", "N/A", "n/a")
)

required_library_columns <- c(
  "Individual_ID",
  "Pool Round",
  "Pool for full seq?",
  "NovoGeneSeqID",
  "Sequence_ID",
  "Full seq Name",
  "Full seq decode"
)

check_required_columns(
  library_raw,
  required_library_columns,
  "Library metadata"
)

library_key <- library_raw %>%
  transmute(
    individual_key = normalize_individual_key(Individual_ID),
    pool_round = clean_text(`Pool Round`),
    in_full_lane = clean_text(`Pool for full seq?`),
    novogene_seq_id = clean_text(NovoGeneSeqID),
    sequence_id = clean_text(Sequence_ID),
    full_seq_name = clean_text(`Full seq Name`),
    full_seq_decode = clean_text(`Full seq decode`)
  ) %>%
  mutate(
    pool_round_lower = str_to_lower(pool_round),
    in_full_lane_flag = str_to_lower(in_full_lane) %in% yes_values
  )

expected_pairs_test <- library_key %>%
  mutate(
    run_label = case_when(
      pool_round_lower == "test lane 2" ~ "test_lane_2",
      pool_round_lower == "test lane" ~ "test_lane",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(run_label),
    !is.na(novogene_seq_id),
    !is.na(sequence_id)
  ) %>%
  transmute(
    individual_key,
    run_label,
    expected_first = novogene_seq_id,
    expected_second = sequence_id
  )

expected_pairs_full <- library_key %>%
  filter(
    in_full_lane_flag,
    !is.na(full_seq_name),
    !is.na(full_seq_decode)
  ) %>%
  transmute(
    individual_key,
    run_label = "full_lane",
    expected_first = full_seq_name,
    expected_second = full_seq_decode
  )

expected_pairs <- bind_rows(
  expected_pairs_test,
  expected_pairs_full
) %>%
  distinct()

decode_issue_expected_pairs <- bind_rows(
  decode_missing %>%
    transmute(
      run_label = clean_text(run_label),
      expected_first = clean_text(expected_first),
      expected_second = clean_text(expected_second)
    ),
  decode_duplicate_expected %>%
    transmute(
      run_label = clean_text(run_label),
      expected_first = clean_text(expected_first),
      expected_second = clean_text(expected_second)
    ),
  decode_duplicate_decode %>%
    transmute(
      run_label = clean_text(run_label),
      expected_first = clean_text(decode_first),
      expected_second = clean_text(decode_second)
    )
) %>%
  distinct()

decode_missing_flags <- expected_pairs %>%
  semi_join(
    decode_issue_expected_pairs,
    by = c(
      "run_label",
      "expected_first",
      "expected_second"
    )
  ) %>%
  distinct(individual_key) %>%
  mutate(decode_mismatch_flag = TRUE)

#### MAP GENERODE MISMATCHES TO EITHER RECOGNIZED ID ####
generode_flags <- generode_mismatch %>%
  transmute(
    link_id_norm = normalize_individual_key(link_id_norm),
    target_id_norm = normalize_individual_key(target_id_norm)
  ) %>%
  pivot_longer(
    cols = c(link_id_norm, target_id_norm),
    names_to = "symlink_side",
    values_to = "individual_key"
  ) %>%
  filter(!is.na(individual_key)) %>%
  semi_join(individual_base, by = "individual_key") %>%
  distinct(individual_key) %>%
  mutate(generode_mismatch_flag = TRUE)

#### COMBINE PER-INDIVIDUAL EVIDENCE ####
individual_evidence_base <- reduce(
  lab_individual_tables,
  left_join,
  .init = individual_base,
  by = "individual_key"
) %>%
  left_join(index_duplicate_flags, by = "individual_key") %>%
  left_join(seq_name_duplicate_flags, by = "individual_key") %>%
  left_join(decode_missing_flags, by = "individual_key") %>%
  left_join(generode_flags, by = "individual_key")

flag_columns <- c(
  "tissue_subsampling_flag",
  "extraction_order_flag",
  "extraction_plate_flag",
  "library_plate_flag",
  "dilution_plate_flag",
  "index_duplicate_flag",
  "seq_name_duplicate_flag",
  "decode_mismatch_flag",
  "generode_mismatch_flag",
  "lab_notes_flag"
)

flag_labels <- c(
  "tissue_subsampling",
  "extraction_order",
  "extraction_plate",
  "library_plate",
  "dilution_plate",
  "index_duplicate",
  "seq_name_duplicate",
  "decode_mismatch",
  "generode_mismatch",
  "lab_notes"
)

relatedness_max_columns <- paste0(
  lab_sources$source,
  "_max_observed_relatedness"
)

relatedness_low_count_columns <- paste0(
  lab_sources$source,
  "_n_pairs_ge_0_125"
)

relatedness_high_count_columns <- paste0(
  lab_sources$source,
  "_n_pairs_ge_0_25"
)

individual_evidence_base <- individual_evidence_base %>%
  mutate(
    across(
      all_of(flag_columns),
      ~ replace_na(as.logical(.x), FALSE)
    ),
    across(
      all_of(
        c(
          relatedness_low_count_columns,
          relatedness_high_count_columns
        )
      ),
      ~ replace_na(as.integer(.x), 0L)
    )
  )

evidence_sources <- individual_evidence_base %>%
  select(all_of(flag_columns)) %>%
  pmap_chr(
    function(...) {
      flags <- c(...)
      flags[is.na(flags)] <- FALSE
      paste(flag_labels[which(flags)], collapse = ";")
    }
  )

max_observed_relatedness <- apply(
  as.data.frame(
    individual_evidence_base %>%
      select(all_of(relatedness_max_columns))
  ),
  1,
  safe_max
)

individual_evidence <- individual_evidence_base %>%
  mutate(
    evidence_count = rowSums(
      as.data.frame(select(., all_of(flag_columns))),
      na.rm = TRUE
    ),
    evidence_sources = na_if(evidence_sources, ""),
    evidence_flag = evidence_count > 0L,
    max_observed_relatedness = max_observed_relatedness,
    n_adjacent_or_neighbor_pairs_ge_0_125 = rowSums(
      as.data.frame(
        select(., all_of(relatedness_low_count_columns))
      ),
      na.rm = TRUE
    ),
    n_adjacent_or_neighbor_pairs_ge_0_25 = rowSums(
      as.data.frame(
        select(., all_of(relatedness_high_count_columns))
      ),
      na.rm = TRUE
    ),
    high_relatedness_pair_flag =
      n_adjacent_or_neighbor_pairs_ge_0_125 > 0L,
    very_high_relatedness_pair_flag =
      n_adjacent_or_neighbor_pairs_ge_0_25 > 0L,
    candidate_flag =
      evidence_count >= 2L |
      (
        evidence_count >= 1L &
          high_relatedness_pair_flag
      ),
    candidate_priority = case_when(
      candidate_flag &
        (
          evidence_count >= 3L |
            very_high_relatedness_pair_flag
        ) ~ "high",
      candidate_flag ~ "moderate",
      evidence_count >= 1L ~ "review",
      TRUE ~ "none"
    ),
    candidate_reason = case_when(
      evidence_count >= 3L &
        very_high_relatedness_pair_flag ~
        "three_or_more_evidence_categories_and_relatedness_ge_0.25",
      evidence_count >= 3L ~
        "three_or_more_evidence_categories",
      evidence_count >= 2L &
        high_relatedness_pair_flag ~
        "multiple_evidence_categories_and_relatedness_ge_0.125",
      evidence_count >= 2L ~
        "multiple_evidence_categories",
      evidence_count >= 1L &
        high_relatedness_pair_flag ~
        "one_evidence_source_and_relatedness_ge_0.125",
      evidence_count >= 1L ~
        "single_evidence_source_for_review",
      TRUE ~ NA_character_
    )
  )

#### PRIORITIZED CANDIDATE LIST ####
priority_levels <- c(
  "high" = 1L,
  "moderate" = 2L,
  "review" = 3L,
  "none" = 4L
)

candidate_individuals <- individual_evidence %>%
  filter(candidate_flag) %>%
  mutate(
    priority_order = unname(
      priority_levels[candidate_priority]
    )
  ) %>%
  arrange(
    priority_order,
    desc(evidence_count),
    desc(max_observed_relatedness),
    individual_key
  ) %>%
  select(-priority_order)

#### EVIDENCE SUMMARY ####
evidence_counts <- individual_evidence %>%
  summarise(
    across(
      all_of(flag_columns),
      ~ sum(.x, na.rm = TRUE)
    )
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "evidence_source",
    values_to = "n_individuals"
  ) %>%
  mutate(
    evidence_source = str_remove(
      evidence_source,
      "_flag$"
    )
  )

overall_counts <- tibble(
  evidence_source = c(
    "any_evidence",
    "high_relatedness_pair",
    "very_high_relatedness_pair",
    "candidate_individuals",
    "high_priority_candidates",
    "total_individuals"
  ),
  n_individuals = c(
    sum(individual_evidence$evidence_flag, na.rm = TRUE),
    sum(
      individual_evidence$high_relatedness_pair_flag,
      na.rm = TRUE
    ),
    sum(
      individual_evidence$very_high_relatedness_pair_flag,
      na.rm = TRUE
    ),
    sum(individual_evidence$candidate_flag, na.rm = TRUE),
    sum(
      individual_evidence$candidate_priority == "high",
      na.rm = TRUE
    ),
    nrow(individual_evidence)
  )
)

evidence_summary <- bind_rows(
  overall_counts,
  evidence_counts
)

#### DATASET-LEVEL QC SUMMARY ####
qc_check_summary <- bind_rows(
  index_summary %>%
    summarise(
      check = "index_integrity",
      n_groups_checked = n(),
      n_issues = sum(n_duplicate_pairs, na.rm = TRUE),
      n_missing = sum(n_missing_pairs, na.rm = TRUE),
      check_pass = n_issues == 0L & n_missing == 0L
    ),
  seq_summary %>%
    summarise(
      check = "sequencing_name_integrity",
      n_groups_checked = n(),
      n_issues = sum(n_duplicate_values, na.rm = TRUE),
      n_missing = sum(n_missing, na.rm = TRUE),
      check_pass = n_issues == 0L
    ),
  decode_summary %>%
    summarise(
      check = "decode_file_integrity",
      n_groups_checked = n(),
      n_issues =
        sum(n_unmatched_decode, na.rm = TRUE) +
        sum(n_missing_expected, na.rm = TRUE) +
        sum(n_duplicate_decode_pairs, na.rm = TRUE) +
        sum(n_duplicate_expected_pairs, na.rm = TRUE) +
        sum(n_unparsed_substitution_lines, na.rm = TRUE),
      n_missing = sum(n_missing_expected, na.rm = TRUE),
      check_pass = n_issues == 0L
    ),
  generode_summary %>%
    summarise(
      check = "generode_symlink_integrity",
      n_groups_checked = n(),
      n_issues =
        sum(n_mismatches, na.rm = TRUE) +
        sum(n_ids_not_parsed, na.rm = TRUE) +
        sum(n_unparsed_symlink_lines, na.rm = TRUE) +
        sum(n_duplicate_link_paths, na.rm = TRUE),
      n_missing = 0L,
      check_pass = n_issues == 0L
    )
)

#### EXPORT OUTPUTS ####
readr::write_csv(
  individual_evidence,
  file.path(
    output_dir,
    "contamination_evidence_by_individual.csv"
  )
)

readr::write_csv(
  candidate_individuals,
  file.path(
    output_dir,
    "contamination_evidence_candidates.csv"
  )
)

readr::write_csv(
  evidence_summary,
  file.path(
    output_dir,
    "contamination_evidence_summary.csv"
  )
)

readr::write_csv(
  qc_check_summary,
  file.path(
    output_dir,
    "contamination_dataset_qc_summary.csv"
  )
)

readr::write_csv(
  lab_group_summary,
  file.path(
    output_dir,
    "contamination_relatedness_group_tests.csv"
  )
)

readr::write_csv(
  lab_source_summary,
  file.path(
    output_dir,
    "contamination_relatedness_source_summary.csv"
  )
)

readr::write_csv(
  lab_pair_evidence,
  file.path(
    output_dir,
    "contamination_relatedness_observed_pairs.csv"
  )
)

#### CONSOLE SUMMARY ####
message(
  "\nLocation-era-integrated TODO-12 contamination summary complete."
)
message("Outputs written to: ", output_dir)
message("Total individuals: ", nrow(individual_evidence))
message(
  "Individuals with any evidence: ",
  sum(individual_evidence$evidence_flag, na.rm = TRUE)
)
message(
  "Prioritized candidates: ",
  nrow(candidate_individuals)
)
message(
  "High-priority candidates: ",
  sum(
    individual_evidence$candidate_priority == "high",
    na.rm = TRUE
  )
)

print(evidence_summary)
