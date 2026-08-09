#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(purrr)
library(tidyr)
library(ggplot2)

set.seed(123)

output_dir <- file.path(
  "output",
  "TODO-03-location-era-stratified"
)
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 10000
p_value_threshold <- 0.05
primary_metric <- "adjacent_relatedness_mean"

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
  x <- clean_text(x)
  valid <- x[!is.na(x)]
  if (length(valid) == 0) NA_character_ else valid[1]
}

safe_weighted_mean <- function(values, weights) {
  keep <- !is.na(values) & !is.na(weights) & weights > 0
  if (!any(keep)) {
    return(NA_real_)
  }
  weighted.mean(values[keep], weights[keep])
}

safe_mean <- function(values) {
  valid <- values[!is.na(values)]
  if (length(valid) == 0) NA_real_ else mean(valid)
}

safe_quantile <- function(values, probability) {
  valid <- values[!is.na(values)]
  if (length(valid) == 0) {
    return(NA_real_)
  }
  as.numeric(quantile(valid, probability, names = FALSE))
}

summarise_permutation <- function(permuted_values, observed_value) {
  valid <- permuted_values[!is.na(permuted_values)]
  
  if (is.na(observed_value) || length(valid) == 0) {
    return(tibble(
      permutation_mean = NA_real_,
      permutation_sd = NA_real_,
      enrichment_p_value = NA_real_,
      two_sided_p_value = NA_real_
    ))
  }
  
  permutation_mean <- mean(valid)
  permutation_sd <- sd(valid)
  
  enrichment_p_value <-
    (sum(valid >= observed_value) + 1) /
    (length(valid) + 1)
  
  two_sided_p_value <-
    (
      sum(
        abs(valid - permutation_mean) >=
          abs(observed_value - permutation_mean)
      ) + 1
    ) /
    (length(valid) + 1)
  
  tibble(
    permutation_mean,
    permutation_sd,
    enrichment_p_value,
    two_sided_p_value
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
subsampling_source_path <- file.path(
  "data",
  "och_extractions_only.xlsx"
)

if (!file.exists(metadata_path)) {
  stop("Metadata file not found: ", metadata_path)
}

if (!file.exists(relatedness_path)) {
  stop("Relatedness file not found: ", relatedness_path)
}

if (!file.exists(subsampling_source_path)) {
  stop("Subsampling source file not found: ", subsampling_source_path)
}

metadata_raw <- read_csv(
  metadata_path,
  show_col_types = FALSE
)

relatedness_raw <- read_csv(
  relatedness_path,
  show_col_types = FALSE
)

subsampling_source_raw <- read_excel(subsampling_source_path)

metadata_required <- c(
  "sample",
  "individual_key",
  "individual_id",
  "date_subsampling",
  "subsampler"
)

relatedness_required <- c(
  "individual_key1",
  "individual_key2",
  "relatedness"
)

subsampling_source_required <- c(
  "individual_id",
  "date_subsampling",
  "subsampler"
)

missing_metadata <- setdiff(metadata_required, names(metadata_raw))
missing_relatedness <- setdiff(
  relatedness_required,
  names(relatedness_raw)
)
missing_subsampling_source <- setdiff(
  subsampling_source_required,
  names(subsampling_source_raw)
)

if (length(missing_metadata) > 0) {
  stop(
    "Metadata is missing required column(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}

if (length(missing_relatedness) > 0) {
  stop(
    "Relatedness data are missing required column(s): ",
    paste(missing_relatedness, collapse = ", ")
  )
}

if (length(missing_subsampling_source) > 0) {
  stop(
    "Subsampling source is missing required column(s): ",
    paste(missing_subsampling_source, collapse = ", ")
  )
}

# Use era/location columns when available. Otherwise derive them from IDs such
# as ACan001, ACat001, ATum001, CBur001, CCat001, and CTum001.
if (!"era" %in% names(metadata_raw)) {
  metadata_raw$era <- NA_character_
}

if (!"location" %in% names(metadata_raw)) {
  metadata_raw$location <- NA_character_
}

#### BUILD CLEAN METADATA ####
metadata_key <- metadata_raw %>%
  transmute(
    sample = clean_text(sample),
    individual_id = clean_text(individual_id),
    individual_key = normalize_individual_key(individual_key),
    date_subsampling = clean_text(date_subsampling),
    subsampler = clean_text(subsampler),
    era_metadata = clean_text(era),
    location_metadata = clean_text(location)
  ) %>%
  mutate(
    date_subsampling_date = as.Date(
      str_sub(date_subsampling, 1, 10)
    ),
    individual_num = suppressWarnings(
      as.integer(str_extract(individual_key, "[0-9]+$"))
    ),
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    ),
    era_derived = case_when(
      str_starts(population_code, "A") ~ "historical",
      str_starts(population_code, "C") ~ "contemporary",
      TRUE ~ NA_character_
    ),
    location_derived = str_remove(population_code, "^[AC]"),
    era = coalesce(
      era_derived,
      str_to_lower(era_metadata)
    ),
    location = coalesce(
      location_derived,
      str_to_upper(location_metadata)
    ),
    location_era = paste(era, location, sep = "|")
  ) %>%
  filter(!is.na(individual_key)) %>%
  arrange(
    date_subsampling_date,
    subsampler,
    individual_num,
    individual_id,
    individual_key
  ) %>%
  distinct(individual_key, .keep_all = TRUE)

#### RECONSTRUCT SUBSAMPLING ORDER BEFORE SEQUENCING FILTER ####
# Issue #10: adjacency must be established from the complete tissue-processing
# source, not after restricting to sequenced individuals. The issue reviewer
# confirmed that specimen-number order is appropriate within a date,
# subsampler, and population (era/location) group.
subsampling_source <- subsampling_source_raw %>%
  mutate(source_row = row_number()) %>%
  transmute(
    source_row,
    individual_id = clean_text(individual_id),
    individual_key = normalize_individual_key(individual_id),
    date_subsampling = clean_text(date_subsampling),
    subsampler = clean_text(subsampler)
  ) %>%
  mutate(
    date_subsampling_date = as.Date(
      str_sub(date_subsampling, 1, 10)
    ),
    individual_num = suppressWarnings(
      as.integer(str_extract(individual_key, "[0-9]+$"))
    ),
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    ),
    era = case_when(
      str_starts(population_code, "A") ~ "historical",
      str_starts(population_code, "C") ~ "contemporary",
      TRUE ~ NA_character_
    ),
    location = str_remove(population_code, "^[AC]"),
    location_era = paste(era, location, sep = "|")
  )

duplicate_source_keys <- subsampling_source %>%
  filter(!is.na(individual_key)) %>%
  count(individual_key, name = "n_source_records") %>%
  filter(n_source_records > 1)

if (nrow(duplicate_source_keys) > 0) {
  stop(
    "Subsampling source contains duplicate individual IDs: ",
    paste(head(duplicate_source_keys$individual_key, 10), collapse = ", ")
  )
}

subsampling_order <- subsampling_source %>%
  filter(
    !is.na(individual_key),
    !is.na(date_subsampling_date),
    !is.na(subsampler),
    !is.na(population_code),
    !is.na(individual_num)
  ) %>%
  group_by(
    date_subsampling_date,
    subsampler,
    population_code,
    era,
    location,
    location_era
  ) %>%
  arrange(individual_num, individual_key, .by_group = TRUE) %>%
  mutate(
    subsampling_order = row_number(),
    previous_source_individual = lag(individual_key),
    next_source_individual = lead(individual_key),
    order_source = paste0(
      "specimen_number_within_date_subsampler_population;",
      "data/och_extractions_only.xlsx"
    ),
    order_verified = TRUE
  ) %>%
  ungroup()

source_physical_pairs <- subsampling_order %>%
  group_by(
    date_subsampling_date,
    subsampler,
    population_code,
    era,
    location,
    location_era
  ) %>%
  arrange(subsampling_order, .by_group = TRUE) %>%
  mutate(
    individual_key2 = lead(individual_key),
    subsampling_order2 = lead(subsampling_order),
    source_row2 = lead(source_row)
  ) %>%
  ungroup() %>%
  filter(!is.na(individual_key2)) %>%
  transmute(
    date_subsampling_date,
    subsampler,
    population_code,
    era,
    location,
    location_era,
    subsampling_order1 = subsampling_order,
    subsampling_order2,
    source_row1 = source_row,
    source_row2,
    individual_key1 = individual_key,
    individual_key2,
    pair_id = paste(
      pmin(individual_key1, individual_key2),
      pmax(individual_key1, individual_key2),
      sep = "||"
    )
  )

sequenced_physical_pairs <- source_physical_pairs %>%
  filter(
    individual_key1 %in% metadata_key$individual_key,
    individual_key2 %in% metadata_key$individual_key
  )

omitted_tissues <- subsampling_order %>%
  filter(!individual_key %in% metadata_key$individual_key) %>%
  select(
    date_subsampling_date,
    subsampler,
    population_code,
    era,
    location,
    location_era,
    subsampling_order,
    source_row,
    individual_key,
    previous_source_individual,
    next_source_individual,
    order_source,
    order_verified
  )

# Reproduce the former post-filter adjacency solely for diagnostics. These
# pairs are not used in the corrected analysis.
legacy_pairs <- metadata_key %>%
  filter(
    !is.na(date_subsampling_date),
    !is.na(subsampler),
    !is.na(era),
    !is.na(location)
  ) %>%
  group_by(date_subsampling_date, subsampler) %>%
  arrange(
    individual_num,
    individual_id,
    individual_key,
    .by_group = TRUE
  ) %>%
  mutate(
    individual_key2 = lead(individual_key),
    era2 = lead(era),
    location2 = lead(location)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(individual_key2),
    era == era2,
    location == location2
  ) %>%
  transmute(
    date_subsampling_date,
    subsampler,
    era,
    location,
    location_era,
    individual_key1 = individual_key,
    individual_key2,
    pair_id = paste(
      pmin(individual_key1, individual_key2),
      pmax(individual_key1, individual_key2),
      sep = "||"
    )
  )

prevented_bridged_pairs <- legacy_pairs %>%
  anti_join(
    sequenced_physical_pairs %>% select(pair_id),
    by = "pair_id"
  ) %>%
  left_join(
    subsampling_order %>%
      select(
        individual_key1 = individual_key,
        population_code,
        subsampling_order1 = subsampling_order,
        source_row1 = source_row
      ),
    by = "individual_key1"
  ) %>%
  left_join(
    subsampling_order %>%
      select(
        individual_key2 = individual_key,
        subsampling_order2 = subsampling_order,
        source_row2 = source_row
      ),
    by = "individual_key2"
  ) %>%
  mutate(
    n_omitted_tissues_between =
      abs(subsampling_order2 - subsampling_order1) - 1L,
    omitted_individuals = pmap_chr(
      list(
        date_subsampling_date,
        subsampler,
        population_code,
        pmin(subsampling_order1, subsampling_order2),
        pmax(subsampling_order1, subsampling_order2)
      ),
      function(
        date_value,
        subsampler_value,
        population_value,
        order_min,
        order_max
      ) {
        subsampling_order %>%
          filter(
            date_subsampling_date == date_value,
            subsampler == subsampler_value,
            population_code == population_value,
            subsampling_order > order_min,
            subsampling_order < order_max
          ) %>%
          pull(individual_key) %>%
          paste(collapse = ";")
      }
    )
  ) %>%
  arrange(
    date_subsampling_date,
    subsampler,
    population_code,
    subsampling_order1
  )

metadata_diagnostics <- bind_rows(
  tibble(
    diagnostic = "individuals_in_metadata",
    count = nrow(metadata_key),
    examples = ""
  ),
  tibble(
    diagnostic = "missing_subsampling_date",
    count = sum(is.na(metadata_key$date_subsampling_date)),
    examples = paste(
      head(
        metadata_key$individual_key[
          is.na(metadata_key$date_subsampling_date)
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "missing_subsampler",
    count = sum(is.na(metadata_key$subsampler)),
    examples = paste(
      head(
        metadata_key$individual_key[is.na(metadata_key$subsampler)],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "missing_era_or_location",
    count = sum(
      is.na(metadata_key$era) |
        is.na(metadata_key$location)
    ),
    examples = paste(
      head(
        metadata_key$individual_key[
          is.na(metadata_key$era) |
            is.na(metadata_key$location)
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "tissues_in_complete_subsampling_source",
    count = nrow(subsampling_order),
    examples = ""
  ),
  tibble(
    diagnostic = "source_physical_adjacent_pairs",
    count = nrow(source_physical_pairs),
    examples = ""
  ),
  tibble(
    diagnostic = "sequenced_physical_adjacent_pairs_retained",
    count = nrow(sequenced_physical_pairs),
    examples = ""
  ),
  tibble(
    diagnostic = "sequenced_individuals_missing_source_order",
    count = sum(
      !metadata_key$individual_key %in% subsampling_order$individual_key
    ),
    examples = paste(
      head(
        metadata_key$individual_key[
          !metadata_key$individual_key %in%
            subsampling_order$individual_key
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "source_tissues_omitted_from_sequenced_analysis",
    count = nrow(omitted_tissues),
    examples = paste(
      head(omitted_tissues$individual_key, 10),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "post_filter_bridged_pairs_prevented",
    count = nrow(prevented_bridged_pairs),
    examples = paste(
      head(prevented_bridged_pairs$pair_id, 10),
      collapse = ";"
    )
  )
)

analysis_metadata <- metadata_key %>%
  left_join(
    subsampling_order %>%
      select(
        individual_key,
        subsampling_order,
        source_row,
        order_source,
        order_verified
      ),
    by = "individual_key"
  ) %>%
  mutate(
    missing_order_reason = if_else(
      is.na(subsampling_order),
      "not_found_in_complete_subsampling_source",
      NA_character_
    )
  ) %>%
  filter(
    !is.na(date_subsampling_date),
    !is.na(subsampler),
    !is.na(era),
    !is.na(location),
    !is.na(subsampling_order)
  ) %>%
  group_by(date_subsampling_date, subsampler) %>%
  arrange(
    population_code,
    subsampling_order,
    individual_id,
    individual_key,
    .by_group = TRUE
  ) %>%
  mutate(processing_position = subsampling_order) %>%
  ungroup()

#### BUILD UNDIRECTED RELATEDNESS LOOKUP ####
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
  group_by(pair_id, pair_a, pair_b) %>%
  summarise(
    relatedness = mean(relatedness, na.rm = TRUE),
    .groups = "drop"
  )

relatedness_lookup <- setNames(
  relatedness_pairs$relatedness,
  relatedness_pairs$pair_id
)

get_pair_relatedness <- function(key_a, key_b) {
  pair_ids <- paste(
    pmin(key_a, key_b),
    pmax(key_a, key_b),
    sep = "||"
  )
  unname(relatedness_lookup[pair_ids])
}

metadata_relatedness_overlap <- analysis_metadata %>%
  summarise(
    n_metadata_ids = n_distinct(individual_key),
    n_ids_in_relatedness = n_distinct(
      individual_key[
        individual_key %in% c(
          relatedness_pairs$pair_a,
          relatedness_pairs$pair_b
        )
      ]
    )
  )

message(
  "Subsampling metadata IDs matched to relatedness data: ",
  metadata_relatedness_overlap$n_ids_in_relatedness,
  " of ",
  metadata_relatedness_overlap$n_metadata_ids
)

#### METRIC FUNCTION ####
metrics_from_pair_index <- function(keys, pair_index) {
  if (nrow(pair_index) == 0) {
    return(tibble(
      n_adjacent_pairs = 0L,
      n_adjacent_pairs_with_data = 0L,
      adjacent_relatedness_mean = NA_real_,
      adjacent_relatedness_median = NA_real_,
      adjacent_relatedness_max = NA_real_
    ))
  }
  
  adjacent_values <- get_pair_relatedness(
    keys[pair_index$source_index],
    keys[pair_index$neighbor_index]
  )
  
  valid <- adjacent_values[!is.na(adjacent_values)]
  
  tibble(
    n_adjacent_pairs = nrow(pair_index),
    n_adjacent_pairs_with_data = length(valid),
    adjacent_relatedness_mean = if (length(valid) > 0) {
      mean(valid)
    } else NA_real_,
    adjacent_relatedness_median = if (length(valid) > 0) {
      median(valid)
    } else NA_real_,
    adjacent_relatedness_max = if (length(valid) > 0) {
      max(valid)
    } else NA_real_
  )
}

#### STRATIFIED BATCH ANALYSIS ####
analyze_subsampling_batch <- function(batch_df, batch_index) {
  batch_df <- batch_df %>%
    arrange(population_code, processing_position)
  
  date_value <- batch_df$date_subsampling_date[1]
  subsampler_value <- batch_df$subsampler[1]
  batch_id <- paste(date_value, subsampler_value, sep = "|")
  
  strata <- batch_df %>%
    distinct(era, location, location_era) %>%
    arrange(era, location)
  
  all_physical_pairs <- if (nrow(batch_df) >= 2) {
    tibble(
      source_index = seq_len(nrow(batch_df) - 1L),
      neighbor_index = seq.int(2L, nrow(batch_df))
    ) %>%
      filter(
        batch_df$population_code[source_index] ==
          batch_df$population_code[neighbor_index],
        batch_df$subsampling_order[neighbor_index] ==
          batch_df$subsampling_order[source_index] + 1L
      )
  } else {
    tibble(
      source_index = integer(),
      neighbor_index = integer()
    )
  }
  
  pair_indexes <- pmap(
    strata,
    function(era, location, location_era) {
      all_physical_pairs %>%
        filter(
          batch_df$era[source_index] == era,
          batch_df$era[neighbor_index] == era,
          batch_df$location[source_index] == location,
          batch_df$location[neighbor_index] == location
        )
    }
  )
  
  observed_metrics <- map2_dfr(
    pair_indexes,
    seq_len(nrow(strata)),
    function(pair_index, stratum_index) {
      stratum <- strata[stratum_index, ]
      
      metrics_from_pair_index(
        batch_df$individual_key,
        pair_index
      ) %>%
        mutate(
          batch_id = batch_id,
          date_subsampling_date = date_value,
          subsampler = subsampler_value,
          era = stratum$era,
          location = stratum$location,
          location_era = stratum$location_era,
          n_batch = nrow(batch_df),
          n_stratum = sum(
            batch_df$location_era == stratum$location_era
          ),
          .before = 1
        )
    }
  )
  
  observed_pairs <- map2_dfr(
    pair_indexes,
    seq_len(nrow(strata)),
    function(pair_index, stratum_index) {
      if (nrow(pair_index) == 0) {
        return(tibble())
      }
      
      stratum <- strata[stratum_index, ]
      
      tibble(
        batch_id = batch_id,
        date_subsampling_date = date_value,
        subsampler = subsampler_value,
        era = stratum$era,
        location = stratum$location,
        location_era = stratum$location_era,
        processing_position1 = batch_df$subsampling_order[
          pair_index$source_index
        ],
        processing_position2 = batch_df$subsampling_order[
          pair_index$neighbor_index
        ],
        source_row1 = batch_df$source_row[
          pair_index$source_index
        ],
        source_row2 = batch_df$source_row[
          pair_index$neighbor_index
        ],
        order_source = batch_df$order_source[
          pair_index$source_index
        ],
        order_verified =
          batch_df$order_verified[pair_index$source_index] &
          batch_df$order_verified[pair_index$neighbor_index],
        individual_key1 = batch_df$individual_key[
          pair_index$source_index
        ],
        individual_key2 = batch_df$individual_key[
          pair_index$neighbor_index
        ]
      ) %>%
        mutate(
          relatedness = get_pair_relatedness(
            individual_key1,
            individual_key2
          )
        )
    }
  )
  
  permutation_metrics <- if (
    nrow(batch_df) >= 2 &&
    n_permutations > 0
  ) {
    map_dfr(
      seq_len(n_permutations),
      function(permutation_index) {
        permuted_keys <- batch_df$individual_key
        
        for (stratum_value in unique(batch_df$location_era)) {
          stratum_positions <- which(
            batch_df$location_era == stratum_value
          )
          permuted_keys[stratum_positions] <- sample(
            permuted_keys[stratum_positions],
            replace = FALSE
          )
        }
        
        map2_dfr(
          pair_indexes,
          seq_len(nrow(strata)),
          function(pair_index, stratum_index) {
            stratum <- strata[stratum_index, ]
            
            metrics_from_pair_index(
              permuted_keys,
              pair_index
            ) %>%
              mutate(
                batch_id = batch_id,
                date_subsampling_date = date_value,
                subsampler = subsampler_value,
                era = stratum$era,
                location = stratum$location,
                location_era = stratum$location_era,
                permutation = permutation_index,
                .before = 1
              )
          }
        )
      }
    )
  } else {
    tibble(
      batch_id = character(),
      date_subsampling_date = as.Date(character()),
      subsampler = character(),
      era = character(),
      location = character(),
      location_era = character(),
      permutation = integer(),
      n_adjacent_pairs = integer(),
      n_adjacent_pairs_with_data = integer(),
      adjacent_relatedness_mean = numeric(),
      adjacent_relatedness_median = numeric(),
      adjacent_relatedness_max = numeric()
    )
  }
  
  metric_names <- c(
    "adjacent_relatedness_mean",
    "adjacent_relatedness_median",
    "adjacent_relatedness_max"
  )
  
  permutation_summary <- pmap_dfr(
    observed_metrics,
    function(...) {
      observed_row <- tibble(...)
      current_batch <- observed_row$batch_id
      current_stratum <- observed_row$location_era
      
      map_dfr(metric_names, function(metric_name) {
        permutation_values <- if (nrow(permutation_metrics) == 0) {
          numeric(0)
        } else {
          permutation_metrics %>%
            filter(
              batch_id == current_batch,
              location_era == current_stratum
            ) %>%
            pull(all_of(metric_name))
        }
        
        observed_value <- observed_row[[metric_name]]
        
        summarise_permutation(
          permutation_values,
          observed_value
        ) %>%
          mutate(
            batch_id = current_batch,
            date_subsampling_date =
              observed_row$date_subsampling_date,
            subsampler = observed_row$subsampler,
            era = observed_row$era,
            location = observed_row$location,
            location_era = current_stratum,
            n_batch = observed_row$n_batch,
            n_stratum = observed_row$n_stratum,
            n_adjacent_pairs = observed_row$n_adjacent_pairs,
            n_adjacent_pairs_with_data =
              observed_row$n_adjacent_pairs_with_data,
            metric = metric_name,
            observed_value = observed_value,
            .before = 1
          )
      })
    }
  )
  
  list(
    metrics = observed_metrics,
    pairs = observed_pairs,
    permutation_summary = permutation_summary,
    permutation_distributions = permutation_metrics
  )
}

subsampling_batches <- analysis_metadata %>%
  group_by(date_subsampling_date, subsampler) %>%
  group_split()

batch_results <- map2(
  subsampling_batches,
  seq_along(subsampling_batches),
  analyze_subsampling_batch
)

adjacency_metrics <- map_dfr(batch_results, "metrics")
observed_adjacent_pairs <- map_dfr(batch_results, "pairs")
permutation_summary <- map_dfr(
  batch_results,
  "permutation_summary"
)
permutation_distributions <- map_dfr(
  batch_results,
  "permutation_distributions"
)

#### FDR-ADJUSTED BATCH RESULTS ####
permutation_summary <- permutation_summary %>%
  mutate(
    analysis_role = if_else(
      metric == primary_metric,
      "primary",
      "sensitivity"
    ),
    observed_minus_permuted = observed_value - permutation_mean,
    enrichment_q_value = NA_real_,
    enrichment_flag = FALSE,
    enrichment_fdr_flag = FALSE
  )

primary_rows <- which(
  permutation_summary$metric == primary_metric &
    !is.na(permutation_summary$enrichment_p_value)
)

permutation_summary$enrichment_q_value[primary_rows] <- p.adjust(
  permutation_summary$enrichment_p_value[primary_rows],
  method = "BH"
)
permutation_summary$enrichment_flag[primary_rows] <-
  permutation_summary$enrichment_p_value[primary_rows] <=
  p_value_threshold
permutation_summary$enrichment_fdr_flag[primary_rows] <-
  permutation_summary$enrichment_q_value[primary_rows] <=
  p_value_threshold

#### POOLED SUBSAMPLER × ERA × LOCATION SUMMARY ####
observed_person_stratum <- adjacency_metrics %>%
  group_by(subsampler, era, location, location_era) %>%
  summarise(
    n_batches = n_distinct(batch_id),
    n_individuals = sum(n_stratum),
    n_adjacent_pairs = sum(n_adjacent_pairs),
    observed_value = safe_weighted_mean(
      adjacent_relatedness_mean,
      n_adjacent_pairs_with_data
    ),
    n_adjacent_pairs_with_data = sum(
      n_adjacent_pairs_with_data
    ),
    .groups = "drop"
  )

permuted_person_stratum <- permutation_distributions %>%
  group_by(
    subsampler,
    era,
    location,
    location_era,
    permutation
  ) %>%
  summarise(
    permuted_value = safe_weighted_mean(
      adjacent_relatedness_mean,
      n_adjacent_pairs_with_data
    ),
    .groups = "drop"
  )

person_location_era_summary <- observed_person_stratum %>%
  pmap_dfr(function(
    subsampler,
    era,
    location,
    location_era,
    n_batches,
    n_individuals,
    n_adjacent_pairs,
    n_adjacent_pairs_with_data,
    observed_value
  ) {
    permutation_values <- permuted_person_stratum %>%
      filter(
        .data$subsampler == .env$subsampler,
        .data$era == .env$era,
        .data$location == .env$location
      ) %>%
      pull(permuted_value)
    
    summarise_permutation(
      permutation_values,
      observed_value
    ) %>%
      mutate(
        subsampler = subsampler,
        era = era,
        location = location,
        location_era = location_era,
        n_batches = n_batches,
        n_individuals = n_individuals,
        n_adjacent_pairs = n_adjacent_pairs,
        n_adjacent_pairs_with_data =
          n_adjacent_pairs_with_data,
        metric = primary_metric,
        observed_value = observed_value,
        .before = 1
      )
  }) %>%
  mutate(
    enrichment_q_value = p.adjust(
      enrichment_p_value,
      method = "BH"
    ),
    enrichment_flag =
      !is.na(enrichment_p_value) &
      enrichment_p_value <= p_value_threshold,
    enrichment_fdr_flag =
      !is.na(enrichment_q_value) &
      enrichment_q_value <= p_value_threshold,
    observed_minus_permuted =
      observed_value - permutation_mean,
    sufficient_pairs = n_adjacent_pairs_with_data >= 2
  ) %>%
  arrange(era, location, subsampler)

#### ERA-LOCATION NULL REFERENCE SUMMARY ####
panel_null_distribution <- permutation_distributions %>%
  group_by(era, location, location_era, permutation) %>%
  summarise(
    null_relatedness = safe_weighted_mean(
      adjacent_relatedness_mean,
      n_adjacent_pairs_with_data
    ),
    n_batches = n_distinct(batch_id),
    n_adjacent_pairs_with_data = sum(
      n_adjacent_pairs_with_data
    ),
    .groups = "drop"
  )

panel_null_summary <- panel_null_distribution %>%
  group_by(era, location, location_era) %>%
  summarise(
    n_permutations = sum(!is.na(null_relatedness)),
    n_batches = max(n_batches),
    n_adjacent_pairs_with_data = max(
      n_adjacent_pairs_with_data
    ),
    permutation_mean = safe_mean(null_relatedness),
    null_lower_95 = safe_quantile(null_relatedness, 0.025),
    null_upper_95 = safe_quantile(null_relatedness, 0.975),
    .groups = "drop"
  ) %>%
  arrange(era, location)

#### EXPORT OUTPUTS ####
write_csv(
  adjacency_metrics,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_adjacency_metrics.csv"
  )
)

write_csv(
  observed_adjacent_pairs,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_observed_adjacent_pairs.csv"
  )
)

write_csv(
  permutation_summary,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_permutation_summary.csv"
  )
)

write_csv(
  permutation_distributions,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_permutation_distributions.csv"
  )
)

write_csv(
  person_location_era_summary,
  file.path(
    output_dir,
    "tissue_subsampler_location_era_summary.csv"
  )
)

write_csv(
  metadata_diagnostics,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_diagnostics.csv"
  )
)

write_csv(
  panel_null_summary,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_panel_null_summary.csv"
  )
)

write_csv(
  omitted_tissues,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_omitted_tissues.csv"
  )
)

write_csv(
  prevented_bridged_pairs,
  file.path(
    output_dir,
    "tissue_subsampling_location_era_prevented_bridged_pairs.csv"
  )
)

#### VISUALIZATION 1: OBSERVED VS PERMUTED ####
plot_data <- person_location_era_summary %>%
  filter(
    sufficient_pairs,
    !is.na(observed_value),
    !is.na(permutation_mean)
  ) %>%
  mutate(
    stratum_label = paste(era, location, sep = " | ")
  )

observed_vs_permuted_plot <- ggplot(
  plot_data,
  aes(
    x = permutation_mean,
    y = observed_value,
    color = subsampler,
    shape = enrichment_fdr_flag
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_point(aes(size = n_adjacent_pairs_with_data), alpha = 0.85) +
  facet_grid(era ~ location) +
  labs(
    title = "Tissue-Subsampling Adjacency Relatedness",
    subtitle = paste0(
      "Permutations preserve date, subsampler, era, location, ",
      "and the physical positions of each biological stratum"
    ),
    x = "Permuted mean adjacent relatedness",
    y = "Observed mean adjacent relatedness",
    color = "Subsampler",
    shape = "FDR significant",
    size = "Adjacent pairs"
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
    "tissue_subsampling_location_era_observed_vs_permuted.png"
  ),
  plot = observed_vs_permuted_plot,
  width = 11,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 2: EFFECT BY PERSON AND STRATUM ####
effect_plot <- plot_data %>%
  mutate(
    subsampler = factor(subsampler),
    fdr_result = if_else(
      enrichment_fdr_flag,
      "FDR significant",
      "Not FDR significant"
    )
  ) %>%
  ggplot(
    aes(
      x = observed_minus_permuted,
      y = subsampler,
      color = fdr_result,
      size = n_adjacent_pairs_with_data
    )
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(alpha = 0.85) +
  facet_grid(era ~ location, scales = "free_y", space = "free_y") +
  labs(
    title = "Subsampler Effect Within Location and Era",
    subtitle = paste0(
      "Positive values indicate greater adjacent relatedness than the ",
      "location-era-constrained permutation expectation"
    ),
    x = "Observed minus permuted mean relatedness",
    y = "Subsampler",
    color = "Permutation result",
    size = "Adjacent pairs"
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
    "tissue_subsampler_effect_by_location_era.png"
  ),
  plot = effect_plot,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 3: OBSERVED ADJACENT PAIRS ####
pair_plot_data <- observed_adjacent_pairs %>%
  filter(!is.na(relatedness)) %>%
  mutate(
    stratum_label = paste(era, location, sep = " | ")
  )

pair_plot <- ggplot(
  pair_plot_data,
    aes(
      x = subsampler,
      y = relatedness,
      color = stratum_label
    )
  ) +
  geom_hline(
    data = panel_null_summary,
    aes(yintercept = permutation_mean),
    linetype = "dashed",
    color = "grey25",
    linewidth = 0.7
  ) +
  geom_hline(
    data = panel_null_summary,
    aes(yintercept = null_lower_95),
    linetype = "dotted",
    color = "grey45",
    linewidth = 0.6
  ) +
  geom_hline(
    data = panel_null_summary,
    aes(yintercept = null_upper_95),
    linetype = "dotted",
    color = "grey45",
    linewidth = 0.6
  ) +
  geom_boxplot(outlier.shape = NA, alpha = 0.2) +
  geom_jitter(width = 0.15, alpha = 0.65) +
  facet_grid(era ~ location, scales = "free_x", space = "free_x") +
  labs(
    title = "Observed Adjacent-Pair Relatedness by Subsampler",
    subtitle = paste0(
      "Dashed: panel permutation mean; dotted: panel 95% null interval"
    ),
    x = "Subsampler",
    y = "NGSremix relatedness",
    color = "Era | location"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(
    output_dir,
    "tissue_subsampling_observed_pairs_by_location_era.png"
  ),
  plot = pair_plot,
  width = 14,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
message("\nLocation-era-stratified TODO-03 analysis complete.")
message("Outputs written to: ", output_dir)
message("Processing batches analyzed: ", length(subsampling_batches))
message(
  "Subsampler-location-era combinations with at least two relatedness pairs: ",
  sum(person_location_era_summary$sufficient_pairs, na.rm = TRUE)
)
message(
  "FDR-significant subsampler-location-era combinations: ",
  sum(person_location_era_summary$enrichment_fdr_flag, na.rm = TRUE)
)

print(person_location_era_summary)
