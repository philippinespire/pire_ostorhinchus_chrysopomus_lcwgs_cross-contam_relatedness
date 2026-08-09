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

output_dir <- file.path(
  "output",
  "TODO-04-location-era-stratified"
)
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 10000
p_value_threshold <- 0.05
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25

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

if (!file.exists(metadata_path)) {
  stop("Metadata file not found: ", metadata_path)
}

if (!file.exists(relatedness_path)) {
  stop("Relatedness file not found: ", relatedness_path)
}

metadata_raw <- read_csv(
  metadata_path,
  show_col_types = FALSE
)

relatedness_raw <- read_csv(
  relatedness_path,
  show_col_types = FALSE
)

metadata_required <- c(
  "sample",
  "individual_key",
  "individual_id",
  "date_extracting",
  "tube_stuffer"
)

relatedness_required <- c(
  "individual_key1",
  "individual_key2",
  "relatedness"
)

missing_metadata <- setdiff(metadata_required, names(metadata_raw))
missing_relatedness <- setdiff(
  relatedness_required,
  names(relatedness_raw)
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
    date_extracting = clean_text(date_extracting),
    tube_stuffer = clean_text(tube_stuffer),
    era_metadata = clean_text(era),
    location_metadata = clean_text(location)
  ) %>%
  mutate(
    date_extracting_date = as.Date(
      str_sub(date_extracting, 1, 10)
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
    date_extracting_date,
    tube_stuffer,
    individual_num,
    individual_id,
    individual_key
  ) %>%
  distinct(individual_key, .keep_all = TRUE)

metadata_diagnostics <- bind_rows(
  tibble(
    diagnostic = "individuals_in_metadata",
    count = nrow(metadata_key),
    examples = ""
  ),
  tibble(
    diagnostic = "missing_extraction_date",
    count = sum(is.na(metadata_key$date_extracting_date)),
    examples = paste(
      head(
        metadata_key$individual_key[
          is.na(metadata_key$date_extracting_date)
        ],
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "missing_tube_stuffer",
    count = sum(is.na(metadata_key$tube_stuffer)),
    examples = paste(
      head(
        metadata_key$individual_key[is.na(metadata_key$tube_stuffer)],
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
  )
)

analysis_metadata <- metadata_key %>%
  filter(
    !is.na(date_extracting_date),
    !is.na(tube_stuffer),
    !is.na(era),
    !is.na(location)
  ) %>%
  group_by(date_extracting_date, tube_stuffer) %>%
  arrange(
    individual_num,
    individual_id,
    individual_key,
    .by_group = TRUE
  ) %>%
  mutate(processing_position = row_number()) %>%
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
  "Extraction metadata IDs matched to relatedness data: ",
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
      adjacent_relatedness_max = NA_real_,
      prop_adjacent_relatedness_ge_0_125 = NA_real_,
      prop_adjacent_relatedness_ge_0_25 = NA_real_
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
    } else NA_real_,
    prop_adjacent_relatedness_ge_0_125 = if (length(valid) > 0) {
      mean(valid >= relatedness_threshold_low)
    } else NA_real_,
    prop_adjacent_relatedness_ge_0_25 = if (length(valid) > 0) {
      mean(valid >= relatedness_threshold_high)
    } else NA_real_
  )
}

#### STRATIFIED BATCH ANALYSIS ####
analyze_extraction_batch <- function(batch_df, batch_index) {
  batch_df <- batch_df %>%
    arrange(processing_position)
  
  date_value <- batch_df$date_extracting_date[1]
  tube_stuffer_value <- batch_df$tube_stuffer[1]
  batch_id <- paste(date_value, tube_stuffer_value, sep = "|")
  
  strata <- batch_df %>%
    distinct(era, location, location_era) %>%
    arrange(era, location)
  
  all_physical_pairs <- if (nrow(batch_df) >= 2) {
    tibble(
      source_index = seq_len(nrow(batch_df) - 1L),
      neighbor_index = seq.int(2L, nrow(batch_df))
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
          date_extracting_date = date_value,
          tube_stuffer = tube_stuffer_value,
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
        date_extracting_date = date_value,
        tube_stuffer = tube_stuffer_value,
        era = stratum$era,
        location = stratum$location,
        location_era = stratum$location_era,
        processing_position1 = pair_index$source_index,
        processing_position2 = pair_index$neighbor_index,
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
                date_extracting_date = date_value,
                tube_stuffer = tube_stuffer_value,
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
      date_extracting_date = as.Date(character()),
      tube_stuffer = character(),
      era = character(),
      location = character(),
      location_era = character(),
      permutation = integer(),
      n_adjacent_pairs = integer(),
      n_adjacent_pairs_with_data = integer(),
      adjacent_relatedness_mean = numeric(),
      adjacent_relatedness_median = numeric(),
      adjacent_relatedness_max = numeric(),
      prop_adjacent_relatedness_ge_0_125 = numeric(),
      prop_adjacent_relatedness_ge_0_25 = numeric()
    )
  }
  
  metric_names <- c(
    "adjacent_relatedness_mean",
    "adjacent_relatedness_median",
    "adjacent_relatedness_max",
    "prop_adjacent_relatedness_ge_0_125",
    "prop_adjacent_relatedness_ge_0_25"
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
            date_extracting_date =
              observed_row$date_extracting_date,
            tube_stuffer = observed_row$tube_stuffer,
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

extraction_batches <- analysis_metadata %>%
  group_by(date_extracting_date, tube_stuffer) %>%
  group_split()

batch_results <- map2(
  extraction_batches,
  seq_along(extraction_batches),
  analyze_extraction_batch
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
  group_by(metric) %>%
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
      enrichment_q_value <= p_value_threshold
  ) %>%
  ungroup()

#### POOLED TUBE STUFFER × ERA × LOCATION SUMMARY ####
primary_metric <- "adjacent_relatedness_mean"

observed_person_stratum <- adjacency_metrics %>%
  group_by(tube_stuffer, era, location, location_era) %>%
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
    tube_stuffer,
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
    tube_stuffer,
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
        .data$tube_stuffer == .env$tube_stuffer,
        .data$era == .env$era,
        .data$location == .env$location
      ) %>%
      pull(permuted_value)
    
    summarise_permutation(
      permutation_values,
      observed_value
    ) %>%
      mutate(
        tube_stuffer = tube_stuffer,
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
  arrange(era, location, tube_stuffer)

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
    "extraction_order_location_era_adjacency_metrics.csv"
  )
)

write_csv(
  observed_adjacent_pairs,
  file.path(
    output_dir,
    "extraction_order_location_era_observed_adjacent_pairs.csv"
  )
)

write_csv(
  permutation_summary,
  file.path(
    output_dir,
    "extraction_order_location_era_permutation_summary.csv"
  )
)

write_csv(
  permutation_distributions,
  file.path(
    output_dir,
    "extraction_order_location_era_permutation_distributions.csv"
  )
)

write_csv(
  person_location_era_summary,
  file.path(
    output_dir,
    "tube_stuffer_location_era_summary.csv"
  )
)

write_csv(
  panel_null_summary,
  file.path(
    output_dir,
    "extraction_order_location_era_panel_null_summary.csv"
  )
)

write_csv(
  metadata_diagnostics,
  file.path(
    output_dir,
    "extraction_order_location_era_diagnostics.csv"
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
    color = tube_stuffer,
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
    title = "Extraction-Order Adjacency Relatedness",
    subtitle = paste0(
      "Permutations preserve date, tube_stuffer, era, location, ",
      "and the physical positions of each biological stratum"
    ),
    x = "Permuted mean adjacent relatedness",
    y = "Observed mean adjacent relatedness",
    color = "Tube stuffer",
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
    "extraction_order_location_era_observed_vs_permuted.png"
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
    tube_stuffer = factor(tube_stuffer),
    fdr_result = if_else(
      enrichment_fdr_flag,
      "FDR significant",
      "Not FDR significant"
    )
  ) %>%
  ggplot(
    aes(
      x = observed_minus_permuted,
      y = tube_stuffer,
      color = fdr_result,
      size = n_adjacent_pairs_with_data
    )
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(alpha = 0.85) +
  facet_grid(era ~ location, scales = "free_y", space = "free_y") +
  labs(
    title = "Tube-Stuffer Effect Within Location and Era",
    subtitle = paste0(
      "Positive values indicate greater adjacent relatedness than the ",
      "location-era-constrained permutation expectation"
    ),
    x = "Observed minus permuted mean relatedness",
    y = "Tube stuffer",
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
    "tube_stuffer_effect_by_location_era.png"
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
      x = tube_stuffer,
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
    title = "Observed Adjacent-Pair Relatedness by Tube Stuffer",
    subtitle = paste0(
      "Dashed: panel permutation mean; dotted: panel 95% null interval"
    ),
    x = "Tube stuffer",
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
    "extraction_order_observed_pairs_by_location_era.png"
  ),
  plot = pair_plot,
  width = 14,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
message("\nLocation-era-stratified TODO-04 analysis complete.")
message("Outputs written to: ", output_dir)
message("Processing batches analyzed: ", length(extraction_batches))
message(
  "Tube-stuffer-location-era combinations with at least two relatedness pairs: ",
  sum(person_location_era_summary$sufficient_pairs, na.rm = TRUE)
)
message(
  "FDR-significant tube-stuffer-location-era combinations: ",
  sum(person_location_era_summary$enrichment_fdr_flag, na.rm = TRUE)
)

print(person_location_era_summary)
