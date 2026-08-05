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

output_dir <- file.path("output", "TODO-03")
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 1000

# Thresholds are descriptive only:
# 0.125 is approximately the expected relatedness of first cousins.
# 0.25 is approximately the expected relatedness of half-siblings.
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25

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

#### LOAD INPUTS ####
metadata_raw <- readr::read_csv(
  file.path(relatedness_dir, "relatedness_master_metadata.csv"),
  show_col_types = FALSE
)

relatedness_raw <- readr::read_csv(
  file.path(relatedness_dir, "ngsremix_relatedness_pairs.csv"),
  show_col_types = FALSE
)

subsampling_source_raw <- readxl::read_excel(
  file.path("data", "och_extractions_only.xlsx")
)

#### CHECK REQUIRED COLUMNS ####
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
missing_relatedness <- setdiff(relatedness_required, names(relatedness_raw))
missing_subsampling_source <- setdiff(
  subsampling_source_required,
  names(subsampling_source_raw)
)

if (length(missing_metadata) > 0) {
  stop(
    "Metadata file is missing required column(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}

if (length(missing_relatedness) > 0) {
  stop(
    "Relatedness file is missing required column(s): ",
    paste(missing_relatedness, collapse = ", ")
  )
}

if (length(missing_subsampling_source) > 0) {
  stop(
    "Subsampling source is missing required column(s): ",
    paste(missing_subsampling_source, collapse = ", ")
  )
}

#### BUILD CLEAN METADATA TABLE ####
metadata_key <- metadata_raw %>%
  transmute(
    sample = clean_text(sample),
    individual_id = clean_text(individual_id),
    individual_key = normalize_individual_key(individual_key),
    date_subsampling = clean_text(date_subsampling),
    subsampler = clean_text(subsampler),
    date_subsampling_date = as.Date(str_sub(date_subsampling, 1, 10)),
    individual_num = suppressWarnings(
      as.integer(str_extract(individual_key, "[0-9]+$"))
    ),
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    )
  ) %>%
  filter(!is.na(individual_key), individual_key != "") %>%
  distinct(individual_key, .keep_all = TRUE)

subsampling_order <- subsampling_source_raw %>%
  mutate(source_row = row_number()) %>%
  transmute(
    source_row,
    individual_key = normalize_individual_key(individual_id),
    date_subsampling_date = as.Date(
      str_sub(clean_text(date_subsampling), 1, 10)
    ),
    subsampler = clean_text(subsampler)
  ) %>%
  mutate(
    individual_num = suppressWarnings(
      as.integer(str_extract(individual_key, "[0-9]+$"))
    ),
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    )
  ) %>%
  filter(
    !is.na(individual_key),
    !is.na(date_subsampling_date),
    !is.na(subsampler),
    !is.na(population_code),
    !is.na(individual_num)
  ) %>%
  group_by(date_subsampling_date, subsampler, population_code) %>%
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

if (anyDuplicated(subsampling_order$individual_key) > 0) {
  stop("Subsampling source contains duplicate individual IDs.")
}

metadata_key <- metadata_key %>%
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
  )

#### BUILD UNDIRECTED PAIR LOOKUP ####
relatedness_pairs <- relatedness_raw %>%
  transmute(
    key1 = normalize_individual_key(individual_key1),
    key2 = normalize_individual_key(individual_key2),
    relatedness = as.numeric(relatedness)
  ) %>%
  filter(
    !is.na(key1),
    !is.na(key2),
    key1 != "",
    key2 != "",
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
  pair_ids <- paste(pmin(key_a, key_b), pmax(key_a, key_b), sep = "||")
  unname(relatedness_lookup[pair_ids])
}

#### GROUP SAMPLES BY SUBSAMPLING EVENT ####
subsampling_grouped <- metadata_key %>%
  filter(!is.na(subsampling_order)) %>%
  arrange(
    date_subsampling_date,
    subsampler,
    population_code,
    subsampling_order,
    individual_id,
    individual_key
  ) %>%
  group_by(date_subsampling_date, subsampler)

group_list <- group_split(subsampling_grouped)
group_keys <- group_keys(subsampling_grouped)

#### METRIC FUNCTIONS ####
metrics_from_pair_index <- function(ordered_keys, pair_index) {
  if (nrow(pair_index) == 0) {
    return(
      tibble(
        n_adjacent_pairs = 0L,
        n_adjacent_pairs_with_data = 0L,
        adjacent_relatedness_mean = NA_real_,
        adjacent_relatedness_median = NA_real_,
        adjacent_relatedness_max = NA_real_,
        prop_adjacent_relatedness_ge_0_125 = NA_real_,
        prop_adjacent_relatedness_ge_0_25 = NA_real_
      )
    )
  }
  
  adjacent_values <- get_pair_relatedness(
    ordered_keys[pair_index$source_index],
    ordered_keys[pair_index$neighbor_index]
  )
  
  values_with_data <- adjacent_values[!is.na(adjacent_values)]
  
  tibble(
    n_adjacent_pairs = nrow(pair_index),
    n_adjacent_pairs_with_data = length(values_with_data),
    adjacent_relatedness_mean = if (length(values_with_data) > 0) {
      mean(values_with_data)
    } else {
      NA_real_
    },
    adjacent_relatedness_median = if (length(values_with_data) > 0) {
      median(values_with_data)
    } else {
      NA_real_
    },
    adjacent_relatedness_max = if (length(values_with_data) > 0) {
      max(values_with_data)
    } else {
      NA_real_
    },
    prop_adjacent_relatedness_ge_0_125 = if (length(values_with_data) > 0) {
      mean(values_with_data >= relatedness_threshold_low)
    } else {
      NA_real_
    },
    prop_adjacent_relatedness_ge_0_25 = if (length(values_with_data) > 0) {
      mean(values_with_data >= relatedness_threshold_high)
    } else {
      NA_real_
    }
  )
}

summarise_permutation <- function(permuted_values, observed_value) {
  valid_permutations <- permuted_values[!is.na(permuted_values)]
  
  if (is.na(observed_value) || length(valid_permutations) == 0) {
    return(
      tibble(
        permutation_mean = NA_real_,
        permutation_sd = NA_real_,
        enrichment_p_value = NA_real_,
        two_sided_p_value = NA_real_
      )
    )
  }
  
  permutation_mean <- mean(valid_permutations)
  permutation_sd <- sd(valid_permutations)
  
  # Add one to numerator and denominator to avoid a zero Monte Carlo p-value.
  enrichment_p_value <- (
    sum(valid_permutations >= observed_value) + 1
  ) / (
    length(valid_permutations) + 1
  )
  
  two_sided_p_value <- (
    sum(
      abs(valid_permutations - permutation_mean) >=
        abs(observed_value - permutation_mean)
    ) + 1
  ) / (
    length(valid_permutations) + 1
  )
  
  tibble(
    permutation_mean,
    permutation_sd,
    enrichment_p_value,
    two_sided_p_value
  )
}

#### PERMUTATION TESTS ####
results <- map2(
  group_list,
  seq_along(group_list),
  function(group_df, index) {
    key_row <- group_keys[index, ]
    group_df <- group_df %>%
      arrange(population_code, subsampling_order)
    
    group_id <- paste(
      coalesce(as.character(key_row$date_subsampling_date), "NA"),
      coalesce(as.character(key_row$subsampler), "NA"),
      sep = "|"
    )
    
    observed_order <- group_df$individual_key
    physical_pair_index <- if (nrow(group_df) >= 2) {
      tibble(
        source_index = seq_len(nrow(group_df) - 1L),
        neighbor_index = seq.int(2L, nrow(group_df))
      ) %>%
        filter(
          group_df$population_code[source_index] ==
            group_df$population_code[neighbor_index],
          group_df$subsampling_order[neighbor_index] ==
            group_df$subsampling_order[source_index] + 1L
        )
    } else {
      tibble(
        source_index = integer(),
        neighbor_index = integer()
      )
    }
    observed_metrics <- metrics_from_pair_index(
      observed_order,
      physical_pair_index
    )
    
    observed_adjacent_pairs <- if (nrow(physical_pair_index) > 0) {
      tibble(
        pair_position = seq_len(nrow(physical_pair_index)),
        processing_position1 = group_df$subsampling_order[
          physical_pair_index$source_index
        ],
        processing_position2 = group_df$subsampling_order[
          physical_pair_index$neighbor_index
        ],
        source_row1 = group_df$source_row[
          physical_pair_index$source_index
        ],
        source_row2 = group_df$source_row[
          physical_pair_index$neighbor_index
        ],
        order_source = group_df$order_source[
          physical_pair_index$source_index
        ],
        order_verified =
          group_df$order_verified[physical_pair_index$source_index] &
          group_df$order_verified[physical_pair_index$neighbor_index],
        individual_key1 = observed_order[
          physical_pair_index$source_index
        ],
        individual_key2 = observed_order[
          physical_pair_index$neighbor_index
        ]
      ) %>%
        mutate(
          relatedness = get_pair_relatedness(
            individual_key1,
            individual_key2
          ),
          subsampling_group = group_id,
          date_subsampling_date = key_row$date_subsampling_date,
          subsampler = key_row$subsampler
        ) %>%
        select(
          subsampling_group,
          date_subsampling_date,
          subsampler,
          pair_position,
          processing_position1,
          processing_position2,
          source_row1,
          source_row2,
          order_source,
          order_verified,
          individual_key1,
          individual_key2,
          relatedness
        )
    } else {
      tibble(
        subsampling_group = character(),
        date_subsampling_date = as.Date(character()),
        subsampler = character(),
        pair_position = integer(),
        processing_position1 = integer(),
        processing_position2 = integer(),
        source_row1 = integer(),
        source_row2 = integer(),
        order_source = character(),
        order_verified = logical(),
        individual_key1 = character(),
        individual_key2 = character(),
        relatedness = numeric()
      )
    }
    
    observed_row <- observed_metrics %>%
      mutate(
        subsampling_group = group_id,
        date_subsampling_date = key_row$date_subsampling_date,
        subsampler = key_row$subsampler,
        n_group = nrow(group_df)
      ) %>%
      select(
        subsampling_group,
        date_subsampling_date,
        subsampler,
        n_group,
        everything()
      )
    
    permutation_metrics <- if (
      nrow(physical_pair_index) > 0 &&
      n_permutations > 0
    ) {
      map_dfr(
        seq_len(n_permutations),
        function(permutation_index) {
          permuted_order <- sample(observed_order, replace = FALSE)
          
          metrics_from_pair_index(
            permuted_order,
            physical_pair_index
          ) %>%
            mutate(permutation = permutation_index)
        }
      )
    } else {
      tibble(
        n_adjacent_pairs = NA_integer_,
        n_adjacent_pairs_with_data = NA_integer_,
        adjacent_relatedness_mean = NA_real_,
        adjacent_relatedness_median = NA_real_,
        adjacent_relatedness_max = NA_real_,
        prop_adjacent_relatedness_ge_0_125 = NA_real_,
        prop_adjacent_relatedness_ge_0_25 = NA_real_,
        permutation = NA_integer_
      )
    }
    
    permutation_metrics_group <- permutation_metrics %>%
      mutate(
        subsampling_group = group_id,
        date_subsampling_date = key_row$date_subsampling_date,
        subsampler = key_row$subsampler
      )
    
    metric_names <- c(
      "adjacent_relatedness_mean",
      "adjacent_relatedness_median",
      "adjacent_relatedness_max",
      "prop_adjacent_relatedness_ge_0_125",
      "prop_adjacent_relatedness_ge_0_25"
    )
    
    permutation_summary_row <- map_dfr(
      metric_names,
      function(metric_name) {
        observed_value <- observed_metrics[[metric_name]]
        permutation_values <- permutation_metrics[[metric_name]]
        
        summarise_permutation(
          permutation_values,
          observed_value
        ) %>%
          mutate(
            metric = metric_name,
            observed_value = observed_value,
            .before = 1
          )
      }
    ) %>%
      mutate(
        subsampling_group = group_id,
        date_subsampling_date = key_row$date_subsampling_date,
        subsampler = key_row$subsampler,
        n_group = nrow(group_df),
        .before = 1
      )
    
    list(
      metrics = observed_row,
      adjacent_pairs = observed_adjacent_pairs,
      permutation_summary = permutation_summary_row,
      permutation_distribution = permutation_metrics_group
    )
  }
)

#### AGGREGATE OUTPUTS ####
adjacency_metrics <- map_dfr(results, "metrics")
observed_adjacent_pairs <- map_dfr(results, "adjacent_pairs")
permutation_summary <- map_dfr(results, "permutation_summary")
permutation_distributions <- map_dfr(
  results,
  "permutation_distribution"
)

#### EXPORT OUTPUTS ####
write_csv(
  adjacency_metrics,
  file.path(
    output_dir,
    "tissue_subsampling_relatedness_adjacency_metrics.csv"
  )
)

write_csv(
  observed_adjacent_pairs,
  file.path(
    output_dir,
    "tissue_subsampling_observed_adjacent_pairs.csv"
  )
)

write_csv(
  permutation_summary,
  file.path(
    output_dir,
    "tissue_subsampling_relatedness_permutation_summary.csv"
  )
)

write_csv(
  permutation_distributions,
  file.path(
    output_dir,
    "tissue_subsampling_relatedness_permutation_distributions.csv"
  )
)

#### VISUALIZATION 1: OBSERVED VS PERMUTED MEAN ####
plot_data <- permutation_summary %>%
  filter(metric == "adjacent_relatedness_mean") %>%
  mutate(
    group_label = paste(
      coalesce(as.character(date_subsampling_date), "NA"),
      coalesce(as.character(subsampler), "NA"),
      sep = " | "
    )
  )

observed_vs_null_plot <- ggplot(
  plot_data,
  aes(
    x = permutation_mean,
    y = observed_value
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  geom_point(
    aes(size = n_group),
    alpha = 0.8
  ) +
  labs(
    title = "Observed vs Permuted Adjacent Relatedness",
    subtitle = paste0(
      "Groups above the dashed line have greater adjacent relatedness ",
      "than expected after randomizing sample order"
    ),
    x = "Mean adjacent relatedness under permutation",
    y = "Observed mean adjacent relatedness",
    size = "Group size"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(
    output_dir,
    "tissue_subsampling_observed_vs_permuted_relatedness.png"
  ),
  plot = observed_vs_null_plot,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 2: ADJACENT PAIR RELATEDNESS ####
adjacent_pair_plot <- observed_adjacent_pairs %>%
  mutate(
    group_label = paste(
      coalesce(as.character(date_subsampling_date), "NA"),
      coalesce(as.character(subsampler), "NA"),
      sep = " | "
    )
  ) %>%
  ggplot(
    aes(
      x = pair_position,
      y = relatedness,
      group = group_label
    )
  ) +
  geom_hline(
    yintercept = relatedness_threshold_low,
    linetype = "dotted"
  ) +
  geom_hline(
    yintercept = relatedness_threshold_high,
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.7) +
  facet_wrap(~group_label, scales = "free_x") +
  labs(
    title = "Relatedness of Adjacent Tissue-Subsampling Pairs",
    subtitle = paste0(
      "Dotted line = 0.125; dashed line = 0.25"
    ),
    x = "Adjacent pair position",
    y = "NGSremix relatedness"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 7)
  )

ggsave(
  filename = file.path(
    output_dir,
    "tissue_subsampling_adjacent_pair_relatedness.png"
  ),
  plot = adjacent_pair_plot,
  width = 12,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
cat("\nTODO-03 completed successfully.\n")
cat("Subsampling groups analyzed:", nrow(adjacency_metrics), "\n")
cat(
  "Groups with at least two adjacent pairs containing relatedness data:",
  sum(adjacency_metrics$n_adjacent_pairs_with_data >= 2, na.rm = TRUE),
  "\n"
)
cat("Outputs written to:", output_dir, "\n")
