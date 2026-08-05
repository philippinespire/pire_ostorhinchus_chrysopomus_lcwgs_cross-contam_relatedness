#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(ggplot2)

set.seed(123)

output_dir <- file.path("output", "TODO-04")
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 10000
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25

#### LOAD INPUTS ####
metadata_raw <- readr::read_csv(
  file.path(relatedness_dir, "relatedness_master_metadata.csv"),
  show_col_types = FALSE
)

relatedness_raw <- readr::read_csv(
  file.path(relatedness_dir, "ngsremix_relatedness_pairs.csv"),
  show_col_types = FALSE
)

#### CHECK REQUIRED COLUMNS ####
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
missing_relatedness <- setdiff(relatedness_required, names(relatedness_raw))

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

#### BUILD CLEAN METADATA TABLE ####
metadata_key <- metadata_raw %>%
  transmute(
    sample,
    individual_id,
    individual_key = as.character(individual_key),
    date_extracting,
    tube_stuffer,
    date_extracting_date = as.Date(str_sub(date_extracting, 1, 10)),
    individual_num = suppressWarnings(
      as.integer(str_extract(individual_id, "\\d+"))
    )
  ) %>%
  filter(!is.na(individual_key), individual_key != "") %>%
  distinct(individual_key, .keep_all = TRUE)

#### BUILD UNDIRECTED PAIR LOOKUP ####
relatedness_pairs <- relatedness_raw %>%
  transmute(
    key1 = as.character(individual_key1),
    key2 = as.character(individual_key2),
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
  pair_ids <- paste(
    pmin(key_a, key_b),
    pmax(key_a, key_b),
    sep = "||"
  )
  unname(relatedness_lookup[pair_ids])
}

#### GROUP SAMPLES BY EXTRACTION EVENT ####
extraction_grouped <- metadata_key %>%
  arrange(
    date_extracting_date,
    tube_stuffer,
    individual_num,
    individual_id,
    individual_key
  ) %>%
  group_by(date_extracting_date, tube_stuffer)

group_list <- group_split(extraction_grouped)
group_keys <- group_keys(extraction_grouped)

#### METRIC FUNCTIONS ####
metrics_from_order <- function(ordered_keys) {
  n_individuals <- length(ordered_keys)
  
  if (n_individuals < 2) {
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
    head(ordered_keys, -1),
    tail(ordered_keys, -1)
  )
  
  values_with_data <- adjacent_values[!is.na(adjacent_values)]
  
  tibble(
    n_adjacent_pairs = length(adjacent_values),
    n_adjacent_pairs_with_data = length(values_with_data),
    adjacent_relatedness_mean = if (length(values_with_data) > 0) mean(values_with_data) else NA_real_,
    adjacent_relatedness_median = if (length(values_with_data) > 0) median(values_with_data) else NA_real_,
    adjacent_relatedness_max = if (length(values_with_data) > 0) max(values_with_data) else NA_real_,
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
    
    group_id <- paste(
      coalesce(as.character(key_row$date_extracting_date), "NA"),
      coalesce(as.character(key_row$tube_stuffer), "NA"),
      sep = "|"
    )
    
    observed_order <- group_df$individual_key
    observed_metrics <- metrics_from_order(observed_order)
    
    observed_adjacent_pairs <- if (length(observed_order) >= 2) {
      tibble(
        pair_position = seq_len(length(observed_order) - 1),
        individual_key1 = head(observed_order, -1),
        individual_key2 = tail(observed_order, -1)
      ) %>%
        mutate(
          relatedness = get_pair_relatedness(individual_key1, individual_key2),
          extraction_group = group_id,
          date_extracting_date = key_row$date_extracting_date,
          tube_stuffer = key_row$tube_stuffer
        ) %>%
        select(
          extraction_group,
          date_extracting_date,
          tube_stuffer,
          pair_position,
          individual_key1,
          individual_key2,
          relatedness
        )
    } else {
      tibble(
        extraction_group = character(),
        date_extracting_date = as.Date(character()),
        tube_stuffer = character(),
        pair_position = integer(),
        individual_key1 = character(),
        individual_key2 = character(),
        relatedness = numeric()
      )
    }
    
    observed_row <- observed_metrics %>%
      mutate(
        extraction_group = group_id,
        date_extracting_date = key_row$date_extracting_date,
        tube_stuffer = key_row$tube_stuffer,
        n_group = nrow(group_df)
      ) %>%
      select(
        extraction_group,
        date_extracting_date,
        tube_stuffer,
        n_group,
        everything()
      )
    
    permutation_metrics <- if (
      length(observed_order) >= 2 &&
      n_permutations > 0
    ) {
      map_dfr(
        seq_len(n_permutations),
        function(permutation_index) {
          permuted_order <- sample(observed_order, replace = FALSE)
          
          metrics_from_order(permuted_order) %>%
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
        extraction_group = group_id,
        date_extracting_date = key_row$date_extracting_date,
        tube_stuffer = key_row$tube_stuffer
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
        extraction_group = group_id,
        date_extracting_date = key_row$date_extracting_date,
        tube_stuffer = key_row$tube_stuffer,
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
extraction_adjacency_metrics <- map_dfr(results, "metrics")
observed_adjacent_pairs <- map_dfr(results, "adjacent_pairs")
extraction_permutation_summary <- map_dfr(results, "permutation_summary")
extraction_permutation_distributions <- map_dfr(results, "permutation_distribution")

#### EXPORT OUTPUTS ####
write_csv(
  extraction_adjacency_metrics,
  file.path(output_dir, "extraction_order_relatedness_adjacency_metrics.csv")
)

write_csv(
  observed_adjacent_pairs,
  file.path(output_dir, "extraction_order_observed_adjacent_pairs.csv")
)

write_csv(
  extraction_permutation_summary,
  file.path(output_dir, "extraction_order_relatedness_permutation_summary.csv")
)

write_csv(
  extraction_permutation_distributions,
  file.path(output_dir, "extraction_order_relatedness_permutation_distributions.csv")
)

#### VISUALIZATION 1: OBSERVED VS PERMUTED MEAN ####
plot_data <- extraction_permutation_summary %>%
  filter(metric == "adjacent_relatedness_mean")

observed_vs_null_plot <- ggplot(
  plot_data,
  aes(x = permutation_mean, y = observed_value)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(aes(size = n_group), alpha = 0.8) +
  labs(
    title = "Observed vs Permuted Extraction-Order Relatedness",
    subtitle = paste0(
      "Groups above the dashed line have greater adjacent relatedness ",
      "than expected after randomizing extraction order"
    ),
    x = "Mean adjacent relatedness under permutation",
    y = "Observed mean adjacent relatedness",
    size = "Group size"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(output_dir, "extraction_order_observed_vs_permuted_relatedness.png"),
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
      coalesce(as.character(date_extracting_date), "NA"),
      coalesce(as.character(tube_stuffer), "NA"),
      sep = " | "
    )
  ) %>%
  ggplot(aes(x = pair_position, y = relatedness, group = group_label)) +
  geom_hline(yintercept = relatedness_threshold_low, linetype = "dotted") +
  geom_hline(yintercept = relatedness_threshold_high, linetype = "dashed") +
  geom_point(alpha = 0.7) +
  facet_wrap(~group_label, scales = "free_x") +
  labs(
    title = "Relatedness of Adjacent Extraction-Order Pairs",
    subtitle = "Dotted line = 0.125; dashed line = 0.25",
    x = "Adjacent pair position",
    y = "NGSremix relatedness"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 7)
  )

ggsave(
  filename = file.path(output_dir, "extraction_order_adjacent_pair_relatedness.png"),
  plot = adjacent_pair_plot,
  width = 12,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
cat("\nTODO-04 completed successfully.\n")
cat("Extraction groups analyzed:", nrow(extraction_adjacency_metrics), "\n")
cat(
  "Groups with at least two adjacent pairs containing relatedness data:",
  sum(extraction_adjacency_metrics$n_adjacent_pairs_with_data >= 2, na.rm = TRUE),
  "\n"
)
cat("Outputs written to:", output_dir, "\n")
