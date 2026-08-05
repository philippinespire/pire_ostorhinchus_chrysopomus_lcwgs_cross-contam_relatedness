#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(purrr)
library(ggplot2)

set.seed(123)

output_dir <- file.path("output", "TODO-07")
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 10000
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25

cross_join <- function(x, y) merge(x, y, by = NULL)

# Canonical individual key used by relatedness_master_metadata.csv and
# ngsremix_relatedness_pairs.csv. Excel IDs include an extra leading "Och-".
normalize_individual_key <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_to_upper() %>%
    str_replace_all("[^A-Z0-9]", "") %>%
    str_remove("^OCH") %>%
    na_if("")
}

#### LOAD INPUTS ####
library_raw <- read_excel(
  "data/Och_SSLibrariesforCapture_metadata.xlsx"
)

relatedness_raw <- read_csv(
  file.path(relatedness_dir, "ngsremix_relatedness_pairs.csv"),
  show_col_types = FALSE
)

#### CHECK REQUIRED COLUMNS ####
metadata_required <- c(
  "Individual_ID",
  "Extraction_ID",
  "Library_id",
  "Dilution Plate",
  "Dilution Plate Row",
  "Dilution Plate Col"
)

relatedness_required <- c(
  "individual_key1", "individual_key2", "relatedness"
)

missing_metadata <- setdiff(metadata_required, names(library_raw))
missing_relatedness <- setdiff(relatedness_required, names(relatedness_raw))

if (length(missing_metadata) > 0) {
  stop(
    "Library metadata file is missing required column(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}

if (length(missing_relatedness) > 0) {
  stop(
    "Relatedness file is missing required column(s): ",
    paste(missing_relatedness, collapse = ", ")
  )
}

#### BUILD UNDIRECTED RELATEDNESS LOOKUP ####
relatedness_pairs <- relatedness_raw %>%
  transmute(
    key1 = normalize_individual_key(individual_key1),
    key2 = normalize_individual_key(individual_key2),
    relatedness = as.numeric(relatedness)
  ) %>%
  filter(
    !is.na(key1), !is.na(key2),
    key1 != "", key2 != "", key1 != key2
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

#### BUILD DILUTION-PLATE TABLE ####
dilution_key <- library_raw %>%
  transmute(
    individual_id = as.character(Individual_ID),
    extraction_id = as.character(Extraction_ID),
    library_id = as.character(Library_id),
    plateid = as.character(`Dilution Plate`),
    plate_row = str_to_upper(str_trim(as.character(`Dilution Plate Row`))),
    plate_col = str_trim(as.character(`Dilution Plate Col`)),
    individual_key = normalize_individual_key(Individual_ID)
  ) %>%
  mutate(
    plate_row_num = case_when(
      str_detect(plate_row, "^[A-Z]+$") ~ match(plate_row, LETTERS),
      str_detect(plate_row, "^[0-9]+$") ~ suppressWarnings(as.integer(plate_row)),
      TRUE ~ NA_integer_
    ),
    plate_col_num = suppressWarnings(as.integer(str_extract(plate_col, "[0-9]+"))),
    plate_key = plateid
  )

plate_wells_all <- dilution_key

relatedness_individual_keys <- unique(c(
  relatedness_pairs$pair_a,
  relatedness_pairs$pair_b
))

plate_individual_keys <- unique(
  dilution_key$individual_key[
    !is.na(dilution_key$individual_key) &
      !is.na(dilution_key$plateid) &
      dilution_key$plateid != ""
  ]
)

n_plate_keys_matched <- sum(
  plate_individual_keys %in% relatedness_individual_keys
)

message(
  "Dilution-plate IDs matched to relatedness data: ",
  n_plate_keys_matched,
  " of ",
  length(plate_individual_keys)
)

if (n_plate_keys_matched == 0) {
  stop(
    "No dilution-plate individual IDs match the relatedness IDs after normalization."
  )
}

#### DIAGNOSTICS ####
missing_plate_coords <- plate_wells_all %>%
  filter(
    is.na(plateid) | plateid == "" |
      is.na(plate_row_num) | is.na(plate_col_num)
  )

duplicate_wells <- plate_wells_all %>%
  filter(
    !is.na(plateid), plateid != "",
    !is.na(plate_row_num), !is.na(plate_col_num)
  ) %>%
  group_by(plate_key, plate_row_num, plate_col_num) %>%
  summarise(
    n_records = n(),
    library_ids = paste(unique(library_id), collapse = ";"),
    individual_keys = paste(unique(individual_key), collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(n_records > 1)

plate_wells <- plate_wells_all %>%
  filter(
    !is.na(plateid), plateid != "",
    !is.na(plate_row_num), !is.na(plate_col_num),
    !is.na(individual_key), individual_key != ""
  ) %>%
  arrange(plate_key, plate_row_num, plate_col_num, individual_key) %>%
  distinct(plate_key, plate_row_num, plate_col_num, .keep_all = TRUE)

if (nrow(plate_wells) == 0) {
  stop("No valid dilution-plate wells were found after parsing the library metadata.")
}

#### DEFINE ORTHOGONAL NEIGHBORS ####
neighbor_offsets <- tibble(
  d_row = c(-1L, 1L, 0L, 0L),
  d_col = c(0L, 0L, -1L, 1L)
)

plate_groups <- plate_wells %>%
  group_by(plate_key) %>%
  group_split()

plate_keys <- plate_wells %>%
  group_by(plate_key) %>%
  group_keys()

#### PERMUTATION HELPERS ####
summarise_permutation <- function(permuted_values, observed_value) {
  valid_permutations <- permuted_values[!is.na(permuted_values)]
  
  if (is.na(observed_value) || length(valid_permutations) == 0) {
    return(tibble(
      permutation_mean = NA_real_,
      permutation_sd = NA_real_,
      enrichment_p_value = NA_real_,
      two_sided_p_value = NA_real_
    ))
  }
  
  permutation_mean <- mean(valid_permutations)
  permutation_sd <- sd(valid_permutations)
  
  enrichment_p_value <-
    (sum(valid_permutations >= observed_value) + 1) /
    (length(valid_permutations) + 1)
  
  two_sided_p_value <-
    (sum(abs(valid_permutations - permutation_mean) >=
           abs(observed_value - permutation_mean)) + 1) /
    (length(valid_permutations) + 1)
  
  tibble(
    permutation_mean,
    permutation_sd,
    enrichment_p_value,
    two_sided_p_value
  )
}

compute_neighbor_metrics <- function(keys, neighbor_pairs_idx) {
  neighbor_pairs_idx <- as.data.frame(neighbor_pairs_idx)
  
  if (
    nrow(neighbor_pairs_idx) == 0 ||
    !all(c("source_index", "neighbor_index") %in% names(neighbor_pairs_idx))
  ) {
    return(tibble(
      n_neighbor_pairs = 0L,
      n_neighbor_pairs_with_data = 0L,
      neighbor_relatedness_mean = NA_real_,
      neighbor_relatedness_median = NA_real_,
      neighbor_relatedness_max = NA_real_,
      prop_neighbor_relatedness_ge_0_125 = NA_real_,
      prop_neighbor_relatedness_ge_0_25 = NA_real_
    ))
  }
  
  source_idx <- neighbor_pairs_idx[["source_index"]]
  adjacent_idx <- neighbor_pairs_idx[["neighbor_index"]]
  
  neighbor_relatedness <- get_pair_relatedness(
    keys[source_idx],
    keys[adjacent_idx]
  )
  
  valid_values <- neighbor_relatedness[!is.na(neighbor_relatedness)]
  
  tibble(
    n_neighbor_pairs = nrow(neighbor_pairs_idx),
    n_neighbor_pairs_with_data = length(valid_values),
    neighbor_relatedness_mean = if (length(valid_values) > 0) mean(valid_values) else NA_real_,
    neighbor_relatedness_median = if (length(valid_values) > 0) median(valid_values) else NA_real_,
    neighbor_relatedness_max = if (length(valid_values) > 0) max(valid_values) else NA_real_,
    prop_neighbor_relatedness_ge_0_125 = if (length(valid_values) > 0) {
      mean(valid_values >= relatedness_threshold_low)
    } else NA_real_,
    prop_neighbor_relatedness_ge_0_25 = if (length(valid_values) > 0) {
      mean(valid_values >= relatedness_threshold_high)
    } else NA_real_
  )
}

#### PLATE ANALYSIS ####
compute_plate_metrics <- function(plate_df, plate_key_value) {
  wells <- plate_df %>%
    arrange(plate_row_num, plate_col_num) %>%
    mutate(well_index = row_number())
  
  well_positions <- wells %>%
    select(well_index, plate_row_num, plate_col_num)
  
  neighbor_pairs_idx <- cross_join(well_positions, neighbor_offsets) %>%
    mutate(
      neighbor_row = plate_row_num + d_row,
      neighbor_col = plate_col_num + d_col
    ) %>%
    inner_join(
      well_positions,
      by = c(
        "neighbor_row" = "plate_row_num",
        "neighbor_col" = "plate_col_num"
      ),
      suffix = c("_source", "_neighbor")
    ) %>%
    transmute(
      source_index = well_index_source,
      neighbor_index = well_index_neighbor
    ) %>%
    mutate(
      pair_low = pmin(source_index, neighbor_index),
      pair_high = pmax(source_index, neighbor_index)
    ) %>%
    distinct(pair_low, pair_high) %>%
    transmute(
      source_index = pair_low,
      neighbor_index = pair_high
    )
  
  observed_metrics <- compute_neighbor_metrics(
    wells$individual_key,
    neighbor_pairs_idx
  )
  
  observed_neighbor_pairs <- if (nrow(neighbor_pairs_idx) > 0) {
    tibble(
      source_index = neighbor_pairs_idx[["source_index"]],
      neighbor_index = neighbor_pairs_idx[["neighbor_index"]],
      individual_key1 = wells$individual_key[neighbor_pairs_idx[["source_index"]]],
      individual_key2 = wells$individual_key[neighbor_pairs_idx[["neighbor_index"]]],
      row1 = wells$plate_row_num[neighbor_pairs_idx[["source_index"]]],
      col1 = wells$plate_col_num[neighbor_pairs_idx[["source_index"]]],
      row2 = wells$plate_row_num[neighbor_pairs_idx[["neighbor_index"]]],
      col2 = wells$plate_col_num[neighbor_pairs_idx[["neighbor_index"]]]
    ) %>%
      mutate(
        relatedness = get_pair_relatedness(individual_key1, individual_key2),
        plate_key = plate_key_value,
        plateid = wells$plateid[1]
      ) %>%
      select(
        plate_key, plateid,
        source_index, neighbor_index,
        individual_key1, individual_key2,
        row1, col1, row2, col2, relatedness
      )
  } else {
    tibble(
      plate_key = character(), plateid = character(),
      source_index = integer(), neighbor_index = integer(),
      individual_key1 = character(), individual_key2 = character(),
      row1 = integer(), col1 = integer(), row2 = integer(), col2 = integer(),
      relatedness = numeric()
    )
  }
  
  permutation_metrics <- if (
    nrow(wells) >= 2 && nrow(neighbor_pairs_idx) > 0 && n_permutations > 0
  ) {
    map_dfr(seq_len(n_permutations), function(permutation_index) {
      permuted_keys <- sample(wells$individual_key, replace = FALSE)
      compute_neighbor_metrics(permuted_keys, neighbor_pairs_idx) %>%
        mutate(permutation = permutation_index)
    })
  } else {
    tibble(
      n_neighbor_pairs = NA_integer_,
      n_neighbor_pairs_with_data = NA_integer_,
      neighbor_relatedness_mean = NA_real_,
      neighbor_relatedness_median = NA_real_,
      neighbor_relatedness_max = NA_real_,
      prop_neighbor_relatedness_ge_0_125 = NA_real_,
      prop_neighbor_relatedness_ge_0_25 = NA_real_,
      permutation = NA_integer_
    )
  }
  
  metrics_row <- observed_metrics %>%
    mutate(
      plate_key = plate_key_value,
      plateid = wells$plateid[1],
      n_wells = nrow(wells),
      n_unique_individuals = n_distinct(wells$individual_key),
      .before = 1
    )
  
  metric_names <- c(
    "neighbor_relatedness_mean",
    "neighbor_relatedness_median",
    "neighbor_relatedness_max",
    "prop_neighbor_relatedness_ge_0_125",
    "prop_neighbor_relatedness_ge_0_25"
  )
  
  permutation_summary <- map_dfr(metric_names, function(metric_name) {
    observed_value <- observed_metrics[[metric_name]]
    permutation_values <- permutation_metrics[[metric_name]]
    
    summarise_permutation(permutation_values, observed_value) %>%
      mutate(
        metric = metric_name,
        observed_value = observed_value,
        .before = 1
      )
  }) %>%
    mutate(
      plate_key = plate_key_value,
      plateid = wells$plateid[1],
      n_wells = nrow(wells),
      .before = 1
    )
  
  permutation_distribution <- permutation_metrics %>%
    mutate(
      plate_key = plate_key_value,
      plateid = wells$plateid[1]
    )
  
  list(
    metrics = metrics_row,
    neighbor_pairs = observed_neighbor_pairs,
    permutation_summary = permutation_summary,
    permutation_distribution = permutation_distribution
  )
}

plate_results <- map2(
  plate_groups,
  plate_keys$plate_key,
  compute_plate_metrics
)

plate_metrics <- map_dfr(plate_results, "metrics")
observed_neighbor_pairs <- map_dfr(plate_results, "neighbor_pairs")
plate_permutation_summary <- map_dfr(plate_results, "permutation_summary")
plate_permutation_distributions <- map_dfr(
  plate_results,
  "permutation_distribution"
)

#### DIAGNOSTIC OUTPUTS ####
plate_diagnostics <- bind_rows(
  tibble(
    diagnostic = "missing_or_unparsed_dilution_plate_coordinates",
    count = nrow(missing_plate_coords),
    examples = paste(
      head(unique(paste(missing_plate_coords$library_id,
                        missing_plate_coords$plateid,
                        missing_plate_coords$plate_row,
                        missing_plate_coords$plate_col,
                        sep = ":")), 10),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic = "duplicate_dilution_plate_wells",
    count = nrow(duplicate_wells),
    examples = paste(
      head(unique(duplicate_wells$plate_key), 10),
      collapse = ";"
    )
  )
)

plate_counts <- plate_wells %>%
  group_by(plate_key, plateid) %>%
  summarise(
    n_wells = n(),
    n_unique_individuals = n_distinct(individual_key),
    .groups = "drop"
  )

#### EXPORT OUTPUTS ####
write_csv(
  plate_metrics,
  file.path(output_dir, "dilution_plate_relatedness_adjacency_metrics.csv")
)
write_csv(
  observed_neighbor_pairs,
  file.path(output_dir, "dilution_plate_observed_neighbor_pairs.csv")
)
write_csv(
  plate_permutation_summary,
  file.path(output_dir, "dilution_plate_relatedness_permutation_summary.csv")
)
write_csv(
  plate_permutation_distributions,
  file.path(output_dir, "dilution_plate_relatedness_permutation_distributions.csv")
)
write_csv(
  plate_diagnostics,
  file.path(output_dir, "dilution_plate_diagnostics.csv")
)
write_csv(
  plate_counts,
  file.path(output_dir, "dilution_plate_counts.csv")
)

#### VISUALIZATION 1: OBSERVED VS PERMUTED ####
observed_vs_null_plot <- plate_permutation_summary %>%
  filter(metric == "neighbor_relatedness_mean") %>%
  ggplot(aes(x = permutation_mean, y = observed_value)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(aes(size = n_wells), alpha = 0.8) +
  labs(
    title = "Observed vs Permuted Library-Plate Relatedness",
    subtitle = paste0(
      "Points above the dashed line indicate greater neighboring-well ",
      "relatedness than expected after shuffling individuals within plates"
    ),
    x = "Permuted mean neighboring relatedness",
    y = "Observed mean neighboring relatedness",
    size = "Wells"
  ) +
  theme_minimal()

ggsave(
  file.path(output_dir, "dilution_plate_observed_vs_permuted_relatedness.png"),
  observed_vs_null_plot,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 2: NEIGHBOR-PAIR RELATEDNESS ####
neighbor_pair_plot <- observed_neighbor_pairs %>%
  mutate(
    neighbor_pair = paste0(
      LETTERS[row1], col1, "-", LETTERS[row2], col2
    )
  ) %>%
  ggplot(aes(x = neighbor_pair, y = relatedness)) +
  geom_hline(yintercept = relatedness_threshold_low, linetype = "dotted") +
  geom_hline(yintercept = relatedness_threshold_high, linetype = "dashed") +
  geom_point(alpha = 0.7) +
  facet_wrap(~plate_key, scales = "free_x") +
  labs(
    title = "Relatedness of Neighboring Library-Plate Wells",
    subtitle = "Orthogonal neighbors only; dotted = 0.125, dashed = 0.25",
    x = "Neighboring well pair",
    y = "NGSremix relatedness"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 6
    ),
    strip.text = element_text(size = 7),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(output_dir, "dilution_plate_neighbor_pair_relatedness.png"),
  neighbor_pair_plot,
  width = 14,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 3: MAXIMUM NEIGHBOR RELATEDNESS PER WELL ####
well_neighbor_summary <- bind_rows(
  observed_neighbor_pairs %>%
    transmute(
      plate_key,
      individual_key = individual_key1,
      plate_row_num = row1,
      plate_col_num = col1,
      relatedness
    ),
  observed_neighbor_pairs %>%
    transmute(
      plate_key,
      individual_key = individual_key2,
      plate_row_num = row2,
      plate_col_num = col2,
      relatedness
    )
) %>%
  group_by(plate_key, individual_key, plate_row_num, plate_col_num) %>%
  summarise(
    max_neighbor_relatedness = if (all(is.na(relatedness))) {
      NA_real_
    } else {
      max(relatedness, na.rm = TRUE)
    },
    .groups = "drop"
  )

plate_row_levels <- sort(unique(plate_wells$plate_row_num))
plate_row_labels <- map_chr(plate_row_levels, function(row_value) {
  if (!is.na(row_value) && row_value >= 1 && row_value <= length(LETTERS)) {
    LETTERS[row_value]
  } else {
    as.character(row_value)
  }
})
plate_col_levels <- sort(unique(plate_wells$plate_col_num))

max_neighbor_heatmap <- well_neighbor_summary %>%
  ggplot(aes(
    x = plate_col_num,
    y = plate_row_num,
    fill = max_neighbor_relatedness
  )) +
  geom_tile(color = "white", linewidth = 0.15) +
  facet_wrap(~plate_key) +
  coord_equal() +
  scale_x_continuous(breaks = plate_col_levels) +
  scale_y_reverse(
    breaks = plate_row_levels,
    labels = plate_row_labels
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    na.value = "grey90"
  ) +
  labs(
    title = "Maximum Neighbor Relatedness by Library Well",
    subtitle = paste0(
      "Each tile shows the highest relatedness between that well and ",
      "any orthogonally adjacent occupied well"
    ),
    x = "Plate column",
    y = "Plate row",
    fill = "Maximum\nrelatedness"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 8),
    axis.text = element_text(size = 7)
  )

ggsave(
  file.path(output_dir, "dilution_plate_max_neighbor_relatedness_heatmap.png"),
  max_neighbor_heatmap,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
cat("\nTODO-07 completed successfully.\n")
cat("Dilution plates analyzed:", nrow(plate_metrics), "\n")
cat("Observed neighboring-well pairs:", nrow(observed_neighbor_pairs), "\n")
cat(
  "Plates with at least one neighboring pair containing relatedness data:",
  sum(plate_metrics$n_neighbor_pairs_with_data > 0, na.rm = TRUE),
  "\n"
)
cat("Outputs written to:", output_dir, "\n")
