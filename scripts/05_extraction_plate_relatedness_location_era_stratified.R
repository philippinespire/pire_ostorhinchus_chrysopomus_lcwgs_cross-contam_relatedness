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

output_dir <- file.path(
  "output",
  "TODO-05-location-era-stratified"
)
relatedness_dir <- file.path("output", "relatedness")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

n_permutations <- 10000
p_value_threshold <- 0.05
relatedness_threshold_low <- 0.125
relatedness_threshold_high <- 0.25

cross_join <- function(x, y) merge(x, y, by = NULL)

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
metadata_raw <- read_csv(
  file.path(
    relatedness_dir,
    "relatedness_master_metadata.csv"
  ),
  show_col_types = FALSE
)

relatedness_raw <- read_csv(
  file.path(
    relatedness_dir,
    "ngsremix_relatedness_pairs.csv"
  ),
  show_col_types = FALSE
)

#### MAP CURRENT EXTRACTION-PLATE COLUMNS ####
metadata_raw <- metadata_raw %>%
  mutate(
    well_extraction_clean = str_to_upper(
      clean_text(well_extraction)
    ),

    elution1_plateid = clean_text(plateid),
    elution1_plate_row = str_extract(
      well_extraction_clean,
      "^[A-Z]+"
    ),
    elution1_plate_column = suppressWarnings(
      as.integer(
        str_extract(
          well_extraction_clean,
          "[0-9]+"
        )
      )
    ),

    # The current metadata contains one extraction-plate
    # coordinate per individual. Keep unused elution fields empty.
    elution2_plateid = NA_character_,
    elution2_plate_row = NA_character_,
    elution2_plate_column = NA_integer_,

    elution3_plateid = NA_character_,
    elution3_plate_row = NA_character_,
    elution3_plate_column = NA_integer_,

    elution4_plateid = NA_character_,
    elution4_plate_row = NA_character_,
    elution4_plate_column = NA_integer_
  )

if (!"era" %in% names(metadata_raw)) {
  metadata_raw$era <- NA_character_
}

if (!"location" %in% names(metadata_raw)) {
  metadata_raw$location <- NA_character_
}

#### CHECK REQUIRED COLUMNS ####
metadata_required <- c(
  "sample",
  "individual_key",
  "individual_id",
  "extraction_id",
  "elution1_plateid",
  "elution1_plate_column",
  "elution1_plate_row",
  "elution2_plateid",
  "elution2_plate_column",
  "elution2_plate_row",
  "elution3_plateid",
  "elution3_plate_column",
  "elution3_plate_row",
  "elution4_plateid",
  "elution4_plate_column",
  "elution4_plate_row"
)

relatedness_required <- c(
  "individual_key1",
  "individual_key2",
  "relatedness"
)

missing_metadata <- setdiff(
  metadata_required,
  names(metadata_raw)
)

missing_relatedness <- setdiff(
  relatedness_required,
  names(relatedness_raw)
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

#### BUILD EXTRACTION-PLATE TABLE ####
make_elution_table <- function(df, elution_number) {
  plateid_column <- paste0(
    "elution",
    elution_number,
    "_plateid"
  )
  plate_col_column <- paste0(
    "elution",
    elution_number,
    "_plate_column"
  )
  plate_row_column <- paste0(
    "elution",
    elution_number,
    "_plate_row"
  )

  df %>%
    transmute(
      sample,
      individual_id,
      extraction_id,
      individual_key =
        normalize_individual_key(individual_key),
      era_metadata = clean_text(era),
      location_metadata = clean_text(location),
      elution = as.integer(elution_number),
      plateid = .data[[plateid_column]],
      plate_col = .data[[plate_col_column]],
      plate_row = .data[[plate_row_column]]
    )
}

elutions_long <- map_dfr(
  1:4,
  ~ make_elution_table(metadata_raw, .x)
) %>%
  mutate(
    plateid = clean_text(plateid),
    plate_row = clean_text(plate_row),
    plate_col = clean_text(plate_col),
    plate_row_num = case_when(
      str_detect(plate_row, "^[A-Za-z]+$") ~
        match(str_to_upper(plate_row), LETTERS),
      str_detect(plate_row, "^[0-9]+$") ~
        suppressWarnings(as.integer(plate_row)),
      TRUE ~ NA_integer_
    ),
    plate_col_num = suppressWarnings(
      as.integer(plate_col)
    ),
    plate_key = paste(
      plateid,
      elution,
      sep = "|"
    ),
    population_code = str_extract(
      individual_key,
      "^[AC][A-Z]+(?=[0-9])"
    ),
    era_derived = case_when(
      str_starts(population_code, "A") ~
        "historical",
      str_starts(population_code, "C") ~
        "contemporary",
      TRUE ~ NA_character_
    ),
    location_derived = str_remove(
      population_code,
      "^[AC]"
    ),
    era = coalesce(
      era_derived,
      str_to_lower(era_metadata)
    ),
    location = coalesce(
      location_derived,
      str_to_upper(location_metadata)
    ),
    location_era = if_else(
      is.na(era) | is.na(location),
      NA_character_,
      paste(era, location, sep = "|")
    )
  )

#### DIAGNOSTICS ####
missing_plate_coords <- elutions_long %>%
  filter(
    is.na(plateid) |
      is.na(plate_row_num) |
      is.na(plate_col_num)
  )

duplicate_wells <- elutions_long %>%
  filter(
    !is.na(plateid),
    !is.na(plate_row_num),
    !is.na(plate_col_num)
  ) %>%
  group_by(
    plate_key,
    plate_row_num,
    plate_col_num
  ) %>%
  summarise(
    n_records = n(),
    extraction_ids = paste(
      unique(extraction_id),
      collapse = ";"
    ),
    individual_keys = paste(
      unique(individual_key),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  filter(n_records > 1)

plate_wells <- elutions_long %>%
  filter(
    !is.na(plateid),
    !is.na(plate_row_num),
    !is.na(plate_col_num),
    !is.na(individual_key),
    !is.na(era),
    !is.na(location)
  ) %>%
  mutate(
    plate_row_num = as.integer(plate_row_num),
    plate_col_num = as.integer(plate_col_num)
  ) %>%
  arrange(
    plate_key,
    plate_row_num,
    plate_col_num,
    individual_key
  ) %>%
  distinct(
    plate_key,
    plate_row_num,
    plate_col_num,
    .keep_all = TRUE
  )

if (nrow(plate_wells) == 0) {
  stop(
    "No extraction-plate wells remained after ",
    "coordinate, ID, era, and location filtering."
  )
}

relatedness_individual_keys <- unique(
  c(
    relatedness_pairs$pair_a,
    relatedness_pairs$pair_b
  )
)

n_plate_ids_matched <- sum(
  unique(plate_wells$individual_key) %in%
    relatedness_individual_keys
)

message(
  "Extraction-plate IDs matched to relatedness data: ",
  n_plate_ids_matched,
  " of ",
  n_distinct(plate_wells$individual_key)
)

if (n_plate_ids_matched == 0) {
  stop(
    "No extraction-plate individual IDs matched ",
    "the relatedness data."
  )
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
summarise_permutation <- function(
  permuted_values,
  observed_value
) {
  valid_permutations <-
    permuted_values[!is.na(permuted_values)]

  if (
    is.na(observed_value) ||
    length(valid_permutations) == 0
  ) {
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

  enrichment_p_value <-
    (sum(valid_permutations >= observed_value) + 1) /
    (length(valid_permutations) + 1)

  two_sided_p_value <-
    (
      sum(
        abs(valid_permutations - permutation_mean) >=
          abs(observed_value - permutation_mean)
      ) + 1
    ) /
    (length(valid_permutations) + 1)

  tibble(
    permutation_mean,
    permutation_sd,
    enrichment_p_value,
    two_sided_p_value
  )
}

compute_neighbor_metrics <- function(
  keys,
  neighbor_index
) {
  neighbor_relatedness <- get_pair_relatedness(
    keys[neighbor_index$source_index],
    keys[neighbor_index$neighbor_index]
  )

  valid_values <-
    neighbor_relatedness[!is.na(neighbor_relatedness)]

  tibble(
    n_neighbor_pairs = nrow(neighbor_index),
    n_neighbor_pairs_with_data =
      length(valid_values),
    neighbor_relatedness_mean =
      if (length(valid_values) > 0) {
        mean(valid_values)
      } else {
        NA_real_
      },
    neighbor_relatedness_median =
      if (length(valid_values) > 0) {
        median(valid_values)
      } else {
        NA_real_
      },
    neighbor_relatedness_max =
      if (length(valid_values) > 0) {
        max(valid_values)
      } else {
        NA_real_
      },
    prop_neighbor_relatedness_ge_0_125 =
      if (length(valid_values) > 0) {
        mean(
          valid_values >=
            relatedness_threshold_low
        )
      } else {
        NA_real_
      },
    prop_neighbor_relatedness_ge_0_25 =
      if (length(valid_values) > 0) {
        mean(
          valid_values >=
            relatedness_threshold_high
        )
      } else {
        NA_real_
      }
  )
}

#### PLATE ANALYSIS ####
compute_plate_metrics <- function(
  plate_df,
  plate_key_value
) {
  wells <- plate_df %>%
    arrange(
      plate_row_num,
      plate_col_num
    ) %>%
    mutate(well_index = row_number())

  well_positions <- wells %>%
    select(
      well_index,
      plate_row_num,
      plate_col_num
    )

  all_neighbor_index <- cross_join(
    well_positions,
    neighbor_offsets
  ) %>%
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
      pair_low = pmin(
        source_index,
        neighbor_index
      ),
      pair_high = pmax(
        source_index,
        neighbor_index
      )
    ) %>%
    distinct(pair_low, pair_high) %>%
    transmute(
      source_index = pair_low,
      neighbor_index = pair_high
    )

  strata <- wells %>%
    distinct(
      era,
      location,
      location_era
    ) %>%
    arrange(era, location)

  neighbor_indexes <- map(
    seq_len(nrow(strata)),
    function(stratum_index) {
      current_stratum <-
        strata$location_era[[stratum_index]]
      
      all_neighbor_index %>%
        filter(
          wells$location_era[source_index] ==
            current_stratum,
          wells$location_era[neighbor_index] ==
            current_stratum
        ) %>%
        as_tibble()
    }
  )

  metrics_row <- map2_dfr(
    neighbor_indexes,
    seq_len(nrow(strata)),
    function(
      neighbor_index,
      stratum_index
    ) {
      stratum <- strata[stratum_index, ]

      compute_neighbor_metrics(
        wells$individual_key,
        neighbor_index
      ) %>%
        mutate(
          plate_key = plate_key_value,
          plateid = wells$plateid[1],
          elution = wells$elution[1],
          era = stratum$era,
          location = stratum$location,
          location_era =
            stratum$location_era,
          n_wells = nrow(wells),
          n_stratum_wells = sum(
            wells$location_era ==
              stratum$location_era
          ),
          .before = 1
        )
    }
  )

  observed_neighbor_pairs <- map2_dfr(
    neighbor_indexes,
    seq_len(nrow(strata)),
    function(
    neighbor_index,
    stratum_index
    ) {
      if (nrow(neighbor_index) == 0) {
        return(tibble())
      }
      
      stratum <- strata[stratum_index, ]
      
      # Save these vectors before tibble() creates
      # an output column named neighbor_index.
      source_idx <- neighbor_index$source_index
      neighbor_idx <- neighbor_index$neighbor_index
      
      tibble(
        plate_key = plate_key_value,
        plateid = wells$plateid[1],
        elution = wells$elution[1],
        era = stratum$era,
        location = stratum$location,
        location_era = stratum$location_era,
        source_index = source_idx,
        neighbor_index = neighbor_idx,
        individual_key1 =
          wells$individual_key[source_idx],
        individual_key2 =
          wells$individual_key[neighbor_idx],
        row1 =
          wells$plate_row_num[source_idx],
        col1 =
          wells$plate_col_num[source_idx],
        row2 =
          wells$plate_row_num[neighbor_idx],
        col2 =
          wells$plate_col_num[neighbor_idx]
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
    nrow(wells) >= 2 &&
    n_permutations > 0
  ) {
    map_dfr(
      seq_len(n_permutations),
      function(permutation_index) {
        permuted_keys <- wells$individual_key

        for (
          stratum_value in
          unique(wells$location_era)
        ) {
          stratum_positions <- which(
            wells$location_era ==
              stratum_value
          )

          permuted_keys[stratum_positions] <-
            sample(
              permuted_keys[stratum_positions],
              replace = FALSE
            )
        }

        map2_dfr(
          neighbor_indexes,
          seq_len(nrow(strata)),
          function(
            neighbor_index,
            stratum_index
          ) {
            stratum <-
              strata[stratum_index, ]

            compute_neighbor_metrics(
              permuted_keys,
              neighbor_index
            ) %>%
              mutate(
                plate_key =
                  plate_key_value,
                plateid =
                  wells$plateid[1],
                elution =
                  wells$elution[1],
                era = stratum$era,
                location =
                  stratum$location,
                location_era =
                  stratum$location_era,
                permutation =
                  permutation_index,
                .before = 1
              )
          }
        )
      }
    )
  } else {
    tibble(
      plate_key = character(),
      plateid = character(),
      elution = integer(),
      era = character(),
      location = character(),
      location_era = character(),
      permutation = integer(),
      n_neighbor_pairs = integer(),
      n_neighbor_pairs_with_data =
        integer(),
      neighbor_relatedness_mean =
        numeric(),
      neighbor_relatedness_median =
        numeric(),
      neighbor_relatedness_max =
        numeric(),
      prop_neighbor_relatedness_ge_0_125 =
        numeric(),
      prop_neighbor_relatedness_ge_0_25 =
        numeric()
    )
  }

  metric_names <- c(
    "neighbor_relatedness_mean",
    "neighbor_relatedness_median",
    "neighbor_relatedness_max",
    "prop_neighbor_relatedness_ge_0_125",
    "prop_neighbor_relatedness_ge_0_25"
  )

  permutation_summary <- pmap_dfr(
    metrics_row,
    function(...) {
      observed_row <- tibble(...)
      current_plate <-
        observed_row$plate_key
      current_stratum <-
        observed_row$location_era

      map_dfr(
        metric_names,
        function(metric_name) {
          permutation_values <- if (
            nrow(permutation_metrics) == 0
          ) {
            numeric(0)
          } else {
            permutation_metrics %>%
              filter(
                plate_key ==
                  current_plate,
                location_era ==
                  current_stratum
              ) %>%
              pull(all_of(metric_name))
          }

          observed_value <-
            observed_row[[metric_name]]

          summarise_permutation(
            permutation_values,
            observed_value
          ) %>%
            mutate(
              plate_key = current_plate,
              plateid =
                observed_row$plateid,
              elution =
                observed_row$elution,
              era = observed_row$era,
              location =
                observed_row$location,
              location_era =
                current_stratum,
              n_wells =
                observed_row$n_wells,
              n_stratum_wells =
                observed_row$n_stratum_wells,
              n_neighbor_pairs =
                observed_row$n_neighbor_pairs,
              n_neighbor_pairs_with_data =
                observed_row$
                  n_neighbor_pairs_with_data,
              metric = metric_name,
              observed_value =
                observed_value,
              .before = 1
            )
        }
      )
    }
  )

  list(
    metrics = metrics_row,
    neighbor_pairs =
      observed_neighbor_pairs,
    permutation_summary =
      permutation_summary,
    permutation_distribution =
      permutation_metrics
  )
}

plate_results <- map2(
  plate_groups,
  plate_keys$plate_key,
  compute_plate_metrics
)

plate_metrics <- map_dfr(
  plate_results,
  "metrics"
)

observed_neighbor_pairs <- map_dfr(
  plate_results,
  "neighbor_pairs"
)

plate_permutation_summary <- map_dfr(
  plate_results,
  "permutation_summary"
)

plate_permutation_distributions <- map_dfr(
  plate_results,
  "permutation_distribution"
)

plate_permutation_summary <-
  plate_permutation_summary %>%
  group_by(metric) %>%
  mutate(
    enrichment_q_value = p.adjust(
      enrichment_p_value,
      method = "BH"
    ),
    enrichment_flag =
      !is.na(enrichment_p_value) &
      enrichment_p_value <=
        p_value_threshold,
    enrichment_fdr_flag =
      !is.na(enrichment_q_value) &
      enrichment_q_value <=
        p_value_threshold
  ) %>%
  ungroup()

#### DIAGNOSTIC OUTPUTS ####
plate_diagnostics <- bind_rows(
  tibble(
    diagnostic =
      "missing_plate_coordinates",
    count = nrow(missing_plate_coords),
    examples = paste(
      head(
        unique(
          missing_plate_coords$extraction_id
        ),
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic =
      "duplicate_plate_wells",
    count = nrow(duplicate_wells),
    examples = paste(
      head(
        unique(duplicate_wells$plate_key),
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic =
      "missing_era_or_location",
    count = sum(
      is.na(elutions_long$era) |
        is.na(elutions_long$location)
    ),
    examples = paste(
      head(
        unique(
          elutions_long$individual_key[
            is.na(elutions_long$era) |
              is.na(elutions_long$location)
          ]
        ),
        10
      ),
      collapse = ";"
    )
  ),
  tibble(
    diagnostic =
      "plate_individuals_missing_from_relatedness",
    count = sum(
      !unique(plate_wells$individual_key) %in%
        relatedness_individual_keys
    ),
    examples = paste(
      head(
        setdiff(
          unique(
            plate_wells$individual_key
          ),
          relatedness_individual_keys
        ),
        10
      ),
      collapse = ";"
    )
  )
)

plate_counts <- plate_wells %>%
  group_by(
    plate_key,
    plateid,
    elution,
    era,
    location,
    location_era
  ) %>%
  summarise(
    n_stratum_wells = n(),
    n_unique_individuals =
      n_distinct(individual_key),
    .groups = "drop"
  )

#### EXPORT OUTPUTS ####
write_csv(
  plate_metrics,
  file.path(
    output_dir,
    "extraction_plate_location_era_adjacency_metrics.csv"
  )
)

write_csv(
  observed_neighbor_pairs,
  file.path(
    output_dir,
    "extraction_plate_location_era_observed_neighbor_pairs.csv"
  )
)

write_csv(
  plate_permutation_summary,
  file.path(
    output_dir,
    "extraction_plate_location_era_permutation_summary.csv"
  )
)

write_csv(
  plate_permutation_distributions,
  file.path(
    output_dir,
    "extraction_plate_location_era_permutation_distributions.csv"
  )
)

write_csv(
  plate_diagnostics,
  file.path(
    output_dir,
    "extraction_plate_location_era_diagnostics.csv"
  )
)

write_csv(
  plate_counts,
  file.path(
    output_dir,
    "extraction_plate_location_era_counts.csv"
  )
)

#### VISUALIZATION 1 ####
observed_vs_null_plot <-
  plate_permutation_summary %>%
  filter(
    metric ==
      "neighbor_relatedness_mean",
    n_neighbor_pairs_with_data > 0
  ) %>%
  mutate(
    stratum_label = paste(
      era,
      location,
      sep = " | "
    )
  ) %>%
  ggplot(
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
  geom_point(
    aes(
      size =
        n_neighbor_pairs_with_data
    ),
    alpha = 0.8
  ) +
  facet_wrap(~plate_key) +
  labs(
    title =
      "Observed vs Permuted Extraction-Plate Relatedness",
    subtitle = paste0(
      "Same-location and same-era neighbors; ",
      "permutations remain within each ",
      "plate and biological stratum"
    ),
    x =
      "Permuted mean neighboring relatedness",
    y =
      "Observed mean neighboring relatedness",
    color = "Era | location",
    shape = "FDR significant",
    size = "Neighbor pairs"
  ) +
  theme_minimal() +
  theme(
    plot.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    panel.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.key =
      element_rect(
        fill = "white",
        color = NA
      )
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_location_era_observed_vs_permuted.png"
  ),
  plot = observed_vs_null_plot,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 2 ####
neighbor_pair_plot <-
  observed_neighbor_pairs %>%
  mutate(
    neighbor_pair = paste0(
      LETTERS[row1],
      col1,
      "-",
      LETTERS[row2],
      col2
    ),
    stratum_label = paste(
      era,
      location,
      sep = " | "
    )
  ) %>%
  ggplot(
    aes(
      x = neighbor_pair,
      y = relatedness,
      color = stratum_label
    )
  ) +
  geom_point(alpha = 0.7) +
  facet_wrap(
    ~plate_key,
    scales = "free_x"
  ) +
  labs(
    title =
      "Relatedness of Neighboring Extraction-Plate Wells",
    subtitle = paste0(
      "Same-location and same-era ",
      "orthogonal neighbors only"
    ),
    x = "Neighboring well pair",
    y = "NGSremix relatedness",
    color = "Era | location"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 6
    ),
    strip.text =
      element_text(size = 7),
    panel.grid.minor =
      element_blank(),
    plot.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    panel.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.key =
      element_rect(
        fill = "white",
        color = NA
      )
  )

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_location_era_neighbor_pair_relatedness.png"
  ),
  plot = neighbor_pair_plot,
  width = 14,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### VISUALIZATION 3 ####
well_neighbor_summary <- bind_rows(
  observed_neighbor_pairs %>%
    transmute(
      plate_key,
      era,
      location,
      location_era,
      individual_key =
        individual_key1,
      plate_row_num = row1,
      plate_col_num = col1,
      relatedness
    ),
  observed_neighbor_pairs %>%
    transmute(
      plate_key,
      era,
      location,
      location_era,
      individual_key =
        individual_key2,
      plate_row_num = row2,
      plate_col_num = col2,
      relatedness
    )
) %>%
  group_by(
    plate_key,
    era,
    location,
    location_era,
    individual_key,
    plate_row_num,
    plate_col_num
  ) %>%
  summarise(
    n_valid_neighbors =
      sum(!is.na(relatedness)),
    min_neighbor_relatedness =
      if (all(is.na(relatedness))) {
        NA_real_
      } else {
        min(relatedness, na.rm = TRUE)
      },
    mean_neighbor_relatedness =
      if (all(is.na(relatedness))) {
        NA_real_
      } else {
        mean(relatedness, na.rm = TRUE)
      },
    max_neighbor_relatedness =
      if (all(is.na(relatedness))) {
        NA_real_
      } else {
        max(relatedness, na.rm = TRUE)
      },
    .groups = "drop"
  ) %>%
  mutate(
    stratum_label = paste(
      plate_key,
      era,
      location,
      sep = " | "
    )
  )

write_csv(
  well_neighbor_summary,
  file.path(
    output_dir,
    "extraction_plate_location_era_well_neighbor_summary.csv"
  )
)

plate_row_levels <- sort(
  unique(plate_wells$plate_row_num)
)

plate_row_labels <- map_chr(
  plate_row_levels,
  function(row_value) {
    if (
      !is.na(row_value) &&
      row_value >= 1 &&
      row_value <= length(LETTERS)
    ) {
      LETTERS[row_value]
    } else {
      as.character(row_value)
    }
  }
)

plate_col_levels <- sort(
  unique(plate_wells$plate_col_num)
)

make_neighbor_heatmap <- function(
    metric_column,
    metric_title,
    fill_label
) {
  well_neighbor_summary %>%
  ggplot(
    aes(
      x = plate_col_num,
      y = plate_row_num,
      fill = .data[[metric_column]]
    )
  ) +
  geom_tile(
    color = "white",
    linewidth = 0.15
  ) +
  facet_wrap(~stratum_label) +
  coord_equal() +
  scale_x_continuous(
    breaks = plate_col_levels
  ) +
  scale_y_reverse(
    breaks = plate_row_levels,
    labels = plate_row_labels
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black",
    na.value = "grey90",
    limits = c(0, 0.4),
    oob = scales::squish
  ) +
  labs(
    title = paste0(
      metric_title,
      " Neighbor Relatedness by Extraction Well"
    ),
    subtitle = paste0(
      metric_title,
      " relatedness to ",
      "same-location and same-era ",
      "orthogonally adjacent wells"
    ),
    x = "Plate column",
    y = "Plate row",
    fill = fill_label
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    strip.text =
      element_text(size = 8),
    axis.text =
      element_text(size = 7),
    plot.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    panel.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.key =
      element_rect(
        fill = "white",
        color = NA
      )
  )
}

max_neighbor_heatmap <- make_neighbor_heatmap(
  metric_column = "max_neighbor_relatedness",
  metric_title = "Maximum",
  fill_label = "Maximum\nrelatedness"
)

mean_neighbor_heatmap <- make_neighbor_heatmap(
  metric_column = "mean_neighbor_relatedness",
  metric_title = "Mean",
  fill_label = "Mean\nrelatedness"
)

min_neighbor_heatmap <- make_neighbor_heatmap(
  metric_column = "min_neighbor_relatedness",
  metric_title = "Minimum",
  fill_label = "Minimum\nrelatedness"
)

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_location_era_max_neighbor_heatmap.png"
  ),
  plot = max_neighbor_heatmap,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_location_era_mean_neighbor_heatmap.png"
  ),
  plot = mean_neighbor_heatmap,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    output_dir,
    "extraction_plate_location_era_min_neighbor_heatmap.png"
  ),
  plot = min_neighbor_heatmap,
  width = 12,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
cat(
  "\nLocation-era-stratified TODO-05 completed successfully.\n"
)
cat(
  "Extraction plate-strata analyzed:",
  nrow(plate_metrics),
  "\n"
)
cat(
  "Observed neighboring-well pairs:",
  nrow(observed_neighbor_pairs),
  "\n"
)
cat(
  "Plate-strata with relatedness data:",
  sum(
    plate_metrics$n_neighbor_pairs_with_data > 0,
    na.rm = TRUE
  ),
  "\n"
)
cat(
  "FDR-significant plate-strata:",
  sum(
    plate_permutation_summary$
      enrichment_fdr_flag &
      plate_permutation_summary$metric ==
        "neighbor_relatedness_mean",
    na.rm = TRUE
  ),
  "\n"
)
cat(
  "Outputs written to:",
  output_dir,
  "\n"
)

