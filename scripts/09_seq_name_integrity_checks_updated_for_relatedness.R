#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(tidyr)

output_dir <- file.path("output", "TODO-09")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

yes_values <- c("yes", "y", "true", "1")

#### LOAD INPUTS ####
library_raw <- readxl::read_excel(
  "data/Och_SSLibrariesforCapture_metadata.xlsx",
  na = c("", "NA", "N/A", "n/a")
)

#### CHECK REQUIRED COLUMNS ####
required_columns <- c(
  "Individual_ID", "Extraction_ID", "Library_id", "Pool Round",
  "TestLanePool", "Pool", "Pool for lcwgs test?", "Pool for full seq?",
  "NovoGeneSeqID", "Sequence_ID", "Full seq Name", "Full seq decode"
)

missing_columns <- setdiff(required_columns, names(library_raw))

if (length(missing_columns) > 0) {
  stop(
    "Library metadata is missing required column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

#### BUILD BASE TABLE ####
library_base <- library_raw %>%
  transmute(
    individual_id = as.character(Individual_ID),
    extraction_id = as.character(Extraction_ID),
    library_id = as.character(Library_id),
    pool_round = as.character(`Pool Round`),
    test_lane_pool = as.character(TestLanePool),
    full_lane_pool = as.character(Pool),
    in_test_lane = as.character(`Pool for lcwgs test?`),
    in_full_lane = as.character(`Pool for full seq?`),
    novogene_seq_id = as.character(NovoGeneSeqID),
    sequence_id = as.character(Sequence_ID),
    full_seq_name = as.character(`Full seq Name`),
    full_seq_decode = as.character(`Full seq decode`),
    individual_key = str_replace_all(as.character(Individual_ID), "[-_]", "")
  ) %>%
  mutate(
    across(
      c(individual_id, extraction_id, library_id, pool_round,
        test_lane_pool, full_lane_pool, in_test_lane, in_full_lane,
        novogene_seq_id, sequence_id, full_seq_name,
        full_seq_decode, individual_key),
      ~ na_if(str_trim(.x), "")
    ),
    pool_round_lower = str_to_lower(pool_round),
    in_test_lane_flag = str_to_lower(in_test_lane) %in% yes_values,
    in_full_lane_flag = str_to_lower(in_full_lane) %in% yes_values
  )

#### BUILD LONG TABLE ####
seq_long <- library_base %>%
  mutate(
    novogene_seq_id_all = novogene_seq_id,
    sequence_id_all = sequence_id,
    full_seq_name_all = full_seq_name,
    full_seq_decode_all = full_seq_decode
  ) %>%
  pivot_longer(
    cols = c(novogene_seq_id, sequence_id, full_seq_name, full_seq_decode),
    names_to = "seq_field",
    values_to = "seq_value"
  ) %>%
  mutate(
    seq_value = na_if(str_trim(as.character(seq_value)), ""),
    run_type = case_when(
      seq_field %in% c("novogene_seq_id", "sequence_id") &
        str_detect(pool_round_lower, "test lane 2") ~ "test_lane_2",
      seq_field %in% c("novogene_seq_id", "sequence_id") &
        str_detect(pool_round_lower, "test lane") ~ "test_lane",
      seq_field %in% c("full_seq_name", "full_seq_decode") &
        (str_detect(pool_round_lower, "full") | in_full_lane_flag) ~ "full_lane",
      TRUE ~ NA_character_
    ),
    pool_id = case_when(
      run_type %in% c("test_lane", "test_lane_2") ~ test_lane_pool,
      run_type == "full_lane" ~ full_lane_pool,
      TRUE ~ NA_character_
    ),
    run_key = case_when(
      !is.na(pool_round) & !is.na(run_type) ~ paste(run_type, pool_round, sep = "|"),
      !is.na(run_type) ~ run_type,
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(run_type))

#### DUPLICATES BY POOL ####
pool_duplicates <- seq_long %>%
  filter(!is.na(pool_id), !is.na(seq_value)) %>%
  group_by(run_type, pool_round, pool_id, seq_field, seq_value) %>%
  summarise(
    n_libraries = n(),
    library_ids = paste(unique(na.omit(library_id)), collapse = ";"),
    individual_ids = paste(unique(na.omit(individual_id)), collapse = ";"),
    extraction_ids = paste(unique(na.omit(extraction_id)), collapse = ";"),
    sequence_ids = paste(unique(na.omit(sequence_id_all)), collapse = ";"),
    novogene_seq_ids = paste(unique(na.omit(novogene_seq_id_all)), collapse = ";"),
    full_seq_names = paste(unique(na.omit(full_seq_name_all)), collapse = ";"),
    full_seq_decodes = paste(unique(na.omit(full_seq_decode_all)), collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(n_libraries > 1)

#### DUPLICATES BY RUN / POOL ROUND ####
run_duplicates <- seq_long %>%
  filter(!is.na(run_key), !is.na(seq_value)) %>%
  group_by(run_type, pool_round, run_key, seq_field, seq_value) %>%
  summarise(
    n_libraries = n(),
    library_ids = paste(unique(na.omit(library_id)), collapse = ";"),
    individual_ids = paste(unique(na.omit(individual_id)), collapse = ";"),
    extraction_ids = paste(unique(na.omit(extraction_id)), collapse = ";"),
    sequence_ids = paste(unique(na.omit(sequence_id_all)), collapse = ";"),
    novogene_seq_ids = paste(unique(na.omit(novogene_seq_id_all)), collapse = ";"),
    full_seq_names = paste(unique(na.omit(full_seq_name_all)), collapse = ";"),
    full_seq_decodes = paste(unique(na.omit(full_seq_decode_all)), collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(n_libraries > 1)

#### SUMMARY COUNTS ####
pool_summary <- seq_long %>%
  filter(!is.na(pool_id)) %>%
  group_by(run_type, pool_round, pool_id, seq_field) %>%
  summarise(
    n_libraries = n(),
    n_missing = sum(is.na(seq_value)),
    .groups = "drop"
  )

pool_duplicate_counts <- pool_duplicates %>%
  group_by(run_type, pool_round, pool_id, seq_field) %>%
  summarise(
    n_duplicate_values = n(),
    n_libraries_in_duplicates = sum(n_libraries),
    .groups = "drop"
  )

pool_summary_final <- pool_summary %>%
  left_join(
    pool_duplicate_counts,
    by = c("run_type", "pool_round", "pool_id", "seq_field")
  ) %>%
  mutate(
    level = "pool",
    run_key = NA_character_,
    n_duplicate_values = replace_na(n_duplicate_values, 0),
    n_libraries_in_duplicates = replace_na(n_libraries_in_duplicates, 0)
  )

run_summary <- seq_long %>%
  filter(!is.na(run_key)) %>%
  group_by(run_type, pool_round, run_key, seq_field) %>%
  summarise(
    n_libraries = n(),
    n_missing = sum(is.na(seq_value)),
    .groups = "drop"
  )

run_duplicate_counts <- run_duplicates %>%
  group_by(run_type, pool_round, run_key, seq_field) %>%
  summarise(
    n_duplicate_values = n(),
    n_libraries_in_duplicates = sum(n_libraries),
    .groups = "drop"
  )

run_summary_final <- run_summary %>%
  left_join(
    run_duplicate_counts,
    by = c("run_type", "pool_round", "run_key", "seq_field")
  ) %>%
  mutate(
    level = "run",
    pool_id = NA_character_,
    n_duplicate_values = replace_na(n_duplicate_values, 0),
    n_libraries_in_duplicates = replace_na(n_libraries_in_duplicates, 0)
  )

summary_final <- bind_rows(
  pool_summary_final %>%
    select(level, run_type, pool_round, run_key, pool_id, seq_field,
           n_libraries, n_missing, n_duplicate_values,
           n_libraries_in_duplicates),
  run_summary_final %>%
    select(level, run_type, pool_round, run_key, pool_id, seq_field,
           n_libraries, n_missing, n_duplicate_values,
           n_libraries_in_duplicates)
) %>%
  arrange(level, run_type, pool_round, pool_id, run_key, seq_field)

#### EXPORT OUTPUTS ####
write_csv(
  pool_duplicates,
  file.path(output_dir, "seq_name_duplicates_by_pool.csv")
)

write_csv(
  run_duplicates,
  file.path(output_dir, "seq_name_duplicates_by_run.csv")
)

write_csv(
  summary_final,
  file.path(output_dir, "seq_name_duplicate_summary.csv")
)

#### CONSOLE SUMMARY ####
cat("\nTODO-09 completed successfully.\n")
cat("Pool-level duplicate sequencing-name values:", nrow(pool_duplicates), "\n")
cat("Run-level duplicate sequencing-name values:", nrow(run_duplicates), "\n")
cat("Total missing sequencing-name values:",
    sum(summary_final$n_missing, na.rm = TRUE), "\n")
cat("Outputs written to:", output_dir, "\n")
