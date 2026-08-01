#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(tidyr)
library(ggplot2)

output_dir <- file.path("output", "TODO-08")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

yes_values <- c("yes", "y", "true", "1")

#### LOAD INPUTS ####
library_raw <- readxl::read_excel(
  "data/Och_SSLibrariesforCapture_metadata.xlsx"
)

#### CHECK REQUIRED COLUMNS ####
required_columns <- c(
  "Individual_ID",
  "Extraction_ID",
  "Library_id",
  "Pool Round",
  "TestLanePool",
  "Pool",
  "Pool for lcwgs test?",
  "Pool for full seq?",
  "i5 Primer",
  "i5 Index for Novogene",
  "i7 Primer",
  "i7 Index",
  "Sequence_ID",
  "Test Lane Seq Name",
  "NovoGeneSeqID",
  "Full seq Name",
  "Full seq decode"
)

missing_columns <- setdiff(
  required_columns,
  names(library_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "Library metadata is missing required column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

#### BUILD BASE TABLE ####
library_base <-
  library_raw %>%
  transmute(
    individual_id = as.character(Individual_ID),
    extraction_id = as.character(Extraction_ID),
    library_id = as.character(Library_id),
    pool_round = as.character(`Pool Round`),
    test_lane_pool = as.character(TestLanePool),
    full_lane_pool = as.character(Pool),
    in_test_lane = as.character(`Pool for lcwgs test?`),
    in_full_lane = as.character(`Pool for full seq?`),
    i5_primer = as.character(`i5 Primer`),
    i5_index = as.character(`i5 Index for Novogene`),
    i7_primer = as.character(`i7 Primer`),
    i7_index = as.character(`i7 Index`),
    sequence_id = as.character(Sequence_ID),
    test_lane_seq_name = as.character(`Test Lane Seq Name`),
    novogene_seq_id = as.character(NovoGeneSeqID),
    full_seq_name = as.character(`Full seq Name`),
    full_seq_decode = as.character(`Full seq decode`),
    individual_key = stringr::str_replace_all(
      as.character(Individual_ID),
      "[-_]",
      ""
    )
  ) %>%
  mutate(
    across(
      c(
        individual_id,
        extraction_id,
        library_id,
        pool_round,
        test_lane_pool,
        full_lane_pool,
        in_test_lane,
        in_full_lane,
        i5_primer,
        i5_index,
        i7_primer,
        i7_index,
        sequence_id,
        test_lane_seq_name,
        novogene_seq_id,
        full_seq_name,
        full_seq_decode,
        individual_key
      ),
      ~ na_if(str_trim(.x), "")
    ),
    
    i5_index = str_to_upper(i5_index),
    i7_index = str_to_upper(i7_index),
    
    pool_round_lower = str_to_lower(pool_round),
    
    in_test_lane_flag =
      str_to_lower(in_test_lane) %in% yes_values,
    
    in_full_lane_flag =
      str_to_lower(in_full_lane) %in% yes_values,
    
    run_type = case_when(
      str_detect(pool_round_lower, "test lane 2") ~
        "test_lane_2",
      
      str_detect(pool_round_lower, "test lane") ~
        "test_lane",
      
      str_detect(pool_round_lower, "full") ~
        "full_lane",
      
      in_full_lane_flag ~
        "full_lane",
      
      in_test_lane_flag ~
        "test_lane",
      
      TRUE ~
        NA_character_
    ),
    
    pool_id = case_when(
      run_type %in% c("test_lane", "test_lane_2") ~
        test_lane_pool,
      
      run_type == "full_lane" ~
        full_lane_pool,
      
      TRUE ~
        NA_character_
    ),
    
    index_pair = if_else(
      is.na(i5_index) | is.na(i7_index),
      NA_character_,
      paste(i5_index, i7_index, sep = "|")
    ),
    
    run_key = case_when(
      !is.na(pool_round) ~
        paste(run_type, pool_round, sep = "|"),
      
      !is.na(run_type) ~
        run_type,
      
      TRUE ~
        NA_character_
    )
  )

#### DUPLICATES BY POOL ####
pool_duplicates <-
  library_base %>%
  filter(
    !is.na(run_type),
    !is.na(pool_id),
    !is.na(index_pair)
  ) %>%
  group_by(
    run_type,
    pool_round,
    pool_id,
    index_pair
  ) %>%
  summarise(
    n_libraries = n(),
    
    library_ids = paste(
      unique(na.omit(library_id)),
      collapse = ";"
    ),
    
    individual_ids = paste(
      unique(na.omit(individual_id)),
      collapse = ";"
    ),
    
    extraction_ids = paste(
      unique(na.omit(extraction_id)),
      collapse = ";"
    ),
    
    sequence_ids = paste(
      unique(na.omit(sequence_id)),
      collapse = ";"
    ),
    
    test_lane_seq_names = paste(
      unique(na.omit(test_lane_seq_name)),
      collapse = ";"
    ),
    
    novogene_seq_ids = paste(
      unique(na.omit(novogene_seq_id)),
      collapse = ";"
    ),
    
    full_seq_names = paste(
      unique(na.omit(full_seq_name)),
      collapse = ";"
    ),
    
    full_seq_decodes = paste(
      unique(na.omit(full_seq_decode)),
      collapse = ";"
    ),
    
    .groups = "drop"
  ) %>%
  filter(n_libraries > 1)

#### DUPLICATES BY RUN ####
run_duplicates <-
  library_base %>%
  filter(
    !is.na(run_key),
    !is.na(index_pair)
  ) %>%
  group_by(
    run_type,
    pool_round,
    run_key,
    index_pair
  ) %>%
  summarise(
    n_libraries = n(),
    
    library_ids = paste(
      unique(na.omit(library_id)),
      collapse = ";"
    ),
    
    individual_ids = paste(
      unique(na.omit(individual_id)),
      collapse = ";"
    ),
    
    extraction_ids = paste(
      unique(na.omit(extraction_id)),
      collapse = ";"
    ),
    
    sequence_ids = paste(
      unique(na.omit(sequence_id)),
      collapse = ";"
    ),
    
    test_lane_seq_names = paste(
      unique(na.omit(test_lane_seq_name)),
      collapse = ";"
    ),
    
    novogene_seq_ids = paste(
      unique(na.omit(novogene_seq_id)),
      collapse = ";"
    ),
    
    full_seq_names = paste(
      unique(na.omit(full_seq_name)),
      collapse = ";"
    ),
    
    full_seq_decodes = paste(
      unique(na.omit(full_seq_decode)),
      collapse = ";"
    ),
    
    .groups = "drop"
  ) %>%
  filter(n_libraries > 1)

#### SUMMARY COUNTS ####
pool_summary <-
  library_base %>%
  filter(
    !is.na(run_type),
    !is.na(pool_id)
  ) %>%
  group_by(
    run_type,
    pool_round,
    pool_id
  ) %>%
  summarise(
    n_libraries = n(),
    n_missing_i5 = sum(is.na(i5_index)),
    n_missing_i7 = sum(is.na(i7_index)),
    n_missing_pairs = sum(is.na(index_pair)),
    .groups = "drop"
  )

pool_duplicate_counts <-
  pool_duplicates %>%
  group_by(
    run_type,
    pool_round,
    pool_id
  ) %>%
  summarise(
    n_duplicate_pairs = n(),
    n_libraries_in_duplicates =
      sum(n_libraries),
    .groups = "drop"
  )

pool_summary_final <-
  pool_summary %>%
  left_join(
    pool_duplicate_counts,
    by = c(
      "run_type",
      "pool_round",
      "pool_id"
    )
  ) %>%
  mutate(
    level = "pool",
    
    n_duplicate_pairs = replace_na(
      n_duplicate_pairs,
      0
    ),
    
    n_libraries_in_duplicates = replace_na(
      n_libraries_in_duplicates,
      0
    )
  )

run_summary <-
  library_base %>%
  filter(!is.na(run_key)) %>%
  group_by(
    run_type,
    pool_round,
    run_key
  ) %>%
  summarise(
    n_libraries = n(),
    n_missing_i5 = sum(is.na(i5_index)),
    n_missing_i7 = sum(is.na(i7_index)),
    n_missing_pairs = sum(is.na(index_pair)),
    .groups = "drop"
  )

run_duplicate_counts <-
  run_duplicates %>%
  group_by(
    run_type,
    pool_round,
    run_key
  ) %>%
  summarise(
    n_duplicate_pairs = n(),
    n_libraries_in_duplicates =
      sum(n_libraries),
    .groups = "drop"
  )

run_summary_final <-
  run_summary %>%
  left_join(
    run_duplicate_counts,
    by = c(
      "run_type",
      "pool_round",
      "run_key"
    )
  ) %>%
  mutate(
    level = "run",
    pool_id = NA_character_,
    
    n_duplicate_pairs = replace_na(
      n_duplicate_pairs,
      0
    ),
    
    n_libraries_in_duplicates = replace_na(
      n_libraries_in_duplicates,
      0
    )
  ) %>%
  select(
    level,
    run_type,
    pool_round,
    run_key,
    pool_id,
    n_libraries,
    n_missing_i5,
    n_missing_i7,
    n_missing_pairs,
    n_duplicate_pairs,
    n_libraries_in_duplicates
  )

summary_final <-
  bind_rows(
    pool_summary_final %>%
      mutate(run_key = NA_character_) %>%
      select(
        level,
        run_type,
        pool_round,
        run_key,
        pool_id,
        n_libraries,
        n_missing_i5,
        n_missing_i7,
        n_missing_pairs,
        n_duplicate_pairs,
        n_libraries_in_duplicates
      ),
    
    run_summary_final
  ) %>%
  arrange(
    level,
    run_type,
    pool_round,
    pool_id,
    run_key
  )

#### EXPORT OUTPUTS ####
readr::write_csv(
  pool_duplicates,
  file.path(
    output_dir,
    "index_pair_duplicates_by_pool.csv"
  )
)

readr::write_csv(
  run_duplicates,
  file.path(
    output_dir,
    "index_pair_duplicates_by_run.csv"
  )
)

readr::write_csv(
  summary_final,
  file.path(
    output_dir,
    "index_pair_duplicate_summary.csv"
  )
)

#### TABLE VISUALIZATION ####
summary_table <-
  summary_final %>%
  mutate(row_id = row_number())

summary_long <-
  summary_table %>%
  mutate(
    across(
      -row_id,
      ~ if_else(
        is.na(.x),
        "NA",
        as.character(.x)
      )
    )
  ) %>%
  pivot_longer(
    cols = -row_id,
    names_to = "column",
    values_to = "value"
  ) %>%
  mutate(
    row = as.integer(row_id),
    is_header = FALSE
  )

summary_header <-
  tibble(
    row = 0,
    column = names(
      summary_table %>%
        select(-row_id)
    ),
    value = names(
      summary_table %>%
        select(-row_id)
    ),
    is_header = TRUE
  )

summary_plot_data <-
  bind_rows(
    summary_header,
    summary_long
  ) %>%
  mutate(
    column = factor(
      column,
      levels = names(
        summary_table %>%
          select(-row_id)
      )
    ),
    row = as.integer(row)
  )

table_plot <-
  summary_plot_data %>%
  ggplot(
    aes(
      x = column,
      y = row
    )
  ) +
  geom_tile(
    fill = "white",
    color = "grey85"
  ) +
  geom_text(
    aes(
      label = value,
      fontface = if_else(
        is_header,
        "bold",
        "plain"
      )
    ),
    size = 2.5
  ) +
  scale_y_reverse() +
  theme_void() +
  theme(
    plot.margin =
      grid::unit(
        c(5, 5, 5, 5),
        "pt"
      )
  )

plot_width <- max(
  8,
  length(
    unique(summary_plot_data$column)
  ) * 1.2
)

plot_height <- max(
  4,
  length(
    unique(summary_plot_data$row)
  ) * 0.35
)

ggsave(
  filename = file.path(
    output_dir,
    "index_pair_duplicate_summary.png"
  ),
  plot = table_plot,
  width = plot_width,
  height = plot_height,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### CONSOLE SUMMARY ####
cat("\nTODO-08 completed successfully.\n")
cat(
  "Pool-level duplicate index pairs:",
  nrow(pool_duplicates),
  "\n"
)
cat(
  "Run-level duplicate index pairs:",
  nrow(run_duplicates),
  "\n"
)
cat(
  "Total missing index pairs:",
  sum(summary_final$n_missing_pairs, na.rm = TRUE),
  "\n"
)
cat(
  "Outputs written to:",
  output_dir,
  "\n"
)
