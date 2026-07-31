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

output_dir <- file.path("output", "TODO-10")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

yes_values <- c("yes", "y", "true", "1")

clean_text <- function(x) {
  x <- str_squish(as.character(x))
  na_if(x, "")
}

#### LOAD INPUTS ####
metadata_path <- "data/Och_SSLibrariesforCapture_metadata.xlsx"

decode_files <- tibble(
  run_label = c("test_lane", "test_lane_2", "full_lane"),
  file_path = c(
    "data/pire_ostorhinchus_chrysopomus_lcwgs/2nd_sequencing_run/fq_raw/decode_sedlist.txt",
    "data/pire_ostorhinchus_chrysopomus_lcwgs/3rd_sequencing_run/fq_raw/decode_sedlist.txt",
    "data/pire_ostorhinchus_chrysopomus_lcwgs/4th_sequencing_run/fq_raw/decode_sedlist.txt"
  )
)

if (!file.exists(metadata_path)) {
  stop("Metadata file not found: ", metadata_path)
}

missing_decode_files <- decode_files %>%
  filter(!file.exists(file_path))

if (nrow(missing_decode_files) > 0) {
  stop(
    "Decode file(s) not found:\n",
    paste(missing_decode_files$file_path, collapse = "\n")
  )
}

metadata_raw <- readxl::read_excel(
  metadata_path,
  na = c("", "NA", "N/A", "n/a")
)

required_metadata_columns <- c(
  "Pool Round",
  "Pool for full seq?",
  "NovoGeneSeqID",
  "Sequence_ID",
  "Full seq Name",
  "Full seq decode"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  names(metadata_raw)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "Metadata file is missing required column(s): ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

#### PARSE DECODE FILES ####
parse_decode <- function(path, run_label) {
  lines <- readr::read_lines(path, skip_empty_rows = FALSE)
  trimmed_lines <- str_trim(lines)

  # Expected sed syntax: s/first_value/second_value/
  matches <- stringr::str_match(
    trimmed_lines,
    "^s/([^/]+)/([^/]+)/"
  )

  tibble(
    run_label = run_label,
    file_path = path,
    line_number = seq_along(lines),
    raw_line = lines,
    decode_first = clean_text(matches[, 2]),
    decode_second = clean_text(matches[, 3]),
    is_substitution_line = str_detect(trimmed_lines, "^s/")
  ) %>%
    mutate(
      is_header = str_to_lower(decode_first) == "sequence" &
        str_to_lower(decode_second) == "extraction_id",
      parsed_ok = !is.na(decode_first) &
        !is.na(decode_second) &
        !is_header
    )
}

decode_parsed <- decode_files %>%
  mutate(parsed = purrr::map2(file_path, run_label, parse_decode)) %>%
  select(parsed) %>%
  unnest(parsed)

decode_entries <- decode_parsed %>%
  filter(parsed_ok) %>%
  transmute(
    run_label,
    file_path,
    line_number,
    decode_first,
    decode_second,
    pair_key = paste(decode_first, decode_second, sep = "|")
  )

unparsed_decode_lines <- decode_parsed %>%
  filter(
    is_substitution_line,
    !parsed_ok,
    !is_header
  ) %>%
  select(
    run_label,
    file_path,
    line_number,
    raw_line
  )

duplicate_decode_pairs <- decode_entries %>%
  count(
    run_label,
    file_path,
    decode_first,
    decode_second,
    pair_key,
    name = "n_occurrences"
  ) %>%
  filter(n_occurrences > 1)

#### BUILD EXPECTED PAIRS ####
metadata <- metadata_raw %>%
  transmute(
    metadata_row = row_number() + 1L,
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

expected_test_lane <- metadata %>%
  filter(pool_round_lower == "test lane") %>%
  transmute(
    run_label = "test_lane",
    metadata_row,
    expected_first = novogene_seq_id,
    expected_second = sequence_id
  )

expected_test_lane_2 <- metadata %>%
  filter(pool_round_lower == "test lane 2") %>%
  transmute(
    run_label = "test_lane_2",
    metadata_row,
    expected_first = novogene_seq_id,
    expected_second = sequence_id
  )

expected_full_lane <- metadata %>%
  filter(in_full_lane_flag) %>%
  transmute(
    run_label = "full_lane",
    metadata_row,
    expected_first = full_seq_name,
    expected_second = full_seq_decode
  )

expected_pairs <- bind_rows(
  expected_test_lane,
  expected_test_lane_2,
  expected_full_lane
) %>%
  filter(
    !is.na(expected_first),
    !is.na(expected_second)
  ) %>%
  mutate(
    pair_key = paste(expected_first, expected_second, sep = "|")
  )

duplicate_expected_pairs <- expected_pairs %>%
  group_by(
    run_label,
    expected_first,
    expected_second,
    pair_key
  ) %>%
  summarise(
    n_metadata_rows = n(),
    metadata_rows = paste(metadata_row, collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(n_metadata_rows > 1)

#### COMPARE DECODE VS EXPECTED ####
expected_pair_keys <- expected_pairs %>%
  distinct(run_label, pair_key)

decode_pair_keys <- decode_entries %>%
  distinct(run_label, pair_key)

unmatched_decode <- decode_entries %>%
  anti_join(
    expected_pair_keys,
    by = c("run_label", "pair_key")
  ) %>%
  arrange(run_label, line_number)

missing_expected <- expected_pairs %>%
  anti_join(
    decode_pair_keys,
    by = c("run_label", "pair_key")
  ) %>%
  arrange(run_label, metadata_row)

#### BUILD COMPARISON SUMMARY ####
decode_counts <- decode_entries %>%
  group_by(run_label) %>%
  summarise(
    n_decode_lines = n(),
    n_decode_pairs = n_distinct(pair_key),
    .groups = "drop"
  )

expected_counts <- expected_pairs %>%
  group_by(run_label) %>%
  summarise(
    n_expected_rows = n(),
    n_expected_pairs = n_distinct(pair_key),
    .groups = "drop"
  )

unmatched_counts <- unmatched_decode %>%
  group_by(run_label) %>%
  summarise(
    n_unmatched_decode = n_distinct(pair_key),
    .groups = "drop"
  )

missing_counts <- missing_expected %>%
  group_by(run_label) %>%
  summarise(
    n_missing_expected = n_distinct(pair_key),
    .groups = "drop"
  )

decode_duplicate_counts <- duplicate_decode_pairs %>%
  group_by(run_label) %>%
  summarise(
    n_duplicate_decode_pairs = n(),
    .groups = "drop"
  )

expected_duplicate_counts <- duplicate_expected_pairs %>%
  group_by(run_label) %>%
  summarise(
    n_duplicate_expected_pairs = n(),
    .groups = "drop"
  )

unparsed_counts <- unparsed_decode_lines %>%
  group_by(run_label) %>%
  summarise(
    n_unparsed_substitution_lines = n(),
    .groups = "drop"
  )

comparison_summary <- decode_files %>%
  left_join(decode_counts, by = "run_label") %>%
  left_join(expected_counts, by = "run_label") %>%
  left_join(unmatched_counts, by = "run_label") %>%
  left_join(missing_counts, by = "run_label") %>%
  left_join(decode_duplicate_counts, by = "run_label") %>%
  left_join(expected_duplicate_counts, by = "run_label") %>%
  left_join(unparsed_counts, by = "run_label") %>%
  mutate(
    across(
      starts_with("n_"),
      ~ replace_na(as.integer(.x), 0L)
    ),
    all_expected_pairs_found = n_missing_expected == 0L,
    all_decode_pairs_recognized = n_unmatched_decode == 0L,
    check_pass = all_expected_pairs_found &
      all_decode_pairs_recognized &
      n_duplicate_decode_pairs == 0L &
      n_duplicate_expected_pairs == 0L &
      n_unparsed_substitution_lines == 0L
  )

#### EXPORT OUTPUTS ####
readr::write_csv(
  unmatched_decode,
  file.path(output_dir, "decode_file_unmatched_decode_entries.csv")
)

readr::write_csv(
  missing_expected,
  file.path(output_dir, "decode_file_missing_expected_entries.csv")
)

readr::write_csv(
  comparison_summary,
  file.path(output_dir, "decode_file_comparison_summary.csv")
)

readr::write_csv(
  duplicate_decode_pairs,
  file.path(output_dir, "decode_file_duplicate_decode_pairs.csv")
)

readr::write_csv(
  duplicate_expected_pairs,
  file.path(output_dir, "decode_file_duplicate_expected_pairs.csv")
)

readr::write_csv(
  unparsed_decode_lines,
  file.path(output_dir, "decode_file_unparsed_lines.csv")
)

#### CONSOLE SUMMARY ####
message("\nTODO-10 decode-file checks complete.")
message("Outputs written to: ", output_dir)
print(comparison_summary)

if (all(comparison_summary$check_pass)) {
  message("\nAll configured decode-file checks passed.")
} else {
  message(
    "\nOne or more checks require review. See ",
    file.path(output_dir, "decode_file_comparison_summary.csv"),
    " and the detailed diagnostic files."
  )
}
