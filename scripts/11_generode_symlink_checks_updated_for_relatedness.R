#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tidyr)

output_dir <- file.path("output", "TODO-11")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

clean_text <- function(x) {
  x <- str_squish(as.character(x))
  na_if(x, "")
}

normalize_individual_id <- function(x) {
  x <- clean_text(x)
  normalized <- str_to_upper(str_replace_all(x, "[^A-Za-z0-9]", ""))
  na_if(normalized, "")
}

extract_individual_id <- function(filename) {
  filename <- clean_text(filename)
  has_extraction_marker <- str_detect(
    filename,
    regex("[-_]Ex", ignore_case = TRUE)
  )

  id <- if_else(
    has_extraction_marker,
    str_remove(
      filename,
      regex("[-_]Ex.*$", ignore_case = TRUE)
    ),
    NA_character_
  )

  clean_text(id)
}

#### LOAD INPUTS ####
symlink_files <- tibble(
  era = c("historical", "modern"),
  file_path = c(
    "data/pire_ostorhinchus_chrysopomus_lcwgs/GenErode_Och_20k/data/raw_reads_symlinks/historical/generode_hist_symlinks.txt",
    "data/pire_ostorhinchus_chrysopomus_lcwgs/GenErode_Och_20k/data/raw_reads_symlinks/modern/generode_cont_symlinks.txt"
  )
)

missing_symlink_files <- symlink_files %>%
  filter(!file.exists(file_path))

if (nrow(missing_symlink_files) > 0) {
  stop(
    "Symlink-list file(s) not found:\n",
    paste(missing_symlink_files$file_path, collapse = "\n")
  )
}

#### PARSE SYMLINK FILES ####
parse_symlink_file <- function(path, era) {
  lines <- readr::read_lines(path, skip_empty_rows = FALSE)
  trimmed_lines <- str_trim(lines)

  # Expected format is an `ls -l`-style line ending in:
  # link_path -> target_path
  matches <- stringr::str_match(
    trimmed_lines,
    "^(?:.*\\s)?(\\S+)\\s+->\\s+(\\S+)\\s*$"
  )

  tibble(
    era = rep(era, length(lines)),
    file_path = rep(path, length(lines)),
    line_number = seq_along(lines),
    raw_line = lines,
    link_path = clean_text(matches[, 2]),
    target_path = clean_text(matches[, 3]),
    contains_arrow = str_detect(trimmed_lines, "->"),
    parsed_ok = !is.na(link_path) & !is.na(target_path)
  )
}

symlink_parsed <- symlink_files %>%
  mutate(entries = purrr::map2(file_path, era, parse_symlink_file)) %>%
  select(entries) %>%
  unnest(entries)

unparsed_symlink_lines <- symlink_parsed %>%
  filter(contains_arrow, !parsed_ok) %>%
  select(
    era,
    file_path,
    line_number,
    raw_line
  )

symlink_entries <- symlink_parsed %>%
  filter(parsed_ok) %>%
  transmute(
    era,
    file_path,
    line_number,
    link_path,
    target_path,
    link_base = basename(link_path),
    target_base = basename(target_path)
  ) %>%
  mutate(
    link_id_raw = extract_individual_id(link_base),
    target_id_raw = extract_individual_id(target_base),
    link_id_norm = normalize_individual_id(link_id_raw),
    target_id_norm = normalize_individual_id(target_id_raw),
    id_status = case_when(
      is.na(link_id_norm) & is.na(target_id_norm) ~
        "link_and_target_id_not_parsed",
      is.na(link_id_norm) ~ "link_id_not_parsed",
      is.na(target_id_norm) ~ "target_id_not_parsed",
      link_id_norm == target_id_norm ~ "match",
      TRUE ~ "mismatch"
    ),
    id_match = id_status == "match"
  )

#### DUPLICATE LINK-PATH DIAGNOSTICS ####
duplicate_link_paths <- symlink_entries %>%
  group_by(era, link_path) %>%
  summarise(
    n_occurrences = n(),
    target_paths = paste(unique(target_path), collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(n_occurrences > 1)

#### OUTPUT TABLES ####
# Rows with unparseable IDs are included because they also require review.
symlink_mismatches <- symlink_entries %>%
  filter(id_status != "match") %>%
  arrange(era, line_number)

entry_counts <- symlink_entries %>%
  group_by(era, file_path) %>%
  summarise(
    n_total = n(),
    n_matches = sum(id_status == "match"),
    n_mismatches = sum(id_status == "mismatch"),
    n_ids_not_parsed = sum(
      id_status %in% c(
        "link_id_not_parsed",
        "target_id_not_parsed",
        "link_and_target_id_not_parsed"
      )
    ),
    example_links = paste(head(link_base, 5), collapse = ";"),
    .groups = "drop"
  )

unparsed_line_counts <- unparsed_symlink_lines %>%
  group_by(era, file_path) %>%
  summarise(
    n_unparsed_symlink_lines = n(),
    .groups = "drop"
  )

duplicate_link_counts <- duplicate_link_paths %>%
  group_by(era) %>%
  summarise(
    n_duplicate_link_paths = n(),
    .groups = "drop"
  )

symlink_summary <- symlink_files %>%
  left_join(
    entry_counts,
    by = c("era", "file_path")
  ) %>%
  left_join(
    unparsed_line_counts,
    by = c("era", "file_path")
  ) %>%
  left_join(
    duplicate_link_counts,
    by = "era"
  ) %>%
  mutate(
    across(
      c(
        n_total,
        n_matches,
        n_mismatches,
        n_ids_not_parsed,
        n_unparsed_symlink_lines,
        n_duplicate_link_paths
      ),
      ~ replace_na(as.integer(.x), 0L)
    ),
    example_links = replace_na(example_links, ""),
    mismatch_rate = if_else(
      n_total > 0L,
      n_mismatches / n_total,
      NA_real_
    ),
    check_pass = n_total > 0L &
      n_mismatches == 0L &
      n_ids_not_parsed == 0L &
      n_unparsed_symlink_lines == 0L &
      n_duplicate_link_paths == 0L
  ) %>%
  select(
    era,
    file_path,
    n_total,
    n_matches,
    n_mismatches,
    n_ids_not_parsed,
    n_unparsed_symlink_lines,
    n_duplicate_link_paths,
    mismatch_rate,
    check_pass,
    example_links
  )

#### EXPORT OUTPUTS ####
readr::write_csv(
  symlink_mismatches,
  file.path(output_dir, "generode_symlink_mismatch.csv")
)

readr::write_csv(
  symlink_summary,
  file.path(output_dir, "generode_symlink_summary.csv")
)

readr::write_csv(
  unparsed_symlink_lines,
  file.path(output_dir, "generode_symlink_unparsed_lines.csv")
)

readr::write_csv(
  duplicate_link_paths,
  file.path(output_dir, "generode_symlink_duplicate_link_paths.csv")
)

#### CONSOLE SUMMARY ####
message("\nTODO-11 GenErode symlink checks complete.")
message("Outputs written to: ", output_dir)
print(symlink_summary)

if (all(symlink_summary$check_pass)) {
  message("\nAll GenErode symlink naming checks passed.")
} else {
  message(
    "\nOne or more checks require review. See ",
    file.path(output_dir, "generode_symlink_summary.csv"),
    " and the detailed diagnostic files."
  )
}
