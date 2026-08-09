#### PURPOSE ####
# Plot distributions of relatedness among physically neighboring wells from:
#   TODO-05: extraction plates
#   TODO-06: library plates
#   TODO-07: dilution plates
#
# Two combined histograms are produced:
#   1. all observed neighboring pairs;
#   2. only neighboring pairs from the same era and sampling location.
#
# The second comparison helps prevent population structure from being mistaken
# for a plate-stage pattern.

#### SETUP ####
if (dir.exists("r_libs")) {
  .libPaths(c("r_libs", .libPaths()))
}

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(purrr)
library(ggplot2)

output_dir <- file.path(
  "output",
  "plate-neighbor-relatedness-histograms"
)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

metadata_path <- file.path(
  "output",
  "relatedness",
  "relatedness_master_metadata.csv"
)

neighbor_files <- tibble(
  plate_stage = c(
    "Extraction plate",
    "Library plate",
    "Dilution plate"
  ),
  todo = c("TODO-05", "TODO-06", "TODO-07"),
  file_path = c(
    file.path(
      "output",
      "TODO-05-location-era-stratified",
      "extraction_plate_location_era_observed_neighbor_pairs.csv"
    ),
    file.path(
      "output",
      "TODO-06-location-era-stratified",
      "library_plate_location_era_observed_neighbor_pairs.csv"
    ),
    file.path(
      "output",
      "TODO-07",
      "dilution_plate_observed_neighbor_pairs.csv"
    )
  )
)

relatedness_thresholds <- tibble(
  threshold = c(0.125, 0.25),
  threshold_label = factor(
    c("Relatedness = 0.125", "Relatedness = 0.25"),
    levels = c("Relatedness = 0.125", "Relatedness = 0.25")
  )
)

histogram_binwidth <- 0.025

#### HELPERS ####
clean_text <- function(x) {
  x <- str_squish(as.character(x))
  na_if(x, "")
}

normalize_key <- function(x) {
  x <- clean_text(x)
  normalized <- x %>%
    str_to_upper() %>%
    str_replace_all("[^A-Z0-9]", "") %>%
    str_remove("^OCH")
  na_if(normalized, "")
}

normalize_era <- function(x) {
  value <- str_to_lower(clean_text(x))
  case_when(
    value %in% c("a", "hist", "historical", "historic", "museum") ~
      "historical",
    value %in% c("c", "cont", "contemporary", "modern", "current") ~
      "contemporary",
    TRUE ~ NA_character_
  )
}

check_required_columns <- function(data, required, label) {
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0) {
    stop(
      label,
      " is missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

read_neighbor_file <- function(file_path, plate_stage, todo) {
  if (!file.exists(file_path)) {
    stop(
      "Required neighboring-pair file not found: ",
      file_path,
      "\nRun ",
      todo,
      " before running this plotting script."
    )
  }

  data <- readr::read_csv(file_path, show_col_types = FALSE)

  check_required_columns(
    data,
    c("individual_key1", "individual_key2", "relatedness"),
    paste(todo, "neighboring-pair table")
  )

  if (!"plate_key" %in% names(data)) {
    data$plate_key <- NA_character_
  }

  data %>%
    transmute(
      todo = todo,
      plate_stage = plate_stage,
      plate_key = clean_text(plate_key),
      individual_key1 = normalize_key(individual_key1),
      individual_key2 = normalize_key(individual_key2),
      relatedness = as.numeric(relatedness)
    ) %>%
    filter(
      !is.na(individual_key1),
      !is.na(individual_key2),
      individual_key1 != individual_key2,
      is.finite(relatedness)
    ) %>%
    mutate(
      pair_key = map2_chr(
        individual_key1,
        individual_key2,
        ~paste(sort(c(.x, .y)), collapse = "||")
      )
    ) %>%
    distinct(todo, plate_key, pair_key, .keep_all = TRUE)
}

white_plot_theme <- function() {
  theme_minimal(base_size = 12) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "grey95", color = "grey80"),
      strip.text = element_text(face = "bold"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      panel.grid.minor = element_blank()
    )
}

add_threshold_lines <- function(plot_object) {
  plot_object +
    geom_vline(
      data = relatedness_thresholds,
      aes(
        xintercept = threshold,
        linetype = threshold_label
      ),
      color = "firebrick3",
      linewidth = 0.7,
      inherit.aes = FALSE
    ) +
    scale_linetype_manual(
      name = "Reference threshold",
      values = c(
        "Relatedness = 0.125" = "dashed",
        "Relatedness = 0.25" = "dotted"
      )
    )
}

#### LOAD ERA AND LOCATION METADATA ####
if (!file.exists(metadata_path)) {
  stop(
    "Relatedness master metadata file not found: ",
    metadata_path
  )
}

metadata_raw <- readr::read_csv(
  metadata_path,
  show_col_types = FALSE
)

check_required_columns(
  metadata_raw,
  "individual_key",
  "Relatedness master metadata"
)

if (!"era" %in% names(metadata_raw)) {
  metadata_raw$era <- NA_character_
}

if (!"location" %in% names(metadata_raw)) {
  metadata_raw$location <- NA_character_
}

individual_metadata <- metadata_raw %>%
  transmute(
    individual_key = normalize_key(individual_key),
    era_metadata = normalize_era(era),
    location_metadata = str_to_upper(clean_text(location))
  ) %>%
  mutate(
    population_code = str_extract(individual_key, "^[AC][A-Z]+"),
    era_derived = case_when(
      str_starts(population_code, "A") ~ "historical",
      str_starts(population_code, "C") ~ "contemporary",
      TRUE ~ NA_character_
    ),
    location_derived = str_remove(population_code, "^[AC]"),
    era = coalesce(era_metadata, era_derived),
    location = coalesce(location_metadata, location_derived)
  ) %>%
  select(individual_key, era, location) %>%
  filter(!is.na(individual_key)) %>%
  group_by(individual_key) %>%
  summarise(
    era = first(na.omit(era), default = NA_character_),
    location = first(na.omit(location), default = NA_character_),
    .groups = "drop"
  )

#### LOAD AND COMBINE NEIGHBORING PAIRS ####
neighbor_data <- pmap_dfr(
  neighbor_files,
  read_neighbor_file
) %>%
  mutate(
    plate_stage = factor(
      plate_stage,
      levels = neighbor_files$plate_stage
    )
  ) %>%
  left_join(
    individual_metadata %>%
      rename(
        individual_key1 = individual_key,
        era1 = era,
        location1 = location
      ),
    by = "individual_key1"
  ) %>%
  left_join(
    individual_metadata %>%
      rename(
        individual_key2 = individual_key,
        era2 = era,
        location2 = location
      ),
    by = "individual_key2"
  ) %>%
  mutate(
    same_era = !is.na(era1) & !is.na(era2) & era1 == era2,
    same_location = !is.na(location1) &
      !is.na(location2) &
      location1 == location2,
    same_location_era = same_era & same_location,
    era = if_else(same_era, era1, NA_character_),
    location = if_else(same_location, location1, NA_character_),
    location_era = if_else(
      same_location_era,
      paste(era1, location1, sep = " | "),
      NA_character_
    )
  )

if (nrow(neighbor_data) == 0) {
  stop("No neighboring pairs with relatedness data were found.")
}

same_location_era_data <- neighbor_data %>%
  filter(same_location_era)

if (nrow(same_location_era_data) == 0) {
  stop(
    "No neighboring pairs could be matched to the same era and location."
  )
}

#### SUMMARY TABLE ####
neighbor_summary <- neighbor_data %>%
  group_by(todo, plate_stage) %>%
  summarise(
    n_neighbor_pairs = n(),
    n_same_location_era_pairs = sum(same_location_era),
    proportion_same_location_era = mean(same_location_era),
    mean_relatedness_all_pairs = mean(relatedness),
    median_relatedness_all_pairs = median(relatedness),
    maximum_relatedness_all_pairs = max(relatedness),
    n_pairs_ge_0_125_all = sum(relatedness >= 0.125),
    n_pairs_ge_0_25_all = sum(relatedness >= 0.25),
    mean_relatedness_same_location_era = if_else(
      any(same_location_era),
      mean(relatedness[same_location_era]),
      NA_real_
    ),
    median_relatedness_same_location_era = if_else(
      any(same_location_era),
      median(relatedness[same_location_era]),
      NA_real_
    ),
    n_pairs_ge_0_125_same_location_era = sum(
      same_location_era & relatedness >= 0.125
    ),
    n_pairs_ge_0_25_same_location_era = sum(
      same_location_era & relatedness >= 0.25
    ),
    .groups = "drop"
  )

location_era_summary <- same_location_era_data %>%
  group_by(todo, plate_stage, era, location, location_era) %>%
  summarise(
    n_neighbor_pairs = n(),
    mean_relatedness = mean(relatedness),
    median_relatedness = median(relatedness),
    maximum_relatedness = max(relatedness),
    n_pairs_ge_0_125 = sum(relatedness >= 0.125),
    n_pairs_ge_0_25 = sum(relatedness >= 0.25),
    .groups = "drop"
  ) %>%
  arrange(plate_stage, era, location)

write_csv(
  neighbor_summary,
  file.path(output_dir, "plate_neighbor_relatedness_histogram_summary.csv")
)

write_csv(
  location_era_summary,
  file.path(
    output_dir,
    "plate_neighbor_relatedness_summary_by_location_era.csv"
  )
)

#### HISTOGRAM 1: ALL OBSERVED NEIGHBORING PAIRS ####
all_pairs_plot <- ggplot(
  neighbor_data,
  aes(x = relatedness, fill = plate_stage)
) +
  geom_histogram(
    binwidth = histogram_binwidth,
    boundary = 0,
    color = "white",
    linewidth = 0.25,
    alpha = 0.9
  ) +
  facet_wrap(~plate_stage, ncol = 1, scales = "free_y") +
  scale_fill_brewer(palette = "Dark2", guide = "none") +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.125, 0.25, 0.5, 0.75, 1)
  ) +
  labs(
    title = "Relatedness of All Physically Neighboring Plate-Well Pairs",
    subtitle = paste0(
      "Bin width = ",
      histogram_binwidth,
      "; dashed and dotted lines mark relatedness thresholds"
    ),
    x = "NGSremix relatedness",
    y = "Number of neighboring pairs"
  ) +
  white_plot_theme()

all_pairs_plot <- add_threshold_lines(all_pairs_plot)

ggsave(
  filename = file.path(
    output_dir,
    "all_plate_neighbor_relatedness_histograms.png"
  ),
  plot = all_pairs_plot,
  width = 10,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### HISTOGRAM 2: SAME ERA AND LOCATION ONLY ####
controlled_plot <- ggplot(
  same_location_era_data,
  aes(x = relatedness, fill = plate_stage)
) +
  geom_histogram(
    binwidth = histogram_binwidth,
    boundary = 0,
    color = "white",
    linewidth = 0.25,
    alpha = 0.9
  ) +
  facet_wrap(~plate_stage, ncol = 1, scales = "free_y") +
  scale_fill_brewer(palette = "Dark2", guide = "none") +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.125, 0.25, 0.5, 0.75, 1)
  ) +
  labs(
    title = "Neighboring-Pair Relatedness Within the Same Era and Location",
    subtitle = paste0(
      "Population-controlled comparison; bin width = ",
      histogram_binwidth
    ),
    x = "NGSremix relatedness",
    y = "Number of neighboring pairs"
  ) +
  white_plot_theme()

controlled_plot <- add_threshold_lines(controlled_plot)

ggsave(
  filename = file.path(
    output_dir,
    "same_location_era_plate_neighbor_relatedness_histograms.png"
  ),
  plot = controlled_plot,
  width = 10,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### HISTOGRAM 3: ERA-LOCATION FACETS WITHIN EACH PLATE STAGE ####
location_era_plot <- ggplot(
  same_location_era_data,
  aes(x = relatedness, fill = era)
) +
  geom_histogram(
    binwidth = histogram_binwidth,
    boundary = 0,
    color = "white",
    linewidth = 0.2,
    alpha = 0.9
  ) +
  facet_grid(
    rows = vars(plate_stage),
    cols = vars(location_era),
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      historical = "#D95F02",
      contemporary = "#1B9E77"
    ),
    labels = c(
      historical = "Historical",
      contemporary = "Contemporary"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  labs(
    title = "Neighboring-Pair Relatedness by Plate Stage, Era, and Location",
    subtitle = "Only pairs whose two specimens share the same era and location",
    x = "NGSremix relatedness",
    y = "Number of neighboring pairs",
    fill = "Era"
  ) +
  white_plot_theme() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text.x = element_text(size = 8)
  )

location_era_plot <- add_threshold_lines(location_era_plot)

n_location_era <- n_distinct(same_location_era_data$location_era)

ggsave(
  filename = file.path(
    output_dir,
    "plate_neighbor_relatedness_histograms_by_location_era.png"
  ),
  plot = location_era_plot,
  width = max(12, n_location_era * 2.1),
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white"
)

#### EXPORT PLOTTED PAIR DATA ####
write_csv(
  neighbor_data,
  file.path(output_dir, "plate_neighbor_relatedness_plotted_pairs.csv")
)

#### CONSOLE SUMMARY ####
message("\nPlate-neighbor relatedness histograms completed.")
message("Outputs written to: ", output_dir)
message("\nNeighboring-pair counts by plate stage:")
print(neighbor_summary)
