############################################################
## 13_historical_vs_contemporary_relatedness.R
## Test whether within-collection relatedness is higher in
## contemporary than historical collections while accounting
## for location and NGSremix ancestry affiliation.
############################################################

library(tidyverse)

set.seed(123)

n_permutations <- 10000
primary_location <- "TUM"
primary_cluster <- "K2"
comparison_locations <- c("CAT", "TUM")

metadata_path <-
  "output/relatedness/relatedness_master_metadata.csv"
relatedness_path <- "data/ngsRemix/ngsremix_fixed_k3"
ancestry_path <- "data/ngsRemix/ngsremix_fixed_k3.anccoef"
output_dir <- "output/TODO-13"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clean_text <- function(x) {
  x <- str_squish(as.character(x))
  na_if(x, "")
}

first_nonmissing <- function(x) {
  x <- clean_text(x)
  valid <- x[!is.na(x)]
  if (length(valid) == 0) NA_character_ else valid[1]
}

permutation_summary <- function(null_values, observed_value) {
  valid <- null_values[is.finite(null_values)]
  null_mean <- mean(valid)

  tibble(
    permutation_mean = null_mean,
    permutation_sd = sd(valid),
    permutation_lower_95 = unname(quantile(valid, 0.025)),
    permutation_upper_95 = unname(quantile(valid, 0.975)),
    enrichment_p_value =
      (sum(valid >= observed_value) + 1) / (length(valid) + 1),
    two_sided_p_value =
      (
        sum(
          abs(valid - null_mean) >=
            abs(observed_value - null_mean)
        ) + 1
      ) / (length(valid) + 1)
  )
}

############################################################
## Individual metadata and era/location assignment
############################################################

metadata_raw <- read_csv(
  metadata_path,
  col_types = cols(.default = col_character())
) %>%
  mutate(index = as.integer(index))

metadata_conflicts <- metadata_raw %>%
  filter(!is.na(index)) %>%
  group_by(index) %>%
  summarise(
    n_individual_keys = n_distinct(
      individual_key[!is.na(individual_key)]
    ),
    n_individual_ids = n_distinct(
      individual_id[!is.na(individual_id)]
    ),
    .groups = "drop"
  ) %>%
  filter(n_individual_keys > 1 | n_individual_ids > 1)

if (nrow(metadata_conflicts) > 0) {
  stop("Metadata indices map to conflicting individual identifiers.")
}

individual_metadata <- metadata_raw %>%
  filter(!is.na(index)) %>%
  group_by(index) %>%
  summarise(
    individual_id = first_nonmissing(individual_id),
    individual_key = first_nonmissing(individual_key),
    .groups = "drop"
  ) %>%
  mutate(
    identifier_match = str_match(
      individual_id,
      regex("^Och-([AC])(Can|Cat|Tum|Bur)_", ignore_case = TRUE)
    ),
    era_code = str_to_upper(identifier_match[, 2]),
    era = case_when(
      era_code == "A" ~ "historical",
      era_code == "C" ~ "contemporary",
      TRUE ~ NA_character_
    ),
    location = str_to_upper(identifier_match[, 3])
  ) %>%
  select(-identifier_match, -era_code) %>%
  arrange(index)

if (
  nrow(individual_metadata) != 278 ||
    anyDuplicated(individual_metadata$index) > 0 ||
    any(is.na(individual_metadata$era)) ||
    any(is.na(individual_metadata$location))
) {
  stop("Expected 278 uniquely mapped individuals with era and location.")
}

############################################################
## NGSremix paired-ancestry coefficients
############################################################

ancestry <- read_table(
  ancestry_path,
  show_col_types = FALSE
) %>%
  # NGSremix writes unordered K = 3 states in upper-triangle order:
  # 11, 12, 13, 22, 23, 33.
  separate(
    paired_est,
    into = c("p11", "p12", "p13", "p22", "p23", "p33"),
    sep = ",",
    convert = TRUE,
    remove = FALSE
  ) %>%
  transmute(
    index = as.integer(ind),
    paired_est,
    q1 = p11 + 0.5 * (p12 + p13),
    q2 = p22 + 0.5 * (p12 + p23),
    q3 = p33 + 0.5 * (p13 + p23)
  )

ancestry$ancestry_cluster <- paste0(
  "K",
  max.col(
    as.matrix(ancestry %>% select(q1, q2, q3)),
    ties.method = "first"
  )
)

if (
  nrow(ancestry) != 278 ||
    anyDuplicated(ancestry$index) > 0 ||
    any(abs(ancestry$q1 + ancestry$q2 + ancestry$q3 - 1) > 0.001)
) {
  stop("NGSremix ancestry coefficients failed validation.")
}

individuals <- individual_metadata %>%
  left_join(ancestry, by = "index")

if (any(is.na(individuals$ancestry_cluster))) {
  stop("Some individuals are missing ancestry assignments.")
}

############################################################
## Pairwise relatedness and pair annotations
############################################################

relatedness_raw <- read_tsv(
  relatedness_path,
  show_col_types = FALSE
) %>%
  mutate(
    ind1 = as.integer(ind1),
    ind2 = as.integer(ind2),
    relatedness = 0.5 * k1 + k2
  )

if (
  nrow(relatedness_raw) != choose(nrow(individuals), 2) ||
  any(relatedness_raw$ind1 == relatedness_raw$ind2) ||
    anyDuplicated(relatedness_raw %>% select(ind1, ind2)) > 0 ||
    any(!relatedness_raw$ind1 %in% individuals$index) ||
    any(!relatedness_raw$ind2 %in% individuals$index)
) {
  stop("Pairwise NGSremix indices failed validation.")
}

individual_side1 <- individuals %>%
  transmute(
    ind1 = index,
    individual1 = individual_id,
    individual_key1 = individual_key,
    era1 = era,
    location1 = location,
    ancestry_cluster1 = ancestry_cluster,
    q1_1 = q1,
    q2_1 = q2,
    q3_1 = q3
  )

individual_side2 <- individuals %>%
  transmute(
    ind2 = index,
    individual2 = individual_id,
    individual_key2 = individual_key,
    era2 = era,
    location2 = location,
    ancestry_cluster2 = ancestry_cluster,
    q1_2 = q1,
    q2_2 = q2,
    q3_2 = q3
  )

pairs <- relatedness_raw %>%
  select(ind1, ind2, k0, k1, k2, nIter, relatedness) %>%
  left_join(individual_side1, by = "ind1") %>%
  left_join(individual_side2, by = "ind2") %>%
  mutate(
    same_location = location1 == location2,
    same_era = era1 == era2,
    same_ancestry_cluster =
      ancestry_cluster1 == ancestry_cluster2,
    pair_era = case_when(
      era1 == "contemporary" & era2 == "contemporary" ~
        "contemporary",
      era1 == "historical" & era2 == "historical" ~
        "historical",
      TRUE ~ "cross-era"
    ),
    ancestry_distance = 0.5 * (
      abs(q1_1 - q1_2) +
        abs(q2_1 - q2_2) +
        abs(q3_1 - q3_2)
    ),
    ancestry_similarity = 1 - ancestry_distance
  )

if (
  any(is.na(pairs$era1)) ||
    any(is.na(pairs$era2)) ||
    any(is.na(pairs$ancestry_distance))
) {
  stop("Pair annotations contain missing era, location, or ancestry data.")
}

############################################################
## Descriptive era/location and ancestry-overlap summaries
############################################################

individual_counts <- individuals %>%
  count(location, era, name = "n_individuals")

within_collection_pairs <- pairs %>%
  filter(same_location, same_era) %>%
  mutate(location = location1, era = era1)

within_collection_summary <- within_collection_pairs %>%
  group_by(location, era) %>%
  summarise(
    n_pairs = n(),
    mean_relatedness = mean(relatedness),
    median_relatedness = median(relatedness),
    sd_relatedness = sd(relatedness),
    mean_ancestry_similarity = mean(ancestry_similarity),
    .groups = "drop"
  ) %>%
  left_join(individual_counts, by = c("location", "era")) %>%
  select(
    location,
    era,
    n_individuals,
    n_pairs,
    mean_relatedness,
    median_relatedness,
    sd_relatedness,
    mean_ancestry_similarity
  ) %>%
  arrange(location, era)

population_overlap <- individuals %>%
  count(location, ancestry_cluster, era, name = "n_individuals") %>%
  complete(
    location,
    ancestry_cluster,
    era = c("historical", "contemporary"),
    fill = list(n_individuals = 0)
  ) %>%
  group_by(location, ancestry_cluster) %>%
  mutate(
    both_eras_present =
      all(c("historical", "contemporary") %in% era[n_individuals > 0])
  ) %>%
  ungroup() %>%
  arrange(location, ancestry_cluster, era)

############################################################
## Primary analysis: overlapping TUM K2 population
############################################################

primary_individuals <- individuals %>%
  filter(
    location == primary_location,
    ancestry_cluster == primary_cluster
  ) %>%
  arrange(index)

primary_pairs <- pairs %>%
  filter(
    location1 == primary_location,
    location2 == primary_location,
    ancestry_cluster1 == primary_cluster,
    ancestry_cluster2 == primary_cluster
  )

expected_primary_pairs <-
  choose(nrow(primary_individuals), 2)

if (nrow(primary_pairs) != expected_primary_pairs) {
  stop("Primary TUM K2 pair matrix is incomplete.")
}

primary_ancestry_model <- lm(
  relatedness ~ ancestry_distance + I(ancestry_distance^2),
  data = primary_pairs
)

primary_pairs <- primary_pairs %>%
  mutate(
    ancestry_adjusted_relatedness = residuals(primary_ancestry_model),
    primary_position1 = match(ind1, primary_individuals$index),
    primary_position2 = match(ind2, primary_individuals$index)
  )

primary_labels <- primary_individuals$era

calculate_primary_effect <- function(labels, outcome) {
  label1 <- labels[primary_pairs$primary_position1]
  label2 <- labels[primary_pairs$primary_position2]
  contemporary_pairs <-
    label1 == "contemporary" & label2 == "contemporary"
  historical_pairs <-
    label1 == "historical" & label2 == "historical"

  mean(outcome[contemporary_pairs]) -
    mean(outcome[historical_pairs])
}

observed_primary_adjusted <- calculate_primary_effect(
  primary_labels,
  primary_pairs$ancestry_adjusted_relatedness
)

observed_primary_raw <- calculate_primary_effect(
  primary_labels,
  primary_pairs$relatedness
)

primary_null <- map_dbl(
  seq_len(n_permutations),
  ~ calculate_primary_effect(
    sample(primary_labels, replace = FALSE),
    primary_pairs$ancestry_adjusted_relatedness
  )
)

primary_test <- permutation_summary(
  primary_null,
  observed_primary_adjusted
) %>%
  mutate(
    analysis_role = "primary",
    scope = paste(primary_location, primary_cluster, sep = " | "),
    test_statistic =
      "contemporary minus historical mean ancestry-adjusted relatedness",
    ancestry_adjustment =
      "quadratic ancestry-distance residual within TUM K2",
    n_individuals = nrow(primary_individuals),
    n_contemporary = sum(primary_labels == "contemporary"),
    n_historical = sum(primary_labels == "historical"),
    n_pairs_total = nrow(primary_pairs),
    n_contemporary_pairs = choose(n_contemporary, 2),
    n_historical_pairs = choose(n_historical, 2),
    contemporary_mean_relatedness = mean(
      primary_pairs$relatedness[
        primary_pairs$era1 == "contemporary" &
          primary_pairs$era2 == "contemporary"
      ]
    ),
    historical_mean_relatedness = mean(
      primary_pairs$relatedness[
        primary_pairs$era1 == "historical" &
          primary_pairs$era2 == "historical"
      ]
    ),
    observed_raw_difference = observed_primary_raw,
    observed_adjusted_difference = observed_primary_adjusted,
    n_permutations = n_permutations,
    seed = 123,
    .before = 1
  )

primary_permutations <- tibble(
  permutation = seq_len(n_permutations),
  contemporary_minus_historical_adjusted = primary_null
)

############################################################
## Sensitivity analysis: CAT and TUM with continuous ancestry
############################################################

sensitivity_individuals <- individuals %>%
  filter(location %in% comparison_locations) %>%
  arrange(index)

sensitivity_pairs <- pairs %>%
  filter(
    same_location,
    location1 %in% comparison_locations
  ) %>%
  mutate(
    sensitivity_position1 =
      match(ind1, sensitivity_individuals$index),
    sensitivity_position2 =
      match(ind2, sensitivity_individuals$index)
  )

sensitivity_labels <- sensitivity_individuals$era
sensitivity_locations <- sensitivity_individuals$location

fixed_design <- model.matrix(
  ~ location1 + ancestry_distance + I(ancestry_distance^2),
  data = sensitivity_pairs
)

fixed_qr <- qr(fixed_design)
outcome_residual <- qr.resid(fixed_qr, sensitivity_pairs$relatedness)

calculate_sensitivity_effect <- function(labels) {
  label1 <- labels[sensitivity_pairs$sensitivity_position1]
  label2 <- labels[sensitivity_pairs$sensitivity_position2]

  cross_era <- as.numeric(label1 != label2)
  both_contemporary <- as.numeric(
    label1 == "contemporary" & label2 == "contemporary"
  )

  cross_residual <- qr.resid(fixed_qr, cross_era)
  contemporary_residual <- qr.resid(
    fixed_qr,
    both_contemporary
  )

  era_design <- cbind(cross_residual, contemporary_residual)
  coefficients <- qr.solve(
    crossprod(era_design),
    crossprod(era_design, outcome_residual)
  )

  unname(coefficients[2])
}

permute_labels_within_location <- function(labels, locations) {
  permuted <- labels
  for (current_location in unique(locations)) {
    current <- which(locations == current_location)
    permuted[current] <- sample(labels[current], replace = FALSE)
  }
  permuted
}

observed_sensitivity <- calculate_sensitivity_effect(
  sensitivity_labels
)

observed_model_check <- lm(
  relatedness ~
    relevel(factor(pair_era), ref = "historical") +
    location1 +
    ancestry_distance +
    I(ancestry_distance^2),
  data = sensitivity_pairs
)

observed_model_coefficient <- unname(
  coef(observed_model_check)[
    "relevel(factor(pair_era), ref = \"historical\")contemporary"
  ]
)

if (
  !is.finite(observed_model_coefficient) ||
    abs(observed_sensitivity - observed_model_coefficient) > 1e-10
) {
  stop("Sensitivity coefficient failed the direct-model check.")
}

sensitivity_null <- map_dbl(
  seq_len(n_permutations),
  ~ calculate_sensitivity_effect(
    permute_labels_within_location(
      sensitivity_labels,
      sensitivity_locations
    )
  )
)

sensitivity_test <- permutation_summary(
  sensitivity_null,
  observed_sensitivity
) %>%
  mutate(
    analysis_role = "sensitivity",
    scope = "CAT and TUM",
    test_statistic =
      "pair-regression coefficient for both contemporary versus both historical",
    ancestry_adjustment =
      "quadratic ancestry distance plus location fixed effect",
    interpretation = paste(
      "Model-dependent because ancestry affiliation and era have",
      "limited overlap, especially at CAT"
    ),
    n_individuals = nrow(sensitivity_individuals),
    n_pairs_total = nrow(sensitivity_pairs),
    observed_adjusted_difference = observed_sensitivity,
    n_permutations = n_permutations,
    seed = 123,
    .before = 1
  )

sensitivity_permutations <- tibble(
  permutation = seq_len(n_permutations),
  adjusted_contemporary_coefficient = sensitivity_null
)

############################################################
## Export tables
############################################################

write_csv(
  individuals,
  file.path(output_dir, "individual_era_location_ancestry.csv")
)

write_csv(
  population_overlap,
  file.path(output_dir, "population_overlap_diagnostics.csv")
)

write_csv(
  within_collection_summary,
  file.path(
    output_dir,
    "within_collection_relatedness_summary.csv"
  )
)

write_csv(
  primary_test,
  file.path(output_dir, "historical_contemporary_primary_test.csv")
)

write_csv(
  primary_permutations,
  file.path(
    output_dir,
    "historical_contemporary_primary_permutations.csv"
  )
)

write_csv(
  sensitivity_test,
  file.path(
    output_dir,
    "historical_contemporary_sensitivity_test.csv"
  )
)

write_csv(
  sensitivity_permutations,
  file.path(
    output_dir,
    "historical_contemporary_sensitivity_permutations.csv"
  )
)

write_csv(
  sensitivity_pairs %>%
    select(
      ind1,
      ind2,
      individual1,
      individual2,
      era1,
      era2,
      location = location1,
      ancestry_cluster1,
      ancestry_cluster2,
      ancestry_distance,
      relatedness
    ),
  file.path(output_dir, "historical_contemporary_analysis_pairs.csv")
)

############################################################
## Figures
############################################################

era_colors <- c(
  historical = "#2C7FB8",
  contemporary = "#D95F0E"
)

comparison_plot <- within_collection_pairs %>%
  mutate(
    location = factor(location, levels = c("BUR", "CAT", "TUM", "CAN")),
    era = factor(era, levels = c("historical", "contemporary"))
  ) %>%
  ggplot(aes(x = era, y = relatedness, fill = era)) +
  geom_violin(
    trim = TRUE,
    scale = "width",
    alpha = 0.55,
    color = NA
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 2.8,
    fill = "white"
  ) +
  facet_wrap(~location, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = era_colors, drop = FALSE) +
  labs(
    title = "Within-Collection Relatedness by Era and Location",
    subtitle = paste(
      "CAT and TUM contain both eras; BUR and CAN are descriptive",
      "single-era locations"
    ),
    x = NULL,
    y = "NGSremix relatedness",
    fill = "Era",
    caption = paste(
      "Pair distributions are descriptive; permutation inference is",
      "performed by reassigning individual era labels, not by treating",
      "pairs as independent."
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  file.path(
    output_dir,
    "historical_contemporary_relatedness_by_location.png"
  ),
  comparison_plot,
  width = 12,
  height = 6.5,
  dpi = 300
)

overlap_plot <- population_overlap %>%
  mutate(
    era = factor(era, levels = c("historical", "contemporary")),
    ancestry_cluster = factor(
      ancestry_cluster,
      levels = c("K1", "K2", "K3")
    )
  ) %>%
  ggplot(
    aes(x = era, y = n_individuals, fill = ancestry_cluster)
  ) +
  geom_col(width = 0.72) +
  facet_wrap(~location, nrow = 1, scales = "free_x") +
  scale_fill_brewer(palette = "Set2", drop = FALSE) +
  labs(
    title = "Era and NGSremix Ancestry Affiliation",
    subtitle = paste(
      "TUM K2 is the only location-by-cluster group represented in",
      "both eras"
    ),
    x = NULL,
    y = "Individuals",
    fill = "Dominant ancestry cluster"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  file.path(output_dir, "era_ancestry_overlap.png"),
  overlap_plot,
  width = 12,
  height = 6,
  dpi = 300
)

primary_null_plot <- ggplot(
  primary_permutations,
  aes(x = contemporary_minus_historical_adjusted)
) +
  geom_histogram(
    bins = 50,
    fill = "#9ECAE1",
    color = "white"
  ) +
  geom_vline(
    xintercept = observed_primary_adjusted,
    color = "#CB181D",
    linewidth = 1.1
  ) +
  labs(
    title = "Primary TUM K2 Era-Label Permutation Test",
    subtitle = paste(
      "Red line is the observed contemporary-minus-historical",
      "ancestry-adjusted difference"
    ),
    x = "Contemporary minus historical adjusted relatedness",
    y = "Permutations"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  file.path(
    output_dir,
    "historical_contemporary_primary_permutation.png"
  ),
  primary_null_plot,
  width = 9,
  height = 6,
  dpi = 300
)

message("\nHistorical-versus-contemporary analysis complete.")
message(
  "Primary scope: ",
  primary_location,
  " | ",
  primary_cluster
)
message(
  "Primary adjusted difference: ",
  signif(observed_primary_adjusted, 5)
)
message(
  "Primary one-sided permutation p-value: ",
  signif(primary_test$enrichment_p_value, 5)
)
message(
  "CAT/TUM adjusted sensitivity coefficient: ",
  signif(observed_sensitivity, 5)
)
message(
  "Sensitivity one-sided permutation p-value: ",
  signif(sensitivity_test$enrichment_p_value, 5)
)
