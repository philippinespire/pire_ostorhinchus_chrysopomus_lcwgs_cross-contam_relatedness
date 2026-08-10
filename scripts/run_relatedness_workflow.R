#!/usr/bin/env Rscript

#### USER SETTINGS AND COMMAND-LINE OPTIONS ####

args <- commandArgs(trailingOnly = TRUE)

if ("--help" %in% args) {
  cat(
    paste0(
      "Usage: Rscript scripts/run_relatedness_workflow.R [--profile=PROFILE]\n\n",
      "Profiles:\n",
      "  preferred  Run the complete preferred workflow (default).\n",
      "  core       Build metadata and pairwise relatedness only.\n",
      "  integrity  Run identifier and file-integrity checks only.\n",
      "  full       Run the preferred workflow plus pooled sensitivity analyses.\n"
    )
  )
  quit(status = 0)
}

profile_args <- grep("^--profile=", args, value = TRUE)

if (length(profile_args) > 1) {
  stop("Supply only one --profile option.", call. = FALSE)
}

profile <- if (length(profile_args) == 0) {
  "preferred"
} else {
  sub("^--profile=", "", profile_args)
}

valid_profiles <- c("preferred", "core", "integrity", "full")

if (!profile %in% valid_profiles) {
  stop(
    "Unknown profile: ", profile,
    ". Choose preferred, core, integrity, or full.",
    call. = FALSE
  )
}

unknown_args <- setdiff(args, c(profile_args, "--help"))

if (length(unknown_args) > 0) {
  stop("Unknown option(s): ", paste(unknown_args, collapse = ", "), call. = FALSE)
}

#### PRE-FLIGHT CHECKS ####

if (!file.exists("README.md") || !dir.exists("scripts") || !dir.exists("data")) {
  stop(
    "Run this command from the repository root, not from inside scripts/.",
    call. = FALSE
  )
}

required_packages <- c("tidyverse", "readxl", "janitor")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the missing R package(s) before running the workflow: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

#### WORKFLOW DEFINITIONS ####

core_scripts <- c(
  "scripts/01_build_relatedness_metadata_table.R",
  "scripts/02_calculate_relatedness_metrics.R"
)

preferred_analysis_scripts <- c(
  "scripts/03_tissue_subsampling_relatedness_location_era_stratified.R",
  "scripts/04_extraction_order_relatedness_location_era_stratified.R",
  "scripts/05_extraction_plate_relatedness_location_era_stratified.R",
  "scripts/04_extraction_plate_tube_stuffer_2d_adjacency.R",
  "scripts/06_library_plate_relatedness_location_era_stratified.R",
  "scripts/07_dilution_plate_relatedness_adjacency.R"
)

integrity_scripts <- c(
  "scripts/08_index_integrity_checks_updated_for_relatedness.R",
  "scripts/09_seq_name_integrity_checks_updated_for_relatedness.R",
  "scripts/10_decode_file_checks_updated_for_relatedness.R",
  "scripts/11_generode_symlink_checks_updated_for_relatedness.R"
)

synthesis_and_context_scripts <- c(
  "scripts/12_contamination_evidence_summary_location_era_integrated.R",
  "scripts/13_historical_vs_contemporary_relatedness.R",
  "scripts/14_plate_neighbor_relatedness_histograms.R"
)

pooled_sensitivity_scripts <- c(
  "scripts/03_tissue_subsampling_relatedness_tests.R",
  "scripts/04_extraction_order_relatedness_tests.R",
  "scripts/05_extraction_plate_adjacency_relatedness.R",
  "scripts/06_library_plate_relatedness_adjacency.R",
  "scripts/12_contamination_evidence_summary_updated_for_relatedness.R"
)

scripts_to_run <- switch(
  profile,
  core = core_scripts,
  integrity = integrity_scripts,
  preferred = c(
    core_scripts,
    preferred_analysis_scripts,
    integrity_scripts,
    synthesis_and_context_scripts
  ),
  full = c(
    core_scripts,
    preferred_analysis_scripts,
    integrity_scripts,
    synthesis_and_context_scripts,
    pooled_sensitivity_scripts
  )
)

missing_scripts <- scripts_to_run[!file.exists(scripts_to_run)]

if (length(missing_scripts) > 0) {
  stop(
    "Workflow script(s) not found: ",
    paste(missing_scripts, collapse = ", "),
    call. = FALSE
  )
}

#### EXECUTION ####

cat("Running the '", profile, "' relatedness workflow.\n", sep = "")
cat("Scripts to run: ", length(scripts_to_run), "\n\n", sep = "")

for (index in seq_along(scripts_to_run)) {
  script <- scripts_to_run[[index]]
  cat("[", index, "/", length(scripts_to_run), "] ", script, "\n", sep = "")

  script_environment <- new.env(parent = globalenv())
  sys.source(script, envir = script_environment)

  cat("Completed: ", script, "\n\n", sep = "")
}

cat("Workflow complete. See RESULTS.md and output/README.md for interpretation.\n")
