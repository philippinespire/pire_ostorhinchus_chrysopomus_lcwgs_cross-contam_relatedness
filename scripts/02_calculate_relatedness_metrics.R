############################################################
## 02_calculate_relatedness_metrics.R
## Calculate NGSremix relatedness and kinship metrics
############################################################

library(tidyverse)

relatedness_dir <- file.path("output", "relatedness")
dir.create(relatedness_dir, showWarnings = FALSE, recursive = TRUE)

############################################################
## Load metadata
############################################################

metadata <-
  read_csv(
    file.path(relatedness_dir, "relatedness_master_metadata.csv"),
    show_col_types = FALSE
  )


############################################################
## Load NGSremix results
############################################################

ngsremix <-
  read_table(
    "data/ngsRemix/ngsremix_fixed_k3",
    show_col_types = FALSE
  )


############################################################
## Calculate relatedness metrics
############################################################

relatedness <-
  ngsremix %>%
  
  mutate(
    
    relatedness =
      (0.5 * k1) + k2,
    
    kinship =
      (0.25 * k1) + (0.5 * k2)
    
  )


############################################################
## Add individual names
############################################################

metadata_index <-
  metadata %>%
  select(
    index,
    sample,
    individual_id,
    individual_key
  )


relatedness <-
  
  relatedness %>%
  
  left_join(
    metadata_index,
    by = c("ind1" = "index")
  ) %>%
  
  rename(
    
    sample1 = sample,
    individual1 = individual_id,
    individual_key1 = individual_key
    
  ) %>%
  
  left_join(
    
    metadata_index,
    
    by = c("ind2" = "index")
    
  ) %>%
  
  rename(
    
    sample2 = sample,
    individual2 = individual_id,
    individual_key2 = individual_key
    
  )


############################################################
## Save output
############################################################

write_csv(
  relatedness,
  file.path(relatedness_dir, "ngsremix_relatedness_pairs.csv")
)


cat("\nSaved:\n")
cat(file.path(relatedness_dir, "ngsremix_relatedness_pairs.csv"), "\n")

cat("\nRows:")
cat(nrow(relatedness), "\n")

cat("\nColumns:")
cat(ncol(relatedness), "\n")

