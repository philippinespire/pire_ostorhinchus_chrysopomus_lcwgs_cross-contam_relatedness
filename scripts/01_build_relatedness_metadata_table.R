############################################################
## 01_build_relatedness_metadata_table.R
## Build master metadata table for NGSremix relatedness
## and cross-contamination analyses
############################################################

library(tidyverse)
library(readxl)
library(janitor)

relatedness_dir <- file.path("output", "relatedness")
dir.create(relatedness_dir, showWarnings = FALSE, recursive = TRUE)

############################################################
## Read bam list
############################################################

bamlist <-
  read_tsv(
    "data/ngsRemix/bam_list_all_fullpath.txt",
    col_names = FALSE
  ) %>%
  rename(path = X1) %>%
  mutate(
    sample = basename(path),
    sample = str_remove(sample, "\\..*"),
    index = row_number(),
    individual_id =
      sample %>%
      str_replace("Och", "Och-") %>%
      str_replace("\\-([AC]...)", "-\\1_"),
    individual_key =
      individual_id %>%
      str_remove("Och-") %>%
      str_replace_all("[-_]", "")
  )

############################################################
## Read extraction spreadsheet
############################################################

extractions <-
  read_excel("data/och_extractions_only.xlsx") %>%
  clean_names() %>%
  mutate(
    individual_key =
      individual_id %>%
      str_remove("Och-") %>%
      str_replace_all("[-_]", ""),
    
    well_extraction =
      paste0(
        elution1_plate_row,
        stringr::str_pad(
          elution1_plate_column,
          2,
          pad = "0"
        )
      )
  )

############################################################
## Read library spreadsheet
############################################################

libraries <-
  read_excel(
    "data/Och_SSLibrariesforCapture_metadata.xlsx"
  ) %>%
  clean_names() %>%
  mutate(
    
    individual_key =
      individual_id %>%
      str_remove("Och-") %>%
      str_replace_all("[-_]", ""),
    
    well_library =
      paste0(
        library_plate_row,
        stringr::str_pad(
          library_plate_col,
          2,
          pad = "0"
        )
      ),
    
    well_dilution =
      paste0(
        dilution_plate_row,
        stringr::str_pad(
          dilution_plate_col,
          2,
          pad = "0"
        )
      )
  )

############################################################
## Join everything together
############################################################

metadata <-
  
  bamlist %>%
  
  left_join(
    
    extractions %>%
      
      select(
        
        individual_key,
        
        tissue_id,
        
        extraction_id,
        
        date_subsampling,
        
        subsampler,
        
        tube_stuffer,
        
        date_extracting,
        
        extractor,
        
        plateid,
        
        well_extraction,
        
        notes
        
      ),
    
    by = "individual_key"
    
  ) %>%
  
  left_join(
    
    libraries %>%
      
      select(
        
        individual_key,
        
        library_id,
        
        library_plate,
        
        well_library,
        
        person_who_made_library,
        
        date_of_library_construction,
        
        dilution_plate,
        
        well_dilution,
        
        sequence_name,
        
        full_seq_decode
        
      ),
    
    by = "individual_key"
    
  )

############################################################
## Save
############################################################

write_csv(
  metadata,
  file.path(relatedness_dir, "relatedness_master_metadata.csv")
)

cat("\nSaved:\n")
cat(file.path(relatedness_dir, "relatedness_master_metadata.csv"), "\n")
cat("\nRows:", nrow(metadata), "\n")
cat("Columns:", ncol(metadata), "\n")
