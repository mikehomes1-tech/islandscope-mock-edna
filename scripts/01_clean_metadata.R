# ==============================================================================
# Script: 01_clean_metadata.R
# Purpose: Standardize shoreline eDNA field metadata and generate a QA/QC log
# Input:  data_raw/raw_sample_metadata.csv
# Output: data_clean/clean_sample_metadata.csv
#         data_clean/metadata_qa_summary.csv
# ==============================================================================

library(tidyverse)
library(janitor)

# 1. Load raw metadata as character first to prevent silent parsing errors
raw_meta <- read_csv(
  "data_raw/raw_sample_metadata.csv",
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) |>
  clean_names()

n_raw_rows <- nrow(raw_meta)

# 2. Identify duplicate sample IDs prior to deduplication
duplicate_ids <- raw_meta |>
  count(sample_id) |>
  filter(n > 1) |>
  pull(sample_id)

# 3. Deduplicate, standardize fields, and apply automated QA/QC flags
clean_meta <- raw_meta |>
  distinct() |>
  mutate(
    sample_id = str_squish(sample_id),
    kit_id = str_squish(kit_id),
    site_name = str_to_title(str_squish(site_name)),
    collection_date = as.Date(
      parse_date_time(collection_date, orders = c("ymd", "mdy"))
    ),
    lat = as.numeric(lat),
    lon = as.numeric(lon),
    volume_filtered_ml = parse_number(volume_filtered_ml),
    sample_type = if_else(
      str_detect(sample_id, "BLK") | site_name == "Field Blank",
      "Negative Control",
      "Field Sample"
    ),
    qa_flag = case_when(
      sample_type == "Negative Control" ~ "Control (Exclude from Richness)",
      is.na(volume_filtered_ml)         ~ "Flag: Missing Filter Volume",
      volume_filtered_ml < 750          ~ "Flag: Low Volume (<750 mL)",
      is.na(lat) | is.na(lon)           ~ "Flag: Missing Coordinates",
      TRUE                              ~ "Pass"
    )
  ) |>
  arrange(sample_type, site_name, sample_id)

# 4. Build a transparent QA/QC audit table for downstream reporting
qa_summary <- tibble(
  qa_metric = c(
    "Raw metadata rows imported",
    "Exact duplicate rows removed",
    "Duplicate sample IDs detected",
    "Total unique samples retained",
    "Field samples",
    "Negative control blanks",
    "Field samples passing all checks",
    "Field samples flagged for review"
  ),
  value = c(
    as.character(n_raw_rows),
    as.character(n_raw_rows - nrow(clean_meta)),
    if_else(length(duplicate_ids) > 0, paste(duplicate_ids, collapse = ", "), "None"),
    as.character(nrow(clean_meta)),
    as.character(sum(clean_meta$sample_type == "Field Sample")),
    as.character(sum(clean_meta$sample_type == "Negative Control")),
    as.character(sum(clean_meta$qa_flag == "Pass")),
    as.character(sum(str_starts(clean_meta$qa_flag, "Flag:")))
  )
)

# 5. Export clean outputs
write_csv(clean_meta, "data_clean/clean_sample_metadata.csv")
write_csv(qa_summary, "data_clean/metadata_qa_summary.csv")

# 6. Print verification tables to Console
cat("\n--- METADATA QA/QC AUDIT SUMMARY ---\n")
print(qa_summary, n = Inf)

cat("\n--- CLEANED METADATA PREVIEW ---\n")
clean_meta |>
  select(sample_id, site_name, collection_date, volume_filtered_ml, qa_flag) |>
  print(n = Inf)