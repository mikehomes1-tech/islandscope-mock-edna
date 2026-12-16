# ==============================================================================
# Script: 02_analyze_edna.R
# Purpose: Modular eDNA QC filtering, blank subtraction, conservation status
#          tagging, and community-facing visualization generation.
# Inputs:  data_clean/clean_sample_metadata.csv
#          data_raw/raw_edna_reads.csv
#          data_raw/species_status_lookup.csv
# Outputs: data_clean/edna_qc_log.csv
#          data_clean/site_biodiversity_summary.csv
#          data_clean/species_site_summary.csv
#          data_clean/priority_detections.csv
#          outputs/figures/fig1_richness_by_status.png
#          outputs/figures/fig2_detection_heatmap.png
# ==============================================================================

library(tidyverse)
library(scales)

# ------------------------------------------------------------------------------
# 1. REUSABLE CONFIGURATION BLOCK (Edit here to adapt script for a new island)
# ------------------------------------------------------------------------------
CONFIG <- list(
  island_name             = "Mock Channel Island",
  survey_period           = "October 2026",
  apply_blank_subtraction = TRUE,
  min_pct_match           = 97.0,
  min_reads               = 10,
  status_levels           = c("Invasive", "Threatened", "Endemic", "Native"),
  status_colors           = c(
    "Invasive"   = "#C0392B",
    "Threatened" = "#E67E22",
    "Endemic"    = "#7D3C98",
    "Native"     = "#1F7A8C"
  )
)

# ------------------------------------------------------------------------------
# 2. LOAD CLEAN METADATA, RAW READS, AND CONSERVATION LOOKUP
# ------------------------------------------------------------------------------
clean_meta     <- read_csv("data_clean/clean_sample_metadata.csv", show_col_types = FALSE)
raw_reads      <- read_csv("data_raw/raw_edna_reads.csv", show_col_types = FALSE)
species_lookup <- read_csv("data_raw/species_status_lookup.csv", show_col_types = FALSE)

reads_joined <- raw_reads |>
  left_join(clean_meta, by = "sample_id") |>
  left_join(species_lookup, by = "scientific_name")

# ------------------------------------------------------------------------------
# 3. NEGATIVE CONTROL BLANK SUBTRACTION & STEPWISE QC FILTERING
# ------------------------------------------------------------------------------
blank_max <- reads_joined |>
  filter(sample_type == "Negative Control") |>
  group_by(asv_id) |>
  summarise(max_blank_reads = max(reads, na.rm = TRUE), .groups = "drop")

step1_field <- reads_joined |>
  filter(sample_type == "Field Sample") |>
  left_join(blank_max, by = "asv_id") |>
  mutate(
    max_blank_reads = replace_na(max_blank_reads, 0),
    reads_adj = if (CONFIG$apply_blank_subtraction) {
      pmax(reads - max_blank_reads, 0)
    } else {
      reads
    }
  )

step2_no_contam <- step1_field |>
  filter(taxon_group != "Contaminant", coalesce(conservation_status, "") != "Contaminant")

step3_pct_match <- step2_no_contam |>
  filter(pct_match >= CONFIG$min_pct_match)

clean_detections <- step3_pct_match |>
  filter(reads_adj >= CONFIG$min_reads) |>
  mutate(
    conservation_status = factor(conservation_status, levels = CONFIG$status_levels)
  )

# Audit log tracking every filtering step
edna_qc_log <- tibble(
  filtering_step = c(
    "Raw ASV detection rows imported",
    "Field sample rows (excluding negative control blanks)",
    "After removing human/lab contaminants",
    paste0("After taxonomic confidence filter (>=", CONFIG$min_pct_match, "% match)"),
    paste0("After minimum read filter (>=", CONFIG$min_reads, " blank-adjusted reads)")
  ),
  rows_retained = c(
    nrow(raw_reads),
    nrow(step1_field),
    nrow(step2_no_contam),
    nrow(step3_pct_match),
    nrow(clean_detections)
  )
) |>
  mutate(rows_removed = replace_na(lag(rows_retained) - rows_retained, 0L))

# ------------------------------------------------------------------------------
# 4. BUILD SITE, SPECIES, AND PRIORITY ALERT SUMMARY TABLES
# ------------------------------------------------------------------------------
site_sample_counts <- clean_meta |>
  filter(sample_type == "Field Sample") |>
  group_by(site_name) |>
  summarise(
    n_site_samples   = n(),
    n_flagged_samples = sum(str_starts(qa_flag, "Flag:")),
    site_description = first(site_description),
    .groups = "drop"
  )

species_site_summary <- clean_detections |>
  group_by(
    site_name, scientific_name, common_name,
    taxon_group, conservation_status, iucn_status, realm
  ) |>
  summarise(
    n_replicates_detected = n_distinct(sample_id),
    total_reads_adj       = sum(reads_adj),
    mean_pct_match        = round(mean(pct_match), 1),
    .groups = "drop"
  ) |>
  left_join(site_sample_counts |> select(site_name, n_site_samples), by = "site_name") |>
  mutate(
    detection_ratio = paste0(n_replicates_detected, "/", n_site_samples),
    detection_pct   = round(100 * n_replicates_detected / n_site_samples, 0)
  )

site_biodiversity_summary <- species_site_summary |>
  group_by(site_name) |>
  summarise(
    total_species  = n_distinct(scientific_name),
    n_native       = sum(conservation_status == "Native"),
    n_endemic      = sum(conservation_status == "Endemic"),
    n_threatened   = sum(conservation_status == "Threatened"),
    n_invasive     = sum(conservation_status == "Invasive"),
    total_reads    = sum(total_reads_adj),
    .groups = "drop"
  ) |>
  left_join(site_sample_counts, by = "site_name") |>
  arrange(desc(total_species), n_invasive)

priority_detections <- species_site_summary |>
  filter(conservation_status %in% c("Invasive", "Threatened", "Endemic")) |>
  arrange(conservation_status, site_name, desc(n_replicates_detected))

# Export tables for Quarto reporting
write_csv(edna_qc_log, "data_clean/edna_qc_log.csv")
write_csv(site_biodiversity_summary, "data_clean/site_biodiversity_summary.csv")
write_csv(species_site_summary, "data_clean/species_site_summary.csv")
write_csv(priority_detections, "data_clean/priority_detections.csv")

# ------------------------------------------------------------------------------
# 5. FIGURE 1: SPECIES RICHNESS BY CONSERVATION STATUS ACROSS SITES
# ------------------------------------------------------------------------------
site_order <- site_biodiversity_summary$site_name

fig1_data <- species_site_summary |>
  count(site_name, conservation_status, name = "n_species") |>
  mutate(
    site_name = factor(site_name, levels = site_order),
    conservation_status = factor(conservation_status, levels = rev(CONFIG$status_levels))
  )

fig1 <- ggplot(fig1_data, aes(x = site_name, y = n_species, fill = conservation_status)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.6) +
  geom_text(
    aes(label = n_species),
    position = position_stack(vjust = 0.5),
    color = "white",
    fontface = "bold",
    size = 4.2
  ) +
  scale_fill_manual(
    values = CONFIG$status_colors,
    breaks = CONFIG$status_levels,
    name   = "Conservation Status"
  ) +
  scale_y_continuous(breaks = pretty_breaks(), expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = paste0("Shoreline Species Richness by Conservation Status — ", CONFIG$island_name),
    subtitle = paste0(
      "Unique species confirmed via eDNA (", CONFIG$survey_period,
      "; >=", CONFIG$min_reads, " blank-adjusted reads, >=", CONFIG$min_pct_match, "% match)"
    ),
    x        = NULL,
    y        = "Number of Unique Species Detected",
    caption  = "Source: Mock IslandScope Shoreline eDNA Survey | Excludes field blank and contaminant reads."
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title         = element_text(face = "bold", size = 14),
    plot.subtitle      = element_text(color = "grey35", size = 10.5, margin = margin(b = 12)),
    plot.caption       = element_text(color = "grey45", size = 9, margin = margin(t = 10)),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(face = "bold", size = 11),
    legend.position    = "top"
  )

ggsave(
  "outputs/figures/fig1_richness_by_status.png",
  plot = fig1, width = 8.5, height = 5.2, dpi = 300, bg = "white"
)

# ------------------------------------------------------------------------------
# 6. FIGURE 2: SPECIES DETECTION CONSISTENCY MATRIX (LAND-SEA & STATUS)
# ------------------------------------------------------------------------------
species_catalog <- species_site_summary |>
  distinct(scientific_name, common_name, conservation_status, realm)

fig2_data <- expand_grid(site_name = site_order, species_catalog) |>
  left_join(
    species_site_summary |> select(site_name, scientific_name, n_replicates_detected),
    by = c("site_name", "scientific_name")
  ) |>
  left_join(site_sample_counts |> select(site_name, n_site_samples), by = "site_name") |>
  mutate(
    n_replicates_detected = replace_na(n_replicates_detected, 0L),
    detect_label = if_else(
      n_replicates_detected > 0,
      paste0(n_replicates_detected, "/", n_site_samples),
      "—"
    ),
    species_label = if_else(
      realm == "Marine",
      common_name,
      paste0(common_name, " [", realm, "]")
    ),
    site_name = factor(site_name, levels = site_order),
    conservation_status = factor(conservation_status, levels = CONFIG$status_levels),
    detected_flag = n_replicates_detected > 0
  )

fig2 <- ggplot(fig2_data, aes(x = site_name, y = fct_rev(species_label))) +
  geom_tile(
    aes(fill = if_else(detected_flag, as.character(conservation_status), "Not Detected"),
        alpha = if_else(detected_flag, 0.35 + 0.65 * (n_replicates_detected / n_site_samples), 1)),
    color = "white",
    linewidth = 1.1
  ) +
  geom_text(
    aes(
      label = detect_label,
      color = if_else(detected_flag, "white", "grey60"),
      fontface = if_else(detected_flag, "bold", "plain")
    ),
    size = 3.8
  ) +
  facet_grid(conservation_status ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(
    values = c(CONFIG$status_colors, "Not Detected" = "#F2F4F4"),
    guide  = "none"
  ) +
  scale_alpha_identity() +
  scale_color_identity() +
  labs(
    title    = "Species Detection Consistency Across Shoreline Replicates",
    subtitle = "Cell labels show replicate samples with confirmed eDNA detections (out of 3 per site); darker shading = higher consistency",
    x        = NULL,
    y        = NULL,
    caption  = "Bracketed tags highlight land-sea connectivity detections (Coastal Seabird or Terrestrial Runoff)."
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.title       = element_text(face = "bold", size = 14),
    plot.subtitle    = element_text(color = "grey35", size = 10, margin = margin(b = 12)),
    plot.caption     = element_text(color = "grey45", size = 9, margin = margin(t = 10)),
    strip.text.y     = element_text(angle = 0, face = "bold", hjust = 0),
    strip.background = element_rect(fill = "#EAEDED", color = NA),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(face = "bold", size = 11),
    axis.text.y      = element_text(size = 10.5)
  )

ggsave(
  "outputs/figures/fig2_detection_heatmap.png",
  plot = fig2, width = 9.2, height = 6.4, dpi = 300, bg = "white"
)

# ------------------------------------------------------------------------------
# 7. PRINT VERIFICATION OUTPUTS TO CONSOLE
# ------------------------------------------------------------------------------
cat("\n--- eDNA FILTERING & QC AUDIT LOG ---\n")
print(edna_qc_log, n = Inf)

cat("\n--- SITE BIODIVERSITY SUMMARY ---\n")
print(site_biodiversity_summary |> select(site_name, total_species, n_native, n_endemic, n_threatened, n_invasive, n_flagged_samples))

cat("\n--- PRIORITY DETECTIONS (INVASIVE / THREATENED / ENDEMIC) ---\n")
print(priority_detections |> select(conservation_status, site_name, common_name, realm, detection_ratio), n = Inf)