library(tibble)
library(readr)

# 1. Raw Field Metadata (includes deliberate QA/QC errors to clean in Part 2)
# Errors included: messy column headers, mixed date formats, inconsistent site casing/spaces,
# a duplicate sample row (IS-26-004), "mL" text mixed into numeric volumes, and a missing volume.
raw_metadata <- tribble(
  ~sample_id,   ~kit_id,     ~collection_date, ~site_name,       ~lat,    ~lon,      ~volume_filtered_ml, ~site_description,
  "IS-26-001",  "KIT-A101",  "2026-10-12",     "Seabird Bluff",  34.0121, -119.4182, "1000",              "Restored rocky headland below seabird colony",
  "IS-26-002",  "KIT-A102",  "10/12/2026",     "seabird bluff ", 34.0125, -119.4179, "1000 mL",           "Restored rocky headland below seabird colony",
  "IS-26-003",  "KIT-A103",  "2026-10-12",     "Seabird Bluff",  34.0118, -119.4188, "1000",              "Restored rocky headland below seabird colony",
  "IS-26-004",  "KIT-B201",  "2026-10-13",     "Kelp Point",     33.9984, -119.4051, "1000",              "Exposed giant kelp reef shoreline",
  "IS-26-004",  "KIT-B201",  "2026-10-13",     "Kelp Point",     33.9984, -119.4051, "1000",              "Exposed giant kelp reef shoreline",
  "IS-26-005",  "KIT-B202",  "2026/10/13",     "KELP POINT",     33.9979, -119.4046, "950",               "Exposed giant kelp reef shoreline",
  "IS-26-006",  "KIT-B203",  "2026-10-13",     "Kelp Point",     33.9990, -119.4055, NA,                  "Exposed giant kelp reef shoreline",
  "IS-26-007",  "KIT-C301",  "10/14/2026",     "North Cove",     34.0245, -119.3910, "1000",              "Sheltered anchorage near landing pier",
  "IS-26-008",  "KIT-C302",  "2026-10-14",     "north cove",     34.0249, -119.3905, "1000 mL",           "Sheltered anchorage near landing pier",
  "IS-26-009",  "KIT-C303",  "2026-10-14",     "North Cove",     34.0241, -119.3914, "500",               "Sheltered anchorage near landing pier (clogged filter)",
  "IS-26-BLK1", "KIT-BLK01", "2026-10-14",     "Field Blank",    NA,      NA,        "1000",              "Distilled water negative control"
)

names(raw_metadata) <- c(
  "Sample ID", "Kit-ID", "Collection Date", "Site Name",
  "Lat", "Lon", "Volume Filtered (ml)", "Site Description"
)

# 2. Raw eDNA Taxonomic Read Counts
# Includes low-read noise, a low-confidence taxonomic match (87.2%), human contamination,
# and a negative field blank (IS-26-BLK1) for QC filtering.
raw_edna_reads <- tribble(
  ~asv_id,   ~sample_id,   ~scientific_name,               ~taxon_group,   ~reads, ~pct_match,
  "ASV_001", "IS-26-001",  "Paralabrax clathratus",        "Fish",         12400,  99.8,
  "ASV_002", "IS-26-001",  "Oxyjulis californica",         "Fish",          8200,  99.5,
  "ASV_006", "IS-26-001",  "Haliotis cracherodii",         "Invertebrate",  1450,  99.6,
  "ASV_008", "IS-26-001",  "Synthliboramphus scrippsi",    "Seabird",        620,  99.2,
  "ASV_009", "IS-26-001",  "Urocyon littoralis",           "Mammal",         185,  99.4,
  "ASV_001", "IS-26-002",  "Paralabrax clathratus",        "Fish",          9800,  99.7,
  "ASV_003", "IS-26-002",  "Hypsypops rubicundus",         "Fish",          6100,  99.9,
  "ASV_007", "IS-26-002",  "Stereolepis gigas",            "Fish",           430,  99.5,
  "ASV_008", "IS-26-002",  "Synthliboramphus scrippsi",    "Seabird",        510,  99.1,
  "ASV_013", "IS-26-002",  "Homo sapiens",                 "Contaminant",     25, 100.0,
  "ASV_002", "IS-26-003",  "Oxyjulis californica",         "Fish",          7600,  99.6,
  "ASV_003", "IS-26-003",  "Hypsypops rubicundus",         "Fish",          5400,  99.8,
  "ASV_006", "IS-26-003",  "Haliotis cracherodii",         "Invertebrate",   980,  99.7,
  "ASV_004", "IS-26-003",  "Strongylocentrotus purpuratus","Invertebrate",  3200,  99.4,
  "ASV_014", "IS-26-003",  "Unassigned Actinopterygii",    "Fish",            12,  87.2,
  "ASV_001", "IS-26-004",  "Paralabrax clathratus",        "Fish",         14100,  99.9,
  "ASV_002", "IS-26-004",  "Oxyjulis californica",         "Fish",          9100,  99.7,
  "ASV_004", "IS-26-004",  "Strongylocentrotus purpuratus","Invertebrate",  4800,  99.6,
  "ASV_007", "IS-26-004",  "Stereolepis gigas",            "Fish",           290,  99.4,
  "ASV_001", "IS-26-005",  "Paralabrax clathratus",        "Fish",         11200,  99.8,
  "ASV_003", "IS-26-005",  "Hypsypops rubicundus",         "Fish",          4300,  99.7,
  "ASV_005", "IS-26-005",  "Mytilus californianus",        "Invertebrate",   740,  99.5,
  "ASV_012", "IS-26-005",  "Sargassum horneri",            "Algae",          310,  99.3,
  "ASV_002", "IS-26-006",  "Oxyjulis californica",         "Fish",          6800,  99.5,
  "ASV_004", "IS-26-006",  "Strongylocentrotus purpuratus","Invertebrate",  2900,  99.4,
  "ASV_005", "IS-26-006",  "Mytilus californianus",        "Invertebrate",   610,  99.6,
  "ASV_011", "IS-26-006",  "Undaria pinnatifida",          "Algae",            6,  98.1,
  "ASV_001", "IS-26-007",  "Paralabrax clathratus",        "Fish",          5200,  99.6,
  "ASV_004", "IS-26-007",  "Strongylocentrotus purpuratus","Invertebrate",  1900,  99.5,
  "ASV_010", "IS-26-007",  "Rattus rattus",                "Mammal",         340,  99.8,
  "ASV_011", "IS-26-007",  "Undaria pinnatifida",          "Algae",         2150,  99.7,
  "ASV_012", "IS-26-007",  "Sargassum horneri",            "Algae",         1840,  99.6,
  "ASV_001", "IS-26-008",  "Paralabrax clathratus",        "Fish",          4100,  99.5,
  "ASV_010", "IS-26-008",  "Rattus rattus",                "Mammal",         195,  99.7,
  "ASV_011", "IS-26-008",  "Undaria pinnatifida",          "Algae",         1680,  99.8,
  "ASV_012", "IS-26-008",  "Sargassum horneri",            "Algae",         1420,  99.5,
  "ASV_013", "IS-26-008",  "Homo sapiens",                 "Contaminant",     40, 100.0,
  "ASV_004", "IS-26-009",  "Strongylocentrotus purpuratus","Invertebrate",  1250,  99.3,
  "ASV_011", "IS-26-009",  "Undaria pinnatifida",          "Algae",          990,  99.6,
  "ASV_012", "IS-26-009",  "Sargassum horneri",            "Algae",          880,  99.4,
  "ASV_003", "IS-26-009",  "Hypsypops rubicundus",         "Fish",             7,  98.9,
  "ASV_013", "IS-26-BLK1", "Homo sapiens",                 "Contaminant",     85, 100.0,
  "ASV_001", "IS-26-BLK1", "Paralabrax clathratus",        "Fish",             5,  99.4
)

# 3. Conservation Status Lookup Table
species_lookup <- tribble(
  ~scientific_name,                ~common_name,          ~conservation_status, ~iucn_status, ~realm,
  "Paralabrax clathratus",         "Kelp Bass",           "Native",             "LC",         "Marine",
  "Oxyjulis californica",          "Senorita",            "Native",             "LC",         "Marine",
  "Hypsypops rubicundus",          "Garibaldi",           "Native",             "LC",         "Marine",
  "Strongylocentrotus purpuratus", "Purple Sea Urchin",   "Native",             "LC",         "Marine",
  "Mytilus californianus",         "California Mussel",   "Native",             "LC",         "Marine",
  "Urocyon littoralis",            "Channel Island Fox",  "Endemic",            "NT",         "Terrestrial Runoff",
  "Haliotis cracherodii",          "Black Abalone",       "Threatened",         "CR",         "Marine",
  "Stereolepis gigas",             "Giant Sea Bass",      "Threatened",         "CR",         "Marine",
  "Synthliboramphus scrippsi",     "Scripps's Murrelet",  "Threatened",         "VU",         "Coastal Seabird",
  "Rattus rattus",                 "Black Rat",           "Invasive",           "LC",         "Terrestrial Runoff",
  "Undaria pinnatifida",           "Wakame",              "Invasive",           "NE",         "Marine",
  "Sargassum horneri",             "Devil Weed",          "Invasive",           "NE",         "Marine",
  "Homo sapiens",                  "Human",               "Contaminant",        NA,           "Lab/Field Control"
)

# Write raw CSVs to data_raw/
write_csv(raw_metadata, "data_raw/raw_sample_metadata.csv")
write_csv(raw_edna_reads, "data_raw/raw_edna_reads.csv")
write_csv(species_lookup, "data_raw/species_status_lookup.csv")

message("Mock raw files successfully written to data_raw/.")