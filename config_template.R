# =============================================================================
# CONFIG TEMPLATE
# Copy this file to private/private_config.R and fill in local paths.
# The private copy is git-ignored; this template is safe to commit.
# =============================================================================

paths <- list(
  nhx_rds      = "path/to/natural_history_data.rds",
  nfl_plates   = c("path/to/nfl_plate_1.xls", "path/to/nfl_plate_2.xls"),
  nfl_layout   = "path/to/plate_well_layout.xls",
  olink_wide   = "path/to/olink_data_wide.csv",
  olink_clean  = "path/to/olink_data_clean.csv",
  manifest     = "path/to/sample_manifest.xlsx"
)

# Named character vector: names = participant sample_id, values = REDCap event
# to use instead of the enrollment visit. Leave empty if none.
nhx_event_override <- character(0)

# Source-verified corrections to clinical metadata (DOB-derived age, sex,
# seizure status). Must return `metadata` with the same columns.
apply_metadata_corrections <- function(metadata) {
  metadata
}
