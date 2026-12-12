#!/usr/bin/env Rscript
###############################################################################
# Runner: Road-camera 2023 -- HUMAN-ACTIVITY encounter surface
# -----------------------------------------------------------------------------
# Counts people, bicycles, cars and motorcycles from the 2023 road survey.
# This negative-binomial model uses a 300 m inner mesh edge and a 150 m output
# grid. Joint draws give the survey-period median, interval widths and credible limits.
# Matched spatial folds assess predictive gain over a nonspatial model. Prior
# and mesh scenarios test the stability of the mapped hotspots.
#
# Usage:
#   Rscript scripts/run_road_2023_human.R
###############################################################################

SURVEY_ID         <- "human_2023"
SURVEY_LABEL      <- "Road-camera 2023 human-activity survey"
SURVEY_PREFIX     <- "human_2023"
TARGET_LABEL      <- "human activity"
FINAL_FAMILY      <- "nbinomial"
FINAL_MODEL_NAME  <- "nb_spatial_month"
SURVEY_DATA_SHAPE <- "road_deployments"
input_files_required <- c("deployments_2023.csv", "observations_2023.csv")
OUTPUT_SUBPATH    <- file.path("human", "human_2023_NB_month_split_final_v1")

# Human-activity detection labels (exact scientificName strings in the data).
WOLF_NAMES <- c("Homo sapiens", "bikes", "cars", "motorcycle")

settings <- list(
  exclude_camera_setup = TRUE,
  cell_size_m = 150,
  pred_buffer_m = 1500,
  mesh_cutoff_m = 150,
  mesh_max_edge = c(300, 3000),
  mesh_offset = c(4000, 12000),
  fix_range_m = NULL,
  prior_range_m = c(2500, 0.5),   # PC prior: P(range < 2500 m) = 0.5
  prior_sigma = c(2.00, 0.05),    # PC prior: P(SD > 2.00) = 0.05
  use_month_effect = TRUE,
  month_reference = "2023-08",
  month_prediction = "2023-08"
)

# Locate and source the shared analysis library (sibling file in scripts/).
.script_dir <- {
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (length(cmd)) {
    dirname(normalizePath(sub("^--file=", "", cmd[[1]]), winslash = "/", mustWork = FALSE))
  } else if (!is.null(of)) {
    dirname(normalizePath(of, winslash = "/", mustWork = FALSE))
  } else {
    file.path(normalizePath(getwd(), winslash = "/"), "scripts")
  }
}
source(file.path(.script_dir, "wolf_encounter_surface_lib.R"))
