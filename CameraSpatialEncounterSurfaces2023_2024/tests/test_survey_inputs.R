#!/usr/bin/env Rscript
# Test event/exposure accounting without private data or a model fit.
suppressPackageStartupMessages(library(dplyr))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
needed <- c("parse_time", "path_in", "path_out", "stop_missing_columns", "load_road_survey",
  "load_forest_flat_survey", "resolve_input_file", "split_deployment_month_effort",
  "split_deployments_by_month", "split_one_deployment_by_month", "count_segment_wolf_events",
  "month_period_start", "next_month_start", "add_month_design", "camera_summary_from_model")
for (expr in parse(file.path(root, "scripts", "wolf_encounter_surface_lib.R"))) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% needed) eval(expr)
}
DATA_DIR <- tempfile()
OUTPUT_DIR <- DATA_DIR
dir.create(DATA_DIR)
SURVEY_PREFIX <- "test"
input_files_required <- c("deployments.csv", "observations.csv")
settings <- list(use_month_effect = FALSE, exclude_camera_setup = TRUE)
WOLF_NAMES <- c("Homo sapiens", "cars")
stopifnot(parse_time("2024-06-01T01:15:00+02:00") ==
          as.POSIXct("2024-05-31 23:15:00", tz = "UTC"))
dep <- data.frame(deploymentID = "a", locationID = "site",
  latitude = 52, longitude = 23, deploymentStart = "2024-05-31T23:00:00Z",
  deploymentEnd = "2024-06-01T01:00:00Z")
obs <- data.frame(deploymentID = "a", eventID = c("setup", "mixed", "mixed", "wrapped", "wrapped"),
  scientificName = "cars", cameraSetupType = c("calibration", "setup", NA, NA, NA),
  eventStart = c("2024-05-31T23:10:00Z", "2024-05-31T23:59:00Z", "2024-06-01T00:01:00Z",
                 "2024-06-01T00:05:00Z", "2024-06-01T01:15:00+0200"))
readr::write_csv(dep, path_in(input_files_required[1]))
readr::write_csv(obs, path_in(input_files_required[2]))
d <- load_road_survey(settings)
audit <- function() readr::read_csv(path_out("test_input_audit.csv"), show_col_types = FALSE)
stopifnot(identical(d$wolf_events, c(1L, 1L)), audit()$source_events == 3,
          audit()$setup_only_events_excluded == 1, audit()$modeled_events == 2,
          isTRUE(all.equal(sum(d$total_effort_days), 2/24)))
readr::write_csv(select(obs, -cameraSetupType), path_in(input_files_required[2]))
err <- tryCatch({load_road_survey(settings); ""}, error = conditionMessage)
stopifnot(grepl("cameraSetupType", err, fixed = TRUE))

FOREST_INPUT_FILES <- "forest.csv"
WOLF_NAMES <- "Canis lupus"
f <- data.frame(deploymentID = "a", plotID = "site", latitude = 52, longitude = 23,
  deploymentEffort = 2, startDate = "2024-05-30", endDate = "2024-06-01",
  eventID = c("pre", "first", "last", "retrieval"),
  eventStart = c("2024-05-29T13:00:00Z", "2024-05-30T00:00:00Z",
                 "2024-05-31T23:59:59Z", "2024-06-01T00:00:00Z"),
  scientificName = "Canis lupus")
# A deployment with no target detection contributes its own exposure at the same site.
other <- mutate(f[1, ], deploymentID = "b", scientificName = "other", startDate = "2024-05-31",
                endDate = "2024-06-02", eventStart = "2024-05-31T13:00:00Z")
readr::write_csv(bind_rows(f, other), path_in(FOREST_INPUT_FILES))
d <- load_forest_flat_survey(settings)
a <- audit()
stopifnot(sum(d$wolf_events) == 2, sum(d$total_effort_days) == 4, a$source_events == 4,
          a$outside_effort_events_excluded == 2, a$modeled_events == 2,
          a$overlapping_sites == 1, a$overlapping_deployment_days == 1)

# Re-create March inputs across UTC and daylight-saving transitions using raw offsets.
dep$deploymentStart <- "2024-03-01T00:30:00+0100"
dep$deploymentEnd <- "2024-04-01T02:30:00+0200"
obs <- data.frame(deploymentID = "a", eventID = c("feb", "mar", "mixed", "mixed", "apr"),
  scientificName = c("Canis lupus", "Canis lupus", "cars", "cars", "cars"),
  cameraSetupType = c(NA, NA, "setup", NA, NA),
  eventStart = c("2024-03-01T00:40:00+0100", "2024-04-01T01:30:00+0200",
                 "2024-03-01T00:59:00+0100", "2024-03-01T01:03:00+0100", "2024-04-01T02:00:00+0200"))
readr::write_csv(dep, path_in("deployments.csv"))
readr::write_csv(obs, path_in("observations.csv"))
prepared <- file.path(DATA_DIR, "march")
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(file.path(root, "scripts", "prepare_march_2024.R"),
                                                                DATA_DIR, prepared)))
stopifnot(status == 0L)
dep <- readr::read_csv(file.path(prepared, "deployments_march2024.csv"), show_col_types = FALSE)
wolf <- readr::read_csv(file.path(prepared, "observations_march2024.csv"), show_col_types = FALSE)
human <- readr::read_csv(file.path(prepared, "observations_humanmarch2024.csv"), show_col_types = FALSE)
stopifnot(as.numeric(difftime(dep$deploymentEnd, dep$deploymentStart, units = "days")) == 31,
          identical(wolf$eventID, "mar"), identical(unique(human$eventID), "mixed"),
          nrow(human) == 2L)
cat("Survey input checks passed.\n")
