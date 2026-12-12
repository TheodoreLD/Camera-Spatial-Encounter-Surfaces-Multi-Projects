#!/usr/bin/env Rscript
# Rebuild the private March inputs from the original spring Camtrap DP session.
# Rscript scripts/prepare_march_2024.R path/to/session path/to/private/output
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the spring session directory and a private output directory.")
library(dplyr, warn.conflicts = FALSE)
read_resource <- function(name) {
  paths <- file.path(args[1], paste0(name, c(".csv", ".csv.gz")))
  path <- paths[file.exists(paths)][1]
  if (is.na(path)) stop("Missing Camtrap DP resource: ", name)
  readr::read_csv(path, show_col_types = FALSE,
    col_types = readr::cols(.default = readr::col_character()))
}
utc_time <- function(x) readr::parse_datetime(x, locale = readr::locale(tz = "UTC"))
period_start <- as.POSIXct("2024-03-01 00:00:00", tz = "UTC")
period_end <- as.POSIXct("2024-04-01 00:00:00", tz = "UTC")
deployments <- read_resource("deployments") %>%
  transmute(deploymentID, locationID, latitude, longitude,
    deploymentStart = utc_time(deploymentStart), deploymentEnd = utc_time(deploymentEnd))
if (anyNA(deployments) || anyDuplicated(deployments$deploymentID) ||
    any(deployments$deploymentEnd <= deployments$deploymentStart)) stop("Invalid spring deployments.")
deployments <- deployments %>%
  filter(deploymentStart < period_end, deploymentEnd > period_start) %>%
  mutate(deploymentStart = pmax(deploymentStart, period_start),
         deploymentEnd = pmin(deploymentEnd, period_end))
observations <- read_resource("observations") %>%
  transmute(deploymentID, eventID, scientificName, cameraSetupType, eventStart = utc_time(eventStart))
select_events <- function(targets, exclude_camera_setup = FALSE) {
  # Apply the same event time as the runner, even when a mixed event spans midnight.
  target_rows <- observations %>% filter(scientificName %in% targets)
  if (anyNA(target_rows[c("eventStart", "deploymentID", "eventID")])) stop("Invalid spring target event.")
  event_ids <- target_rows %>%
    mutate(ambient = is.na(cameraSetupType) | trimws(cameraSetupType) == "") %>%
    group_by(deploymentID, eventID) %>%
    summarise(start = if (exclude_camera_setup && any(ambient)) min(eventStart[ambient]) else min(eventStart),
              .groups = "drop") %>%
    filter(start >= period_start, start < period_end)
  if (nrow(anti_join(event_ids, deployments, by = "deploymentID"))) stop("Missing March deployment.")
  semi_join(target_rows, event_ids, by = c("deploymentID", "eventID"))
}
wolves <- select_events(c("Canis lupus", "Canis_lupus"))
humans <- select_events(c("Homo sapiens", "bikes", "cars", "motorcycle"), exclude_camera_setup = TRUE)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
readr::write_csv(deployments, file.path(args[2], "deployments_march2024.csv"))
readr::write_csv(wolves, file.path(args[2], "observations_march2024.csv"))
readr::write_csv(humans, file.path(args[2], "observations_humanmarch2024.csv"))
