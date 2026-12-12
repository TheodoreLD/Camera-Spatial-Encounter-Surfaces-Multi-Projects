# Record the software used for the survey fits and independent count validation.
resolve_results_dir <- function() {
  proj <- Sys.getenv("WOLF_PROJECT_DIR", unset = "")
  if (nzchar(proj)) return(file.path(proj, "results"))
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_path <- if (length(cmd)) {
    sub("^--file=", "", cmd[[1]])
  } else {
    tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  }
  base <- if (!is.null(script_path) && !is.na(script_path) && nzchar(script_path)) {
    dirname(dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE)))
  } else {
    getwd()
  }
  file.path(base, "results")
}

out_dir <- resolve_results_dir()
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "software_versions.csv")
packages <- c("INLA", "fmesher", "Matrix", "matrixStats", "sf", "terra", "readr",
              "dplyr", "tidyr", "ggplot2", "viridis", "scales", "glmmTMB", "TMB")
versions <- vapply(packages, function(pkg) {
  if (!nzchar(system.file(package = pkg))) return(NA_character_)
  as.character(utils::packageVersion(pkg))
}, character(1))
software <- data.frame(component = c("R", packages), version = c(as.character(getRversion()), versions))
utils::write.csv(software, out_file, row.names = FALSE)
