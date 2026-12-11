# Data Inputs

Raw camera-trap data are not committed to this repository. To rerun the final
models, place the required CSV files in this `data/` folder, or set
`WOLF_DATA_DIR` to the folder that contains them.

The raw camera-trap survey data are private and will be released with the
associated publication. No sample data are distributed here; this repository
provides the analysis code and curated result outputs only.

## Which File Feeds Which Surface

Eight distinct CSV files produce all seven surfaces. Several are shared: the
human-activity companions re-read the same road-camera files as their wolf
counterparts, and the two March 2024 companions share one deployment file.

| Runner | Results folder | Required input files |
| --- | --- | --- |
| `run_road_2023.R` | `results/road_2023/` | `deployments_2023.csv`, `observations_2023.csv` |
| `run_road_2024.R` | `results/road_2024/` | `deployments_2024.csv`, `observations_2024.csv` |
| `run_forest_2024.R` | `results/forest_2024/` | `forest_camera_trap_events.csv` |
| `run_road_2023_human.R` | `results/human_2023/` | `deployments_2023.csv`, `observations_2023.csv` |
| `run_road_2024_human.R` | `results/human_2024/` | `deployments_2024.csv`, `observations_2024.csv` |
| `run_road_march2024_wolf.R` | `results/wolf_march_2024/` | `deployments_march2024.csv`, `observations_march2024.csv` |
| `run_road_march2024_human.R` | `results/human_march_2024/` | `deployments_march2024.csv`, `observations_humanmarch2024.csv` |

Place all eight in this `data/` folder and every runner resolves its own inputs
with no further configuration. If they live elsewhere, point `WOLF_DATA_DIR` at
the folder holding them; the forest flat file can be overridden separately with
`WOLF_FOREST_FILE`, and `run_forest_2024.R` also accepts the alternate name
`Forest_2024_camera_trap_events.csv`.

## Reproducing The Published Results

Run the relevant script with the same input CSVs and the publication profile,
for example:

```bash
WOLF_RUN_PROFILE=final Rscript scripts/run_road_2023.R
```

The runner uses joint posterior draws to estimate the mean, SD, CV and
pointwise 95% credible limits of the expected rate per 100 camera-days.
For multi-month surveys, `_annualization_weights.csv` records each `month`,
its `effort_days` and its survey-wide `weight`. The two March surveys each
have one month of effort.

The final profile runs spatial and nonspatial models on matched geographic
folds and compares hotspot regions across prior and mesh settings. The
manifest records the run profile. The hotspot methods file records the
number of posterior draws. Numerical optimisation, software versions and
finite posterior sampling can affect the results of a rerun. [Software versions](../results/session_info.txt) · [Study methods](../README.md) · [Results and map files](../results/README.md)

## Required Files

For the forest-camera 2024 model:

```text
forest_camera_trap_events.csv
```

A custom path or filename can be supplied with `WOLF_FOREST_FILE`.

For the road-camera 2024 model:

```text
deployments_2024.csv
observations_2024.csv
```

For the road-camera 2023 model:

```text
deployments_2023.csv
observations_2023.csv
```

For the March 2024 single-month spatial-only companions (wolf and human-activity):

```text
deployments_march2024.csv           # shared road-camera deployments (clipped to March)
observations_march2024.csv          # wolf events
observations_humanmarch2024.csv     # human/vehicle events (Homo sapiens, cars, bikes, motorcycle)
```

These are the March 2024 slice of the full multi-year camera-trap dataset:
deployments clipped to the March 2024 window, the distinct wolf events, and the
distinct human/vehicle events with an `eventStart` in March 2024. They share the
same road-camera deployment file and use the observation schema below.

## Required Fields

The forest-camera flat file must contain:

```text
deploymentID
eventID
eventStart
scientificName
plotID
deploymentEffort
latitude
longitude
startDate
endDate
```

The road-camera deployment file must contain:

```text
deploymentID
locationID
latitude
longitude
deploymentStart
deploymentEnd
```

The road-camera observation file must contain:

```text
deploymentID
eventID
scientificName
eventStart
```

## Event Definition

The scripts count distinct wolf `eventID` values where `scientificName` is
`Canis_lupus` or `Canis lupus`. The analysis assumes each event ID represents an
independent wolf event according to the camera-trap processing workflow.

The human-activity companion runners (`run_road_2023_human.R`,
`run_road_2024_human.R`) instead count events labelled `Homo sapiens`, `cars`,
`bikes`, or `motorcycle` from the same road-camera observation files, as a
relative human-disturbance index.

## How Camera Effort And Events Are Assigned To Months

All final models use deployment-month rows. A camera with multiple deployments in one month can contribute multiple rows. If a camera deployment spans more than
one month, the active camera-days are divided among the months in which the
camera was active. Wolf events are then counted in the month indicated by their
`eventStart` timestamp.

This is required because the multi-month models include month effects: the wolf
count for a month must be paired with the camera effort from that same month.
(The two single-month March 2024 surfaces fit no month effect, but the same
per-month effort accounting is used to isolate the March exposure and events.)

The forest loader computes effort from elapsed deployment dates. Interpreting
this as active effort assumes the camera operated throughout the recorded interval.
