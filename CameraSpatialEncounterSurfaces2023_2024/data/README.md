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

Use the spring Camtrap DP session to rebuild the three March files. The source
directory contains the original `deployments.csv` and `observations.csv`
resources, either plain or gzip-compressed. Run this command with the paths
to the source and private output directories.

```sh
Rscript scripts/prepare_march_2024.R path/to/spring_session path/to/private_inputs
```

The script converts the source timestamps to UTC before clipping deployments
to March 1 at 00:00 through April 1 at 00:00 (exclusive). It selects complete
events by their first target timestamp and preserves the setup annotations.
For a mixed human event its first ambient target timestamp defines its month.
The older four-column human extract lacks those annotations.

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

All three human-activity runners also require the original `cameraSetupType`
column. Camtrap DP uses it to mark setup and calibration observations.
[Camtrap DP observation schema](https://camtrap-dp.tdwg.org/data/#observations.cameraSetupType)

## Event Definition

The scripts count distinct wolf `eventID` values where `scientificName` is
`Canis_lupus` or `Canis lupus`. The analysis assumes each event ID represents an
independent wolf event according to the camera-trap processing workflow.

The three human-activity runners count ambient people and vehicle events
labelled `Homo sapiens`, `cars`, `bikes` or `motorcycle`. A target observation
with a populated `cameraSetupType` is excluded. Each deployment/event ID
with a remaining target observation counts once at its earliest retained
timestamp. An event containing both setup and ambient target observations
therefore contributes one ambient event. The input audit reports the number
of exclusively setup-tagged target events excluded.

## How Camera Effort And Events Are Assigned To Months

All final models use deployment-month rows. A camera with multiple deployments in one month can contribute multiple rows. If a camera deployment spans more than
one month, the active camera-days are divided among the months in which the
camera was active. Wolf events are then counted in the month indicated by their
`eventStart` timestamp.

This is required because the multi-month models include month effects: the wolf
count for a month must be paired with the camera effort from that same month.
(The two single-month March 2024 surfaces fit no month effect, but the same
per-month effort accounting is used to isolate the March exposure and events.)

The forest flat file gives calendar dates for deployment and retrieval.
Each interval begins at 00:00 UTC on `startDate` and ends at 00:00 UTC on
`endDate` (exclusive). Both effort and event assignment use these boundaries.
This convention assumes continuous operation throughout the elapsed dates.
The source has 46 distinct wolf events. One event on the morning of retrieval
falls outside the recorded exposure under this convention. The 45 retained
events have 4,423 deployment-days of exposure. Seven sites have overlapping
deployment records totalling 132 days of overlap. Five pairs have identical
deployment dates. In three pairs some records match across IDs on species,
timestamp to the second and count. This suggests duplicate records for some
intervals. Each distinct deployment contributes its recorded exposure. The
device-level deployment log is needed to distinguish duplicated records
from simultaneous cameras. The forest input audit reports the overlapping
site count and excess deployment-days over the union of each site's dates.

Each runner writes an aggregate `_input_audit.csv` with source target events,
exclusively setup-tagged events excluded, events outside the modeled exposure,
and events retained.
