# Fisk Map plotting code and data

This package displays the figures for the manuscript "Spatial and temporal trends in channel hydraulic geometry and kinematics of the lower Mississippi River during the last millennia". The plotting code and its data are included; no data preparation or computationally expensive centerline analysis is rerun. No scripts save images, tables, or other output files.

## Run all figures

Open MATLAB R2025b, set the current folder to this folder, and run:

```matlab
report = run_all_figures;
```

All figures remain open. Existing figures are not closed. The command attempts every plotting function even if one fails; `report` identifies success and provides error details. Functions can also be called separately after adding the `scripts` subfolders to the MATLAB path, for example:

```matlab
addpath(genpath('scripts'))
plotSpatialDepthWidth
```

The scripts use MATLAB tables, `exportgraphics`-era graphics and statistical functions such as `prctile`. MATLAB R2025b was used in the original project. 
## Plotting functions

| Function | Figure | Original script |
|---|---|---|
| `plotSpatialDepthWidth` | Spatial channel-belt thickness and width | `plotSpatialDepthWidth.m` |
| `plotSpatialSinuositySlope` | Spatial sinuosity and slope | `plotSpatialSinuositySlope.m` |
| `plotSpatialCutoff` | Spatial cutoff statistics; produces two figures | `plotSpatialCutoff.m` |
| `plotTemporalDepthWidth` | Temporal thickness and width | `plotTemporalDepthWidth.m` |
| `plotTemporalSinuositySlope` | Temporal sinuosity and slope anomalies | `plotTemporalSinuositySlope.m` |
| `plotTemporalCutoff` | Temporal cutoff statistics | `plotTemporalCutoff.m` |
| `plotSamplingDistribution` | Spatial coverage of depth and width samples | `plotFiskSamplingDistribution.m` |


## Data

- `data_processed/`: six MATLAB MAT files. These are the actual processed plotting inputs and retain their full structure, required by the scripts.
- `data_repository/source_data/`: prepared source CSV files for pre-cutoff and post-cutoff centerlines, channel-fill, width and reference coordinates; they are not read directly by the included plotting functions.
- `data_repository/processed_data/`: two polygon-level CSV files read by the temporal depth/width plot, reduced to the three columns it reads, plus two observation-level CSVs with sample identifiers, stage, position, thickness. The observation-level CSVs are included for data transparency, but are not read directly by these functions. Rows and values were retained when columns were selected.

| CSV | Columns |
|---|---|
| `bar_thickness_polygon_means.csv` | `stage`, `RK_km`, `bar_thickness_m` |
| `other_depth_polygon_means.csv` | `stage`, `RK_km`, `channel_belt_thickness_m` |
| `bar_thickness_points.csv` | `well_id`, `polygon_fid`, `stage`, `RK_km`, `bar_thickness_m`, with QC flags removed |
| `other_depth_points.csv` | `well_id`, `polygon_uid`, `stage`, `RK_km`, `channel_belt_thickness_m`, with QC flags removed |

`RK_km` is river kilometer and thickness columns are in meters. Source-table coordinate units, MAT variable definitions.


## Data cleanup and selection flags

- `channel_width.csv`: `valid_basic` was 1 for all 3,305 rows. `used_in_analysis` was 1 for 3,248 rows with valid fields and width between 300 and 3,000 m inclusive, and 0 for 57 rows. The 57 flagged records remain in the main table and are additionally listed in `channel_width_not_used_in_analysis.csv`; original CSV row numbers include the header. This describes the source preparation filter.

