# Plot downloaded SSURGO soil types

This script reads the completed C-CAP-clipped GeoPackages created by
`02_download_ssurgo_ccap.R`. It does not download data. Sourcing the file only
defines the plotting function; call the function when you are ready to process.

From the project directory in RStudio:

```r
source("scripts/03_plot_ssurgo_soil_types.R")

# Regional map by soil order, plus an area-summary chart.
plot_ssurgo_soil_types()

# Dominant soil component names, showing the 12 largest classes by mapped area.
plot_ssurgo_soil_types(field = "dominant_compname", top_n = 12)

# Other options: suborders or map-unit names.
plot_ssurgo_soil_types(field = "dominant_taxsuborder")
plot_ssurgo_soil_types(field = "muname")

# Limit to particular completed surveys and use a finer display grid.
plot_ssurgo_soil_types(surveys = c("VA097", "VA101"), map_resolution_m = 100)

# Custom download directory / year.
plot_ssurgo_soil_types(year = 2016,
  input_dir = "data_do_not_commit/ssurgo_ccap/custom_2016")
```

Or run the defaults from a terminal:

```sh
Rscript scripts/03_plot_ssurgo_soil_types.R
```

Required R packages: `sf`, `terra`, `dplyr`, `readr`, `ggplot2`.

By default, inputs are `data_do_not_commit/ssurgo_ccap/2021/surveys/` and outputs
go to the sibling `plots/` directory. Each selected field produces:

- `ssurgo_FIELD_map.png`: regional categorical soil map.
- `ssurgo_FIELD_area.png`: area by displayed soil class.
- `ssurgo_FIELD_area_summary.csv`: all original classes, areas and percentages.
- `ssurgo_FIELD_area_by_survey.csv`: original-class areas in m² by survey.
- `ssurgo_FIELD_display.tif` and `_legend.csv`: display raster and class-ID/color key.
- `ssurgo_FIELD_input_surveys.csv`: files used in this run.

The function reads one survey at a time. If `survey_status.csv` exists, only
surveys marked complete with a GeoPackage are used. Pending/failed counts are
shown in the map caption; rerun the plotting function after more downloads finish.

The default 1,000 m grid is for regional visualization. It samples map-unit
labels at cell centers, so narrow or small polygons may disappear. Use a smaller
`map_resolution_m` for local maps. The area summaries use original polygon areas
in EPSG:5070, independent of the display resolution. The TIFF is a visualization,
not a replacement for the original SSURGO polygons. At overlapping survey
locations, the last survey in alphabetical filename order determines the display
pixel; summary areas count each survey separately.

Classes outside the largest `top_n` are grouped as “Other soil types.” Missing
labels are shown in grey and included in the area denominator; unrepresented
map cells remain white. Soil-order colors follow the alphabetically ordered
displayed classes, so colors can change if the set of classes changes.

A dominant-component label describes an entire map unit for visualization. It
does not locate individual components within the map unit. Areas on the chart
are not weighted by component percentage. Missing labels can include water,
miscellaneous units, or absent taxonomy, and do not necessarily mean missing
soil polygons. The plot title's C-CAP year labels the clipping coverage, not the
observation date of the soil information; set `year` to match custom inputs.
