# SSURGO soil types within Gulf and East Coast C-CAP coverage

`02_download_ssurgo_ccap.R` retrieves SSURGO map-unit polygons and soil-type
attributes, clipping them to mapped pixels from NOAA's C-CAP Regional Landcover
ImageServer. No C-CAP shapefile is required. Existing analysis scripts are not
changed.

## Run

Install missing packages once:

```r
install.packages(c("sf", "terra", "soilDB", "httr", "jsonlite", "dplyr", "readr"))
```

Run from the project directory or a subdirectory:

```sh
# Discover candidate survey areas without downloading soils or C-CAP tiles.
Rscript scripts/02_download_ssurgo_ccap.R --plan

# Process one unfinished survey to check the workflow locally.
Rscript scripts/02_download_ssurgo_ccap.R --max-surveys=1

# Process all remaining surveys; rerun the same command after an interruption.
Rscript scripts/02_download_ssurgo_ccap.R
```

Or from RStudio:

```r
source("scripts/02_download_ssurgo_ccap.R")
run_ssurgo_ccap(plan_only = TRUE)
run_ssurgo_ccap(max_surveys = 1)
run_ssurgo_ccap()
```

The default year is **2021**, an available CONUS image verified against NOAA's
catalog when the script was written. Use `--year=2016` (or `year = 2016` in R)
to match a different C-CAP vintage. The script requires exactly one CONUS primary
image for that year and locks exports to its object ID; it never mixes years.

## Geographic scope

The default is a broad, explicitly defined Gulf/Atlantic search polygon, from
Texas to Maine. Its stepped inland edge screens out the Great Lakes. This is a
convenient regional search window, **not an official NOAA coastal boundary**.
Review `search_area.gpkg` before launching the full run. If your study has a
specific Gulf/East Coast boundary, supply it to replace this search window:

```sh
Rscript scripts/02_download_ssurgo_ccap.R --aoi=data_do_not_commit/ccap/gulf_east.gpkg --output-dir=data_do_not_commit/ssurgo_ccap/custom_2021
```

Shapefile (with its sidecars), GeoJSON, and GeoPackage polygon inputs are supported;
the input must have a defined CRS. For a GeoPackage with multiple layers, export
the intended boundary layer to its own file first. Overlapping boundary features
are dissolved. The supplied boundary controls the region; a national boundary
will also include other coasts and the Great Lakes.

Within that region the **actual NOAA raster values**, rather than the service's
large bounding rectangle or catalog footprint, determine C-CAP coverage. Values
1–25 are retained; background 0 and NoData are excluded. Water, wetlands, and
miscellaneous soil map units are retained. This is a coverage mask, not a forest,
upland, tidal, or land-only selection. Raster exports use nearest-neighbor
resampling at 30 m in the service's EPSG:3857 grid. This follows the served grid;
it is not an exact reproduction of the native downloadable Albers raster grid.

## Outputs and soil-type interpretation

Everything is stored under the git-ignored directory
`data_do_not_commit/ssurgo_ccap/2021/` by default:

- `survey_plan.csv`: candidate survey areas intersecting the search boundary.
  Candidates may have no overlapping mapped C-CAP pixels.
- `survey_status.csv`: complete, pending, failed, and no-overlap results;
  includes mapped polygon-piece counts and clipped soil area.
- `surveys/AREASYMBOL.gpkg`: clipped soil polygons in EPSG:5070, layer `soil_types`.
- `surveys/AREASYMBOL_mapunits.csv`: map-unit names, symbols, keys, and dominant
  component attributes for the clipped map units.
- `surveys/AREASYMBOL_components.csv`: **all** components of those map units,
  with component percentages, names, taxonomic classes, hydrologic groups,
  drainage classes, and hydric ratings.
- `noaa_source.json`, `run_config.rds`, `search_area.gpkg`: source image and scope.
- `discovery/`, `noaa_tiles/`, `downloads/`: resumable discovery, raw C-CAP tiles,
  and isolated USDA survey archives/extractions.

Polygons carry `mukey`, `muname`, `musym`, `areasymbol`, `area_m2`, and
`dominant_*` fields. Keys are kept as strings. A SSURGO map unit can contain
several soils: the dominant component is the component with the highest reported
percentage, including miscellaneous components. Equal percentages are resolved
by ascending character `cokey`. Missing percentages do not receive a dominant
label. Component percentages describe the map unit; they do not locate individual
components within it. Taxonomy may be absent for water or miscellaneous units.
This workflow does not assign a horizon texture or infer a soil series at a point.

Tiles can split a source soil polygon into multiple pieces. `source_polygon_id`
is unique **within a survey**, and is retained so these pieces can be dissolved
later. Counts in the status table are piece counts. SSURGO coverage gaps remain
gaps; NOAA coverage does not imply complete soil survey coverage.

Existing complete surveys in `data_do_not_commit/ssurgo/` are read in place.
Missing or incomplete surveys are downloaded into this workflow's isolated
`downloads/` folder. Existing project survey folders are never overwritten.
Reused local surveys may have older survey vintages than current downloads;
the retained USDA metadata describes each source. Soil downloads and the C-CAP
imagery do not necessarily represent the same observation year.

The complete regional run can require substantial disk space and time. Start
with one survey. Completed/no-overlap surveys and downloaded tiles are reused;
failed or pending surveys are retried. Changing the AOI, year, or NOAA catalog
item requires a separate output directory to prevent mixing caches. To refresh
USDA data or recompute finished surveys, use a new output directory (local
project surveys will still be reused).

## Sources

- [NOAA C-CAP ImageServer](https://coast.noaa.gov/arcgisimg/rest/services/Landcover/CCAP_Regional_Landcover/ImageServer)
- [NOAA regional product description](https://coast.noaa.gov/digitalcoast/data/ccapregional.html)
- [soilDB spatial survey queries](https://ncss-tech.github.io/soilDB/reference/SDA_spatialQuery.html)
- [soilDB USDA survey downloads](https://ncss-tech.github.io/soilDB/reference/downloadSSURGO.html)
- [NRCS SSURGO overview](https://www.nrcs.usda.gov/resources/data-and-reports/soil-survey-geographic-database-ssurgo)
