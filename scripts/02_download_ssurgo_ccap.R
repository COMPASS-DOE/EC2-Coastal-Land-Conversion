# SSURGO soil types inside NOAA C-CAP coverage, Gulf and Atlantic coasts.
# From the project directory:
#   Rscript scripts/02_download_ssurgo_ccap.R --plan
#   Rscript scripts/02_download_ssurgo_ccap.R --max-surveys=1
#   Rscript scripts/02_download_ssurgo_ccap.R
# Optional: --year=2016 --aoi=data_do_not_commit/ccap/gulf_east.gpkg
# See scripts/02_download_ssurgo_ccap_README.md for scope and outputs.

ccap_service <- "https://coast.noaa.gov/arcgisimg/rest/services/Landcover/CCAP_Regional_Landcover/ImageServer"

ccap_json <- function(operation, query = list(), service = ccap_service) {
  response <- httr::RETRY("GET", paste0(service, "/", operation),
    query = c(query, list(f = "json")), httr::timeout(300), times = 3,
    quiet = TRUE)
  httr::stop_for_status(response)
  value <- jsonlite::fromJSON(httr::content(response, as = "text", encoding = "UTF-8"),
    simplifyVector = FALSE)
  if (!is.null(value$error)) stop("NOAA: ", jsonlite::toJSON(value$error, auto_unbox = TRUE))
  value
}

ccap_polygon <- function(x) {
  x <- sf::st_make_valid(x)
  x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
  x[!sf::st_is_empty(x), , drop = FALSE]
}

# This is only a search window. Actual NOAA pixels define the coverage mask.
# The stepped northern edge excludes the Great Lakes; a supplied AOI replaces it.
ccap_default_aoi <- function() {
  xy <- matrix(c(-98, 24, -66, 24, -66, 48, -74, 48, -74, 41,
    -78, 40, -82, 36, -90, 34, -98, 31, -98, 24), ncol = 2, byrow = TRUE)
  sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(xy)), crs = 4326))
}

ccap_read_table <- function(folder, table, filename, keep) {
  schema <- readr::read_delim(file.path(folder, "tabular", "mstabcol.txt"),
    delim = "|", col_names = FALSE, col_types = readr::cols(.default = readr::col_character()),
    show_col_types = FALSE, progress = FALSE)
  if (ncol(schema) != 14L || nrow(readr::problems(schema))) stop("Invalid SSURGO schema: ", folder)
  columns <- schema[schema$X1 == table, ]
  columns <- columns[order(as.integer(columns$X2)), ]$X3
  if (!all(keep %in% columns)) stop("Missing SSURGO fields in ", table)
  x <- readr::read_delim(file.path(folder, "tabular", filename), delim = "|",
    col_names = columns, col_select = dplyr::all_of(keep),
    col_types = readr::cols(.default = readr::col_character()), na = "",
    show_col_types = FALSE, progress = FALSE)
  if (nrow(readr::problems(x))) stop("Could not decode ", filename, " in ", folder)
  x
}

ccap_complete_survey <- function(folder, symbol) {
  files <- c(file.path(folder, "tabular", c("mstabcol.txt", "mapunit.txt", "comp.txt")),
    paste0(file.path(folder, "spatial", paste0("soilmu_a_", tolower(symbol))),
      c(".shp", ".shx", ".dbf", ".prj")))
  all(file.exists(files)) && all(file.info(files)$size > 0)
}

ccap_get_survey <- function(symbol, local_dir, staging_dir) {
  folders <- list.dirs(local_dir, recursive = FALSE, full.names = TRUE)
  folders <- folders[toupper(basename(folders)) == symbol]
  if (length(folders) > 1L) stop("Duplicate local survey folders: ", symbol)
  if (length(folders) && ccap_complete_survey(folders, symbol)) return(folders)
  # Isolated staging protects the existing project downloads, including incomplete ones.
  stage <- file.path(staging_dir, symbol)
  roots <- list.dirs(file.path(stage, "extracted"), recursive = TRUE, full.names = TRUE)
  good <- roots[vapply(roots, ccap_complete_survey, logical(1), symbol = symbol)]
  if (length(good) == 1L) return(good)
  result <- soilDB::downloadSSURGO(areasymbols = symbol,
    destdir = file.path(stage, "archives"), exdir = file.path(stage, "extracted"),
    include_template = FALSE, include_spatial = TRUE, include_tabular = TRUE,
    extract = TRUE, overwrite = FALSE, remove_zip = FALSE, quiet = TRUE)
  if (inherits(result, "try-error")) stop(as.character(result))
  roots <- list.dirs(file.path(stage, "extracted"), recursive = TRUE, full.names = TRUE)
  good <- roots[vapply(roots, ccap_complete_survey, logical(1), symbol = symbol)]
  if (length(good) != 1L) stop("No unique complete extracted survey for ", symbol)
  good
}

ccap_fetch_tile <- function(tile, object_id, path, service = ccap_service) {
  if (file.exists(path)) return(terra::rast(path))
  b <- sf::st_bbox(tile)
  size <- round(c(b["xmax"] - b["xmin"], b["ymax"] - b["ymin"]) / 30)
  mosaic <- jsonlite::toJSON(list(mosaicMethod = "esriMosaicLockRaster",
    lockRasterIds = list(as.integer(object_id)), mosaicOperation = "MT_FIRST"), auto_unbox = TRUE)
  # Request raw categorical values, with no display renderer or interpolation.
  query <- list(bbox = paste(b, collapse = ","), bboxSR = 3857, imageSR = 3857,
    size = paste(size, collapse = ","), format = "tiff", pixelType = "U8",
    interpolation = "RSP_NearestNeighbor", noData = "0",
    mosaicRule = mosaic, renderingRule = '{"rasterFunction":"None"}', f = "image")
  tmp <- paste0(path, ".part")
  response <- httr::RETRY("GET", paste0(service, "/exportImage"), query = query,
    httr::write_disk(tmp, overwrite = TRUE), httr::timeout(300), times = 3, quiet = TRUE)
  httr::stop_for_status(response)
  r <- terra::rast(tmp) # JSON errors and invalid image responses fail here, never cached.
  if (terra::nlyr(r) != 1L || any(abs(terra::res(r) - 30) > 0.01)) stop("Unexpected NOAA raster resolution/bands")
  if (!file.rename(tmp, path)) stop("Could not save NOAA raster: ", path)
  terra::rast(path)
}

ccap_clip_soils <- function(soils, aoi, object_id, tile_dir, service = ccap_service) {
  soils <- ccap_polygon(sf::st_transform(soils, 3857))
  aoi <- sf::st_transform(aoi, 3857)
  soils <- suppressWarnings(sf::st_intersection(soils, sf::st_geometry(aoi)))
  if (!nrow(soils)) return(soils)
  # Global, aligned 60-km tiles (2000 x 2000 pixels) stay within NOAA image limits.
  b <- sf::st_bbox(soils)
  grid <- expand.grid(x = seq(floor(b[1] / 60000), floor(b[3] / 60000)),
    y = seq(floor(b[2] / 60000), floor(b[4] / 60000)))
  pieces <- list()
  for (j in seq_len(nrow(grid))) {
    tile <- sf::st_as_sfc(sf::st_bbox(c(xmin = grid$x[j] * 60000, ymin = grid$y[j] * 60000,
      xmax = (grid$x[j] + 1) * 60000, ymax = (grid$y[j] + 1) * 60000), crs = sf::st_crs(3857)))
    subset <- sf::st_filter(soils, tile)
    if (!nrow(subset)) next
    path <- file.path(tile_dir, sprintf("ccap_%s_%s.tif", grid$x[j], grid$y[j]))
    raster <- ccap_fetch_tile(tile, object_id, path, service)
    # 0 = background; NA = NoData. Keep ALL mapped C-CAP classes, including water.
    mask <- terra::ifel(raster >= 1 & raster <= 25, 1, NA)
    if (all(is.na(terra::minmax(mask)))) next
    coverage <- terra::as.polygons(mask, dissolve = TRUE, na.rm = TRUE)
    if (!nrow(coverage)) next
    clipped <- suppressWarnings(sf::st_intersection(subset,
      sf::st_geometry(sf::st_as_sf(coverage))))
    clipped <- ccap_polygon(clipped)
    if (nrow(clipped)) pieces[[length(pieces) + 1L]] <- clipped
  }
  if (!length(pieces)) return(soils[FALSE, ])
  out <- sf::st_transform(do.call(rbind, pieces), 5070)
  out$area_m2 <- as.numeric(sf::st_area(out))
  out[out$area_m2 > 0, ]
}

run_ssurgo_ccap <- function(aoi_path = NULL, year = 2021L, plan_only = FALSE,
                            max_surveys = Inf, output_dir = NULL) {
  packages <- c("sf", "terra", "soilDB", "httr", "jsonlite", "dplyr", "readr")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))
  prior_timeout <- getOption("timeout")
  options(timeout = max(600, prior_timeout))
  on.exit(options(timeout = prior_timeout), add = TRUE)
  stopifnot(length(year) == 1L, is.finite(year), year == as.integer(year),
    length(max_surveys) == 1L, !is.na(max_surveys), max_surveys >= 1,
    is.infinite(max_surveys) || max_surveys == as.integer(max_surveys))
  root <- normalizePath(getwd())
  while (!file.exists(file.path(root, "EC2-Coastal-Land-Conversion.Rproj"))) {
    parent <- dirname(root)
    if (parent == root) stop("Run from within the project directory.")
    root <- parent
  }
  if (is.null(output_dir)) output_dir <- file.path(root, "data_do_not_commit",
    "ssurgo_ccap", as.character(year))
  aoi <- if (is.null(aoi_path)) ccap_default_aoi() else sf::st_read(aoi_path, quiet = TRUE)
  if (is.na(sf::st_crs(aoi))) stop("AOI needs a defined coordinate reference system.")
  aoi <- ccap_polygon(sf::st_transform(sf::st_zm(aoi), 5070))
  if (!nrow(aoi)) stop("AOI has no polygon area.")
  aoi <- sf::st_sf(geometry = sf::st_union(aoi))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  signature <- list(version = 1L, year = as.integer(year), service = ccap_service,
    aoi_wkb = sf::st_as_binary(sf::st_geometry(aoi)))
  config_path <- file.path(output_dir, "run_config.rds")
  if (file.exists(config_path) && !identical(readRDS(config_path), signature)) {
    stop("Output directory belongs to a different AOI/configuration. Set a new output_dir.")
  }
  saveRDS(signature, config_path)
  for (folder in c("discovery", "noaa_tiles", "surveys")) {
    dir.create(file.path(output_dir, folder), showWarnings = FALSE)
  }
  sf::st_write(aoi, file.path(output_dir, "search_area.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  # Query catalog attributes, not the rectangular item footprint, for the source raster.
  catalog <- ccap_json("query", list(where = sprintf("Category=1 AND Year=%d", year),
    outFields = "OBJECTID,Name,Year,Project,Metalink", returnGeometry = "false"))
  items <- lapply(catalog$features, `[[`, "attributes")
  items <- Filter(function(x) grepl("^conus_", x$Name, ignore.case = TRUE), items)
  if (length(items) != 1L) stop("Expected one CONUS C-CAP image for year ", year,
    "; found ", length(items), ". Select another year or inspect NOAA's catalog.")
  source_path <- file.path(output_dir, "noaa_source.rds")
  if (file.exists(source_path) && !identical(readRDS(source_path), items[[1]])) {
    stop("NOAA source changed. Use a new output_dir to avoid mixing cached versions.")
  }
  saveRDS(items[[1]], source_path)
  jsonlite::write_json(items[[1]], file.path(output_dir, "noaa_source.json"), auto_unbox = TRUE, pretty = TRUE)
  message("NOAA source: ", items[[1]]$Name)

  # Small rectangular queries avoid sending a detailed coastline to SDA.
  # Cache each successful response; a failed query must never become an empty plan.
  cells <- sf::st_make_grid(aoi, cellsize = 200000, square = TRUE)
  cells <- cells[lengths(sf::st_intersects(cells, aoi)) > 0]
  surveys <- list()
  for (i in seq_along(cells)) {
    cache <- file.path(output_dir, "discovery", sprintf("cell_%04d.rds", i))
    if (file.exists(cache)) raw <- readRDS(cache) else {
      message("Discovering SSURGO survey areas: ", i, "/", length(cells))
      raw <- soilDB::SDA_spatialQuery(sf::st_as_sf(cells[i]), what = "sapolygon",
        db = "SSURGO", geomIntersection = FALSE, geomAcres = FALSE,
        addFields = "areaname", as_Spatial = FALSE)
      if (!inherits(raw, "sf")) {
        # soilDB can return NULL both on an empty spatial result and a service
        # failure. An explicit successful zero count distinguishes offshore cells.
        wkt <- sf::st_as_text(sf::st_geometry(sf::st_transform(sf::st_as_sf(cells[i]), 4326)))
        count <- soilDB::SDA_query(paste0("SELECT COUNT(*) AS n FROM sapolygon WHERE ",
          "sapolygongeo.STIntersects(geometry::STGeomFromText('", wkt, "',4326))=1"))
        if (!is.data.frame(count) || nrow(count) != 1L || is.na(count[[1]][1]) ||
            as.numeric(count[[1]][1]) != 0) {
          stop("SDA query failed for cell ", i, "; rerun to resume.")
        }
        raw <- sf::st_sf(areasymbol = character(), areaname = character(),
          geometry = sf::st_sfc(crs = 4326))
      }
      saveRDS(raw, cache)
    }
    if (nrow(raw)) surveys[[length(surveys) + 1L]] <- raw
  }
  if (!length(surveys)) stop("No survey boundaries returned. Check AOI/service.")
  surveys <- do.call(rbind, surveys)
  names(surveys) <- tolower(names(surveys))
  surveys <- ccap_polygon(sf::st_transform(surveys, 5070))
  surveys <- sf::st_filter(surveys, aoi)
  # A survey may have multiple disjoint polygons: test ALL parts before deduping.
  surveys <- surveys[!duplicated(surveys$areasymbol), ]
  surveys <- surveys[order(surveys$areasymbol), ]
  plan <- sf::st_drop_geometry(surveys)[, c("areasymbol", "areaname")]
  if (!nrow(plan)) stop("No survey areas intersect the AOI.")
  plan$status <- "pending"
  plan$detail <- ""
  plan$n_polygons <- NA_integer_
  plan$ccap_soil_area_km2 <- NA_real_
  readr::write_csv(plan[, c("areasymbol", "areaname")], file.path(output_dir, "survey_plan.csv"))
  message(nrow(plan), " candidate survey areas. Plan: ", file.path(output_dir, "survey_plan.csv"))
  if (plan_only) return(invisible(plan))
  status_path <- file.path(output_dir, "survey_status.csv")
  if (file.exists(status_path)) {
    old <- readr::read_csv(status_path, col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE)
    for (i in seq_len(nrow(plan))) {
      match <- match(plan$areasymbol[i], old$areasymbol)
      files <- file.path(output_dir, "surveys", paste0(plan$areasymbol[i],
        c(".gpkg", "_mapunits.csv", "_components.csv")))
      if (!is.na(match) && old$status[match] == "complete" && all(file.exists(files))) {
        plan$status[i] <- "complete"
        plan$n_polygons[i] <- as.integer(old$n_polygons[match])
        plan$ccap_soil_area_km2[i] <- as.numeric(old$ccap_soil_area_km2[match])
      }
      if (!is.na(match) && old$status[match] == "no_ccap_soil_overlap") {
        plan$status[i] <- "no_ccap_soil_overlap"
        plan$n_polygons[i] <- 0L
        plan$ccap_soil_area_km2[i] <- 0
      }
    }
  }
  todo <- head(which(!plan$status %in% c("complete", "no_ccap_soil_overlap")), max_surveys)
  readr::write_csv(plan, status_path)
  for (i in todo) {
    symbol <- toupper(plan$areasymbol[i])
    message("Processing ", symbol, " (", plan$areaname[i], ")")
    tryCatch({
      folder <- ccap_get_survey(symbol, file.path(root, "data_do_not_commit", "ssurgo"),
        file.path(output_dir, "downloads"))
      soils <- sf::st_read(file.path(folder, "spatial", paste0("soilmu_a_", tolower(symbol), ".shp")), quiet = TRUE)
      names(soils) <- tolower(names(soils))
      soils$mukey <- as.character(soils$mukey)
      soils$source_polygon_id <- seq_len(nrow(soils))
      clipped <- ccap_clip_soils(soils, aoi, items[[1]]$OBJECTID,
        file.path(output_dir, "noaa_tiles"))
      if (!nrow(clipped)) {
        plan$status[i] <- "no_ccap_soil_overlap"
        plan$n_polygons[i] <- 0L
        plan$ccap_soil_area_km2[i] <- 0
      } else {
        units <- ccap_read_table(folder, "mapunit", "mapunit.txt", c("mukey", "musym", "muname"))
        units <- units[units$mukey %in% clipped$mukey, ]
        components <- ccap_read_table(folder, "component", "comp.txt",
          c("mukey", "cokey", "compname", "comppct_r", "compkind", "majcompflag",
            "taxorder", "taxsuborder", "taxgrtgroup", "taxsubgrp", "taxclname",
            "hydricrating", "drainagecl", "hydgrp"))
        components <- components[components$mukey %in% clipped$mukey, ]
        components$comppct_r <- as.numeric(components$comppct_r)
        # Highest reported percentage; stable cokey tie break. Preserve ALL components too.
        dominant <- components[order(components$mukey, -components$comppct_r,
          components$cokey, na.last = TRUE), ]
        dominant <- dominant[!duplicated(dominant$mukey) & !is.na(dominant$comppct_r), ]
        names(dominant)[names(dominant) != "mukey"] <- paste0("dominant_", names(dominant)[names(dominant) != "mukey"])
        units <- dplyr::left_join(units, dominant, by = "mukey", relationship = "one-to-one")
        clipped$musym <- NULL # Use the tabular map-unit symbol and name.
        clipped <- dplyr::left_join(clipped, units, by = "mukey", relationship = "many-to-one")
        units$areasymbol <- symbol
        components$areasymbol <- symbol
        stem <- file.path(output_dir, "surveys", symbol)
        sf::st_write(clipped, paste0(stem, ".gpkg"), layer = "soil_types",
          delete_dsn = TRUE, quiet = TRUE)
        readr::write_csv(units, paste0(stem, "_mapunits.csv"))
        readr::write_csv(components, paste0(stem, "_components.csv"))
        plan$status[i] <- "complete"
        plan$n_polygons[i] <- nrow(clipped)
        plan$ccap_soil_area_km2[i] <- sum(clipped$area_m2) / 1e6
      }
      plan$detail[i] <- ""
    }, error = function(e) {
      plan$status[i] <<- "failed"
      plan$detail[i] <<- conditionMessage(e)
      message("Failed ", symbol, ": ", conditionMessage(e))
    })
    readr::write_csv(plan, status_path)
  }
  print(table(plan$status))
  message("Outputs: ", output_dir, "\nRerun the same command to resume unfinished surveys.")
  if (any(plan$status == "failed")) stop("Some surveys failed; inspect survey_status.csv and rerun.")
  invisible(plan)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  allowed <- grepl("^--(aoi|year|max-surveys|output-dir)=", args) | args %in% c("--plan", "--help")
  if (any(!allowed)) stop("Unknown argument(s): ", paste(args[!allowed], collapse = ", "))
  if ("--help" %in% args) {
    cat("Rscript scripts/02_download_ssurgo_ccap.R [--plan] [--max-surveys=1]\n",
      "  [--year=2021] [--aoi=path/to/boundary.gpkg] [--output-dir=path]\n")
  } else {
    option <- function(name, default = NULL) {
      x <- grep(paste0("^--", name, "="), args, value = TRUE)
      if (length(x) > 1L) stop("Duplicate argument: ", name)
      if (length(x)) sub(paste0("^--", name, "="), "", x) else default
    }
    run_ssurgo_ccap(aoi_path = option("aoi"), year = as.numeric(option("year", "2021")),
      plan_only = "--plan" %in% args, max_surveys = as.numeric(option("max-surveys", "Inf")),
      output_dir = option("output-dir"))
  }
}
