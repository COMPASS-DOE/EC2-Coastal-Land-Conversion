# Plot completed outputs from 02_download_ssurgo_ccap.R. No downloads required.
# In RStudio, from the project directory:
#   source("scripts/03_plot_ssurgo_soil_types.R")
#   plot_ssurgo_soil_types()
#   plot_ssurgo_soil_types(field = "dominant_compname", top_n = 12)
# Terminal: Rscript scripts/03_plot_ssurgo_soil_types.R
# Sourcing this file only defines the function; it does not process any data.

plot_ssurgo_soil_types <- function(
    year = 2021,
    input_dir = NULL,
    output_dir = NULL,
    field = "dominant_taxorder",
    top_n = 12L,
    map_resolution_m = 1000,
    surveys = NULL) {
  packages <- c("sf", "terra", "dplyr", "readr", "ggplot2")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  field_labels <- c(dominant_taxorder = "Soil order", dominant_taxsuborder = "Soil suborder",
    dominant_compname = "Dominant component", muname = "Map-unit name")
  if (length(field) != 1L || !field %in% names(field_labels)) {
    stop("field must be one of: ", paste(names(field_labels), collapse = ", "))
  }
  stopifnot(length(top_n) == 1L, is.finite(top_n), top_n >= 1, top_n == as.integer(top_n),
    length(map_resolution_m) == 1L, is.finite(map_resolution_m), map_resolution_m > 0)
  root <- normalizePath(getwd())
  while (!file.exists(file.path(root, "EC2-Coastal-Land-Conversion.Rproj"))) {
    parent <- dirname(root)
    if (parent == root) stop("Run from within the project directory.")
    root <- parent
  }
  if (is.null(input_dir)) input_dir <- file.path(root, "data_do_not_commit", "ssurgo_ccap", as.character(year))
  if (is.null(output_dir)) output_dir <- file.path(input_dir, "plots")
  files <- sort(list.files(file.path(input_dir, "surveys"), pattern = "[.]gpkg$", full.names = TRUE))
  symbols <- tools::file_path_sans_ext(basename(files))
  # Only use surveys marked complete when the download manifest is available.
  status_file <- file.path(input_dir, "survey_status.csv")
  status_note <- "Available survey files only; regional download completeness not verified."
  if (file.exists(status_file)) {
    status <- readr::read_csv(status_file, col_types = readr::cols(.default = readr::col_character()),
      show_col_types = FALSE)
    keep <- toupper(symbols) %in% toupper(status$areasymbol[status$status == "complete"])
    files <- files[keep]
    symbols <- symbols[keep]
    status_note <- sprintf("Download manifest: %d pending and %d failed surveys; these are excluded.",
      sum(status$status == "pending", na.rm = TRUE), sum(status$status == "failed", na.rm = TRUE))
  }
  if (!is.null(surveys)) {
    absent <- setdiff(toupper(surveys), toupper(symbols))
    if (length(absent)) warning("No completed file for: ", paste(absent, collapse = ", "))
    keep <- toupper(symbols) %in% toupper(surveys)
    files <- files[keep]
    symbols <- symbols[keep]
  }
  if (!length(files)) stop("No completed soil GeoPackages found in ", file.path(input_dir, "surveys"))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  missing_label <- "No soil-type label"
  other_label <- "Other soil types"
  clean_label <- function(x) {
    x <- trimws(as.character(x))
    x[is.na(x) | !nzchar(x)] <- missing_label
    x
  }

  # Pass 1: aggregate polygon areas in each GeoPackage without loading geometry.
  # EPSG:5070 areas were calculated from the clipped polygons by the downloader.
  summaries <- vector("list", length(files))
  bounds <- vector("list", length(files))
  for (i in seq_along(files)) {
    message("Summarizing ", symbols[i], " (", i, "/", length(files), ")")
    query <- sprintf('SELECT "%s" AS soil_type, SUM(area_m2) AS area_m2 FROM soil_types GROUP BY "%s"', field, field)
    x <- sf::st_read(files[i], query = query, quiet = TRUE)
    x$soil_type <- clean_label(x$soil_type)
    x$areasymbol <- symbols[i]
    summaries[[i]] <- x
    # GeoPackage layer bounds allow a compact map extent without reading polygons.
    bounds[[i]] <- sf::st_read(files[i], query = paste(
      "SELECT min_x, min_y, max_x, max_y FROM gpkg_contents",
      "WHERE table_name = 'soil_types'"), quiet = TRUE)
  }
  by_survey <- dplyr::bind_rows(summaries)
  if (any(!is.finite(by_survey$area_m2) | by_survey$area_m2 < 0)) stop("Invalid polygon areas in inputs.")
  totals <- by_survey |>
    dplyr::group_by(soil_type) |>
    dplyr::summarise(area_km2 = sum(area_m2) / 1e6, .groups = "drop") |>
    dplyr::arrange(dplyr::desc(area_km2), soil_type)
  if (sum(totals$area_km2) <= 0) stop("No positive mapped area in inputs.")
  totals$percent_mapped_area <- 100 * totals$area_km2 / sum(totals$area_km2)
  largest <- head(totals$soil_type[totals$soil_type != missing_label], top_n)
  display_label <- function(x) ifelse(x == missing_label, missing_label,
    ifelse(x %in% largest, x, other_label))
  totals$map_label <- display_label(totals$soil_type)
  classes <- c(sort(largest), if (any(totals$map_label == other_label)) other_label,
    if (any(totals$map_label == missing_label)) missing_label)
  colors <- stats::setNames(grDevices::hcl.colors(length(largest), "Dark 3"), sort(largest))
  if (other_label %in% classes) colors[other_label] <- "#B9C1C8"
  if (missing_label %in% classes) colors[missing_label] <- "#E0E0E0"

  b <- dplyr::bind_rows(bounds)
  if (any(!is.finite(as.matrix(b)))) stop("Missing GeoPackage bounds; regenerate the affected file.")
  r <- map_resolution_m
  template <- terra::rast(xmin = floor(min(b$min_x) / r) * r,
    xmax = ceiling(max(b$max_x) / r) * r,
    ymin = floor(min(b$min_y) / r) * r, ymax = ceiling(max(b$max_y) / r) * r,
    resolution = r, crs = "EPSG:5070")
  if (terra::ncell(template) > 5e7) stop("Map would exceed 50 million cells; increase map_resolution_m.")
  map_values <- rep(NA_integer_, terra::ncell(template))
  # Pass 2: read one survey at a time; rasterize only for display, at cell centers.
  # Area summaries above remain based on the original polygon areas.
  for (i in seq_along(files)) {
    message("Mapping ", symbols[i], " (", i, "/", length(files), ")")
    x <- sf::st_read(files[i], query = sprintf('SELECT geom, "%s" AS soil_type FROM soil_types', field), quiet = TRUE)
    if (!nrow(x)) next
    x <- sf::st_transform(x, 5070)
    x$class_id <- match(display_label(clean_label(x$soil_type)), classes)
    v <- terra::vect(x[, "class_id", drop = FALSE])
    tile <- terra::rasterize(v, terra::crop(template, terra::ext(v), snap = "out"),
      field = "class_id", background = NA, touches = FALSE)
    values <- terra::values(tile, mat = FALSE)
    cells <- which(!is.na(values))
    if (length(cells)) {
      destination <- terra::cellFromXY(template, terra::xyFromCell(tile, cells))
      valid <- !is.na(destination)
      map_values[destination[valid]] <- as.integer(values[cells[valid]])
    }
  }
  terra::values(template) <- map_values
  names(template) <- "class_id"
  stem <- file.path(output_dir, paste0("ssurgo_", field))
  terra::writeRaster(template, paste0(stem, "_display.tif"), overwrite = TRUE,
    datatype = "INT2U", gdal = "COMPRESS=LZW")
  readr::write_csv(data.frame(class_id = seq_along(classes), soil_type = classes,
    color = unname(colors[classes])), paste0(stem, "_legend.csv"))
  readr::write_csv(totals, paste0(stem, "_area_summary.csv"))
  readr::write_csv(by_survey, paste0(stem, "_area_by_survey.csv"))
  readr::write_csv(data.frame(areasymbol = symbols, file = normalizePath(files)),
    paste0(stem, "_input_surveys.csv"))

  pixels <- terra::as.data.frame(template, xy = TRUE, na.rm = TRUE)
  pixels$soil_type <- factor(classes[pixels$class_id], levels = classes)
  label <- unname(field_labels[field])
  caption <- paste("Colors describe map units using the selected label; components are not located separately.",
    "Grey = missing label; white = no displayed soil coverage.\n", status_note)
  map <- ggplot2::ggplot(pixels, ggplot2::aes(x, y, fill = soil_type)) +
    # Missing cells leave gaps in the coordinate sequence. Explicit dimensions
    # preserve the original grid without inferring spacing, and support coord_sf.
    ggplot2::geom_tile(width = r, height = r, colour = NA) +
    ggplot2::scale_fill_manual(values = colors, limits = classes, drop = FALSE, name = label) +
    ggplot2::coord_sf(crs = sf::st_crs(5070), default_crs = sf::st_crs(5070),
      datum = sf::st_crs(4326), expand = FALSE) +
    ggplot2::labs(title = paste("SSURGO", tolower(label), "within C-CAP coverage"),
      subtitle = sprintf("%d completed surveys | Display grid: %s m | C-CAP %s", length(files), r, year),
      x = NULL, y = NULL, caption = caption) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.2),
      plot.caption = ggplot2::element_text(hjust = 0, size = 8),
      legend.text = ggplot2::element_text(size = 9))
  bars <- totals |>
    dplyr::group_by(map_label) |>
    dplyr::summarise(area_km2 = sum(area_km2), .groups = "drop")
  bars$map_label <- factor(bars$map_label, levels = bars$map_label[order(bars$area_km2)])
  chart <- ggplot2::ggplot(bars, ggplot2::aes(area_km2, map_label, fill = map_label)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = colors, guide = "none") +
    ggplot2::scale_x_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    ggplot2::labs(title = paste("Mapped area by", tolower(label)), x = "Mapped polygon area (km²)", y = NULL,
      caption = "Entire map-unit area is assigned its selected label; areas are not component-percentage weighted.\nArea is calculated from source polygons, not the display grid; overlapping surveys, if any, are counted separately.") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 8),
      panel.grid.major.y = ggplot2::element_blank())
  ggplot2::ggsave(paste0(stem, "_map.png"), map, width = 13, height = 10, dpi = 220, bg = "white")
  ggplot2::ggsave(paste0(stem, "_area.png"), chart, width = 12,
    height = max(5, 2.5 + 0.3 * length(classes)), dpi = 220, bg = "white")
  message("Plots and area summaries saved to: ", output_dir)
  invisible(list(map = map, area_chart = chart, area_summary = totals, output_dir = output_dir))
}

if (sys.nframe() == 0L) plot_ssurgo_soil_types()
