# Percentage of downloaded, C-CAP-clipped SSURGO mapped area by soil order.
# In RStudio, from the project directory:
#   source("scripts/04_ssurgo_soil_order_percentages.R")
#   soil_orders <- summarize_ssurgo_soil_orders()
# Sourcing this file does not read/process downloads; the function call does.
# Terminal: Rscript scripts/04_ssurgo_soil_order_percentages.R
#
# Each map unit is assigned the order of its dominant component, consistent with
# 03_plot_ssurgo_soil_types.R. This is NOT component-percentage-weighted area.
# Denominator: summed polygon area of completed surveys, including missing orders.
# Missing downloads and areas without SSURGO polygons are outside this denominator.
# Overlapping surveys, if any, are counted separately (as in the plotting script).

summarize_ssurgo_soil_orders <- function(year = 2021, input_dir = NULL, output_dir = NULL) {
  packages <- c("sf", "dplyr", "readr")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  if (is.null(input_dir)) {
    root <- normalizePath(getwd())
    while (!file.exists(file.path(root, "EC2-Coastal-Land-Conversion.Rproj"))) {
      parent <- dirname(root)
      if (parent == root) stop("Run from within the project directory, or specify input_dir.")
      root <- parent
    }
    input_dir <- file.path(root, "data_do_not_commit", "ssurgo_ccap", as.character(year))
  }
  if (is.null(output_dir)) output_dir <- file.path(input_dir, "summaries")
  files <- sort(list.files(file.path(input_dir, "surveys"), pattern = "[.]gpkg$", full.names = TRUE))
  symbols <- tools::file_path_sans_ext(basename(files))
  status_file <- file.path(input_dir, "survey_status.csv")
  if (file.exists(status_file)) {
    status <- readr::read_csv(status_file,
      col_types = readr::cols(.default = readr::col_character()), show_col_types = FALSE)
    keep <- toupper(symbols) %in% toupper(status$areasymbol[status$status == "complete"])
    files <- files[keep]
    symbols <- symbols[keep]
    message("Excluded from summary: ", sum(status$status == "pending", na.rm = TRUE),
      " pending and ", sum(status$status == "failed", na.rm = TRUE), " failed surveys.")
  } else {
    warning("No survey_status.csv found; using all available survey GeoPackages.")
  }
  if (!length(files)) stop("No completed soil GeoPackages found in ", input_dir)

  # SQL sums the stored equal-area polygon areas without loading geometry.
  parts <- vector("list", length(files))
  for (i in seq_along(files)) {
    message("Summarizing soil orders: ", symbols[i], " (", i, "/", length(files), ")")
    x <- sf::st_read(files[i], query = paste(
      "SELECT dominant_taxorder AS soil_order, SUM(area_m2) AS area_m2",
      "FROM soil_types GROUP BY dominant_taxorder"), quiet = TRUE)
    x$soil_order <- trimws(as.character(x$soil_order))
    x$soil_order[is.na(x$soil_order) | !nzchar(x$soil_order)] <- "No soil-order label"
    x$areasymbol <- symbols[i]
    parts[[i]] <- x
  }
  by_survey <- dplyr::bind_rows(parts)
  if (any(!is.finite(by_survey$area_m2) | by_survey$area_m2 < 0)) {
    stop("Invalid polygon areas found; check source GeoPackages.")
  }
  summary <- by_survey |>
    dplyr::group_by(soil_order) |>
    dplyr::summarise(area_km2 = sum(area_m2) / 1e6, .groups = "drop") |>
    dplyr::arrange(dplyr::desc(area_km2), soil_order)
  total_km2 <- sum(summary$area_km2)
  if (total_km2 <= 0) stop("No positive mapped area found.")
  summary$total_mapped_area_km2 <- total_km2
  summary$percent_mapped_area <- 100 * summary$area_km2 / total_km2
  # Keep unrounded percentages in the CSV; rounding is only for console display.
  stopifnot(abs(sum(summary$percent_mapped_area) - 100) < 1e-8)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(output_dir, "ssurgo_soil_order_percentages.csv")
  readr::write_csv(summary, path)
  readr::write_csv(data.frame(areasymbol = symbols, file = normalizePath(files)),
    file.path(output_dir, "ssurgo_soil_order_input_surveys.csv"))
  print(as.data.frame(dplyr::mutate(summary,
    area_km2 = round(area_km2, 2), total_mapped_area_km2 = round(total_mapped_area_km2, 2),
    percent_mapped_area = round(percent_mapped_area, 2))), row.names = FALSE)
  message("Saved: ", path)
  invisible(summary)
}

if (sys.nframe() == 0L) summarize_ssurgo_soil_orders()
