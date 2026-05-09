# =========================
# Monthly POI aggregation to tract
# =========================

# ---- packages ----
library(sf)
library(dplyr)
library(stringr)
library(tidyr)
library(purrr)

# safer for OSM polygon centroid work
sf::sf_use_s2(FALSE)

# ---- file paths ----
tract_shp_path <- "Census_Tracts_2010_Population.shp"
output_csv <- "la_monthly_entertainment_police_by_tract_2010_2019.csv"

# ---- helper: extract tag from other_tags ----
extract_osm_tag <- function(x, key) {
  x <- ifelse(is.na(x), "", x)
  pattern <- paste0('"', key, '"=>"(.*?)"')
  stringr::str_match(x, pattern)[, 2]
}

# ---- read tract shapefile ----
tracts <- st_read(tract_shp_path, quiet = TRUE)

# make sure TRACTCE10 exists
if (!"TRACTCE10" %in% names(tracts)) {
  stop("TRACTCE10 column not found in tract shapefile.")
}

# keep only tract id + geometry, and force tract id to character
tracts <- tracts %>%
  mutate(TRACTCE10 = as.character(TRACTCE10)) %>%
  select(TRACTCE10)

# transform to WGS84 if needed
tracts <- st_transform(tracts, 4326)

# ---- find all monthly GPKG files ----
gpkg_files <- list.files(
  pattern = "^poi_\\d{4}_m\\d{2}\\.gpkg$",
  full.names = TRUE
)

if (length(gpkg_files) == 0) {
  stop("No monthly GPKG files found. Expected files like poi_2010_m01.gpkg")
}

# sort files in chronological order
gpkg_files <- sort(gpkg_files)

# ---- function to process one monthly GPKG ----
process_monthly_poi <- function(gpkg_file, tracts) {
  
  message("Processing: ", basename(gpkg_file))
  
  # extract year/month from filename
  m <- stringr::str_match(basename(gpkg_file), "^poi_(\\d{4})_m(\\d{2})\\.gpkg$")
  year_val <- as.integer(m[2])
  month_val <- as.integer(m[3])
  
  # list available layers
  lyr_info <- st_layers(gpkg_file)
  lyr_names <- lyr_info$name
  
  # read points if present
  if ("points" %in% lyr_names) {
    pts <- st_read(gpkg_file, layer = "points", quiet = TRUE)
  } else {
    pts <- NULL
  }
  
  # read multipolygons if present
  if ("multipolygons" %in% lyr_names) {
    polys <- st_read(gpkg_file, layer = "multipolygons", quiet = TRUE)
  } else {
    polys <- NULL
  }
  
  # convert polygons to centroids
  if (!is.null(polys) && nrow(polys) > 0) {
    polys_centroid <- st_centroid(polys)
  } else {
    polys_centroid <- NULL
  }
  
  # combine point-like POIs
  poi <- bind_rows(pts, polys_centroid)
  
  # if empty, return empty monthly table
  if (is.null(poi) || nrow(poi) == 0) {
    return(
      tibble(
        tract_id = character(),
        year = integer(),
        month = integer(),
        entertainment_poi_count = integer(),
        police_station_count = integer()
      )
    )
  }
  
  # set active geometry column
  if ("geom" %in% names(poi)) {
    st_geometry(poi) <- "geom"
  }
  
  # make sure standard tag columns exist
  for (nm in c("amenity", "leisure", "shop", "tourism", "other_tags", "osm_id")) {
    if (!nm %in% names(poi)) {
      poi[[nm]] <- NA
    }
  }
  
  # recover tags from other_tags when missing
  poi <- poi %>%
    mutate(
      amenity = ifelse(is.na(amenity), extract_osm_tag(other_tags, "amenity"), amenity),
      leisure = ifelse(is.na(leisure), extract_osm_tag(other_tags, "leisure"), leisure),
      shop    = ifelse(is.na(shop),    extract_osm_tag(other_tags, "shop"),    shop),
      tourism = ifelse(is.na(tourism), extract_osm_tag(other_tags, "tourism"), tourism)
    )
  
  # assign tract by spatial join
  poi_tract <- st_join(
    poi,
    tracts,
    join = st_within,
    left = FALSE
  )
  
  # if no POIs fall within tracts, return empty monthly table
  if (nrow(poi_tract) == 0) {
    return(
      tibble(
        tract_id = character(),
        year = integer(),
        month = integer(),
        entertainment_poi_count = integer(),
        police_station_count = integer()
      )
    )
  }
  
  # classify police vs entertainment
  # entertainment_poi_count = all extracted POIs except amenity=police
  monthly_counts <- poi_tract %>%
    st_drop_geometry() %>%
    mutate(
      tract_id = as.character(TRACTCE10),
      is_police = if_else(amenity == "police", 1L, 0L),
      is_entertainment = if_else(amenity == "police", 0L, 1L)
    ) %>%
    group_by(tract_id) %>%
    summarise(
      entertainment_poi_count = sum(is_entertainment, na.rm = TRUE),
      police_station_count = sum(is_police, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      year = year_val,
      month = month_val
    ) %>%
    select(tract_id, year, month, entertainment_poi_count, police_station_count)
  
  monthly_counts
}

# ---- run over all monthly files ----
monthly_results <- purrr::map_dfr(
  gpkg_files,
  process_monthly_poi,
  tracts = tracts
)

# ---- build complete tract x month panel ----
all_tracts <- tracts %>%
  st_drop_geometry() %>%
  transmute(tract_id = as.character(TRACTCE10)) %>%
  distinct()

all_months <- tidyr::expand_grid(
  year = 2010:2019,
  month = 1:12
)

panel_grid <- tidyr::crossing(
  all_tracts,
  all_months
)

final_panel <- panel_grid %>%
  left_join(monthly_results, by = c("tract_id", "year", "month")) %>%
  mutate(
    entertainment_poi_count = replace_na(entertainment_poi_count, 0L),
    police_station_count = replace_na(police_station_count, 0L)
  ) %>%
  arrange(tract_id, year, month)

# ---- optional sanity checks ----
cat("Number of tracts in shapefile:", n_distinct(final_panel$tract_id), "\n")
cat("Expected rows =", n_distinct(final_panel$tract_id) * 60, "\n")
cat("Actual rows   =", nrow(final_panel), "\n")

# ---- save CSV ----
write.csv(final_panel, output_csv, row.names = FALSE)

cat("Saved:", output_csv, "\n")
