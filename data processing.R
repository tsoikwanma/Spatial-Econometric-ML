library(tidyverse)
library(timeDate)
library(sf)
library(lubridate)


########## For Crime ##########
crime_data <- read.csv("Crime_Data_from_2010_to_2019_20260326.csv")

crime <- crime_data %>%
  select(
    DATE.OCC, TIME.OCC, LAT, LON # Vict.Age, Vict.Sex
  ) %>%
  mutate(
    DATE.OCC = str_sub(DATE.OCC, 1, 11),
    DATE.OCC = as.Date(DATE.OCC, format = "%Y %b %d"),
    TIME.OCC = sprintf("%04d", TIME.OCC),
    hour = as.numeric(substr(TIME.OCC, 1, 2)),
    minute = as.numeric(substr(TIME.OCC, 3, 4)),
    time_occ = hm(paste(hour, minute, sep = ":"))
  ) %>%
  filter(
    DATE.OCC >= as.Date("2010-01-01") & DATE.OCC <= as.Date("2019-12-31")
  )

crime <- crime %>%
  select(DATE.OCC, LAT, LON)

########## Final ##########
tracts <- st_read("Census_Tracts_2010_Population.shp")
census <- read.csv("census_2010_2019.csv")
pois <- read.csv("la_monthly_entertainment_police_by_tract_2010_2019.csv")

# ── 1. Reproject tracts to WGS84 (to match crime LAT/LON) ────────────────────
tracts_wgs84 <- st_transform(tracts, crs = 4326)

# ── 2. Convert crime to sf object and spatial join to tract ───────────────────
crime_sf <- crime %>%
  filter(!is.na(LAT), !is.na(LON),
         LAT != 0, LON != 0) %>%
  st_as_sf(coords = c("LON", "LAT"), crs = 4326)

crime_tract <- st_join(crime_sf, tracts_wgs84[, "TRACTCE10"], join = st_within)

# ── 3. Extract year/month and aggregate crime by tract × year ─────────
crime_agg <- crime_tract %>%
  st_drop_geometry() %>%
  filter(!is.na(TRACTCE10)) %>%                      # drop crimes outside any tract
  mutate(
    year  = year(DATE.OCC),
  ) %>%
  group_by(tract_id = TRACTCE10, year) %>%
  summarise(
    total_crime       = n(),
    #night_crime       = sum(is_night,       na.rm = TRUE),
    #non_workday_crime = sum(is_non_workday, na.rm = TRUE),
    .groups = "drop"
  )

# ── 4. Build complete panel skeleton (1012 tracts × 10 years) ────────────────
all_tracts <- unique(tracts_wgs84$TRACTCE10)

panel_skeleton <- expand.grid(
  tract_id = all_tracts,
  year     = 2010:2019
) %>%
  as_tibble() %>%
  arrange(tract_id, year)

# ── 5. Add time_id (1 = 2010, 2 = 2011, etc.) ──────────────────────────
time_ref <- expand.grid(year = 2010:2019) %>%
  arrange(year) %>%
  mutate(time_id = row_number())

panel_skeleton <- panel_skeleton %>%
  left_join(time_ref, by = c("year"))

# ── 6. Join crime aggregates onto skeleton ────────────────────────────────────
panel <- panel_skeleton %>%
  left_join(crime_agg, by = c("tract_id", "year")) %>%
  mutate(across(c(total_crime), #non_workday_crime
                ~ replace_na(., 0)))

# ── 7. Aggregate monthly POIs to yearly mean, then join ──────────────────────
pois_clean <- pois %>%
  mutate(tract_id = as.character(tract_id)) %>%
  group_by(tract_id, year) %>%
  summarise(
    entertainment_poi_count = as.integer(round(mean(entertainment_poi_count, na.rm = TRUE))),
    police_station_count    = as.integer(round(mean(police_station_count,    na.rm = TRUE))),
    .groups = "drop"
  )

panel <- panel %>%
  left_join(pois_clean, by = c("tract_id", "year")) %>%
  mutate(
    entertainment_poi_count = replace_na(entertainment_poi_count, 0),
    police_station_count    = replace_na(police_station_count,    0)
  )

# ── 8. Join Census (tract × year, broadcast across 12 months) ─────────────────
census_clean <- census %>%
  mutate(tract_id = as.character(tract)) %>%
  select(-state, -county, -tract, -GEO_ID)

panel <- panel %>%
  left_join(census_clean, by = c("tract_id", "year"))

# ── 9. Final column ordering and filtering affected tracts ─────────────────────────────
panel <- panel %>%
  select(
    tract_id, year, time_id,
    total_crime, #night_crime, #non_workday_crime
    entertainment_poi_count, police_station_count,
    total_population, pop_male, pop_female,
    poverty_rate, unemployment_rate, median_household_income,
    count_non_citizen, total_housing_units,
    occupied_units_pct, vacant_units_pct, pct_bachelors_higher, per_capita_income, ambient_population
  ) %>%
  arrange(tract_id, year)

affected_tracts <- c("930401", "800204", "990200", "980020") # , "800204", "980028", "980014", "980021", "980022", "980023"

panel <- panel %>%
  filter(!tract_id %in% affected_tracts) %>%
  mutate(tract_id = as.integer(tract_id))

panel <- panel %>%
  mutate(crime_rate = total_crime / ambient_population * 1000)

# ── 10. Spatial Variables ─────────────────────────────────────────────────────
tract <- tracts %>%
  mutate(tract_id = as.integer(TRACTCE10))

affected_tracts <- c("930401", "800204", "990200", "980020")

tract <- tract %>%
  filter(!tract_id %in% affected_tracts)

# Queen contiguity weights
nb_queen  <- poly2nb(tract, queen = TRUE)
lw_queen  <- nb2listw(nb_queen, style = "W", zero.policy = TRUE)

# Tract centroids (needed for distance matrix)
tract_centroids <- st_centroid(tract) %>%
  mutate(
    cx = st_coordinates(.)[, 1],
    cy = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(tract_id, cx, cy)

panel <- panel %>%
  left_join(tract_centroids, by = "tract_id")

# ---- a. Distance to Downtown LA (lon=-118.2437, lat=34.0522) ---------------
# Project to a meter-based CRS before computing distance
downtown_sf <- st_sfc(
  st_point(c(-118.2437, 34.0522)), crs = 4326
) %>%
  st_transform(st_crs(tract))

tract_pts <- tract %>%
  st_centroid() %>%
  st_transform(st_crs(tract))

dist_downtown_m <- st_distance(tract_pts, downtown_sf)[, 1]

dist_df <- tibble(
  tract_id       = tract$tract_id,
  dist_downtown  = as.numeric(dist_downtown_m) / 1000   # km
)

panel <- panel %>% left_join(dist_df, by = "tract_id")

# ---- b. Spatial lag of crime in NEIGHBOURS and OWN ----------------
# We must compute this year-by-year using lw_queen
# NOTE: Using same-period lag of Y in a *predictive* ML model is valid only if
# we are careful about the CV split (tract-based, not row-based).
# In econometrics this would be endogenous; RF treats it as just another feature.

panel <- panel %>%
  group_by(year) %>%
  mutate(
    slag_crime_nb         = lag.listw(lw_queen, total_crime),
    slag_entertainment = lag.listw(lw_queen, entertainment_poi_count),
    slag_poverty       = lag.listw(lw_queen, poverty_rate),
    slag_housing  = lag.listw(lw_queen, total_housing_units),
    slag_police        = lag.listw(lw_queen, police_station_count),
    slag_unemployment        = lag.listw(lw_queen, unemployment_rate)
  ) %>%
  ungroup()

# ---- c. Tract crime lag (previous years) --------------------------------
panel <- panel %>%
  arrange(tract_id, year) %>%
  group_by(tract_id) %>%
  mutate(
    # current values
    crime_current        = total_crime,
    crime_nb_current     = slag_crime_nb,
    
    # backward lags
    slag1_crime       = dplyr::lag(total_crime, 1),
    slag2_crime       = dplyr::lag(total_crime, 2),
    slag1_crime_nb    = dplyr::lag(slag_crime_nb, 1),
    slag2_crime_nb    = dplyr::lag(slag_crime_nb, 2),
    
    # forward targets
    crime_plus1          = dplyr::lead(total_crime, 1)
  ) %>%
  ungroup()


# ── 11. Sanity checks ─────────────────────────────────────────────────────────
cat("=== Panel dimensions ===\n")
cat("Rows     :", nrow(panel), " (expect 1009 × 10 =", 1009 * 10, ")\n")
cat("Tracts   :", n_distinct(panel$tract_id), "\n")
cat("Time IDs :", n_distinct(panel$time_id), "(expect 10)\n")

cat("\n=== Missing values per column ===\n")
print(colSums(is.na(panel)))

cat("\n=== time_id check (first and last) ===\n")
panel %>%
  distinct(year, time_id) %>%
  arrange(time_id) %>%
  slice(c(1:5)) %>%
  print()

cat("\n=== Crime totals check ===\n")
cat("Total crimes in panel    :", sum(panel$total_crime), "\n")
cat("Total crimes in raw data :", nrow(crime_tract %>%
                                         filter(!is.na(TRACTCE10),
                                                year(DATE.OCC) %in% 2010:2019)), "\n")

# ── 12. Save ──────────────────────────────────────────────────────────────────
panel <- panel %>%
  select(-c(pop_male, pop_female, count_non_citizen, occupied_units_pct, vacant_units_pct, per_capita_income, crime_rate, cx, cy)) %>%
  arrange(tract_id, year)

write.csv(panel, "panel_final.csv", row.names = FALSE)
cat("\nSaved: panel_final.csv\n")


panel %>%
  filter(total_crime == 0) %>%
  count()
