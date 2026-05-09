tract_id <- read.csv("Census_Tracts_2010_Population.csv")
tracts <- tract_id$TRACTCE10

library(censusapi)
library(dplyr)
library(tidyr)

vars <- c(
  "DP05_0001E",   # Total population (count)
  "DP05_0002E",   # Male population
  "DP05_0003E",   # Female population
  "DP03_0128PE",  # % population below poverty
  "DP03_0009PE",  # Unemployment rate
  "DP03_0062E",   # Median household income (IMPORTANT: use this, not PE)
  "DP02_0095E",   # Count non-citizens
  "DP04_0001E",   # Total housing units
  "DP04_0002PE",  # % occupied
  "DP04_0003PE",  # % vacant
  "DP02_0067PE",   # % with bachelor's+
  "DP03_0088E" # Per capita income
)

years <- 2010:2019
state_fips  <- "06"
county_fips <- "037"

get_acs_profile_year <- function(year) {
  censusapi::getCensus(
    name = "acs/acs5/profile",
    vintage = year,
    vars = c("GEO_ID", vars),
    region = "tract:*",
    regionin = paste0("state:", state_fips, "+county:", county_fips),
    key = Sys.getenv("1c28e40651cd105a2d533c04dce62a1c58533faf")
  )
}

acs_list <- lapply(years, function(y){
  df <- get_acs_profile_year(y)
  df$year <- y
  df
})

acs_all <- do.call(rbind, acs_list)

#acs_all <- acs_all %>%
#  select(-c(DP03_0128E, DP03_0009E, DP03_0062PE, DP02_0068E, DP04_0003PE, DP04_0002PE, DP04_0001PE, DP02_0097PE, DP05_0001PE, DP05_0002PE, DP05_0003PE))

acs_all <- acs_all %>%
  mutate(tract = as.character(tract))

acs_all <- acs_all %>%
  filter(tract %in% as.character(tracts))

sentinel <- -666666666 # -999999999 -888888888

acs_clean <- acs_all %>%
  mutate(across(all_of(vars),
                ~ if_else(. <= sentinel | . == -666666666L, NA_real_, as.numeric(.))))

# ── 2. Forward-fill then backward-fill within each tract × variable ───────────
#    This handles:
#      - 1 or more consecutive missing years anywhere in the 2020–2024 window
#      - fill forward first (carries earlier known value rightward),
#        then backward (carries earliest known value leftward for leading NAs)
#    If ALL 5 years are NA → remains NA for now (handled in step 3)

acs_clean <- acs_clean %>%
  arrange(tract, year) %>%
  group_by(tract) %>%
  mutate(across(all_of(vars), ~ {
    x <- .
    # forward fill
    for (i in seq_along(x)) {
      if (is.na(x[i]) && i > 1 && !is.na(x[i - 1])) x[i] <- x[i - 1]
    }
    # backward fill (handles leading NAs, e.g. 2020 missing but 2021 present)
    for (i in rev(seq_along(x))) {
      if (is.na(x[i]) && i < length(x) && !is.na(x[i + 1])) x[i] <- x[i + 1]
    }
    x
  })) %>%
  ungroup()

# ── 3. If ALL years are NA for a tract × variable → fill with 0 ──────────────
acs_clean <- acs_clean %>%
  group_by(tract) %>%
  mutate(across(all_of(vars),
                ~ if (all(is.na(.))) replace(., TRUE, 0) else .)) %>%
  ungroup()

# ── 4. Rename variables to meaningful names ───────────────────────────────────
acs_clean <- acs_clean %>%
  rename(
    total_population = DP05_0001E,
    pop_male = DP05_0002E,
    pop_female = DP05_0003E,
    poverty_rate = DP03_0128PE,
    unemployment_rate = DP03_0009PE,
    median_household_income = DP03_0062E,
    count_non_citizen = DP02_0095E,
    total_housing_units = DP04_0001E,
    occupied_units_pct = DP04_0002PE,
    vacant_units_pct = DP04_0003PE,
    pct_bachelors_higher = DP02_0067PE,
    per_capita_income = DP03_0088E
  )

# ── 5. Quick sanity check ─────────────────────────────────────────────────────
cat("Rows:", nrow(acs_clean), "\n")
cat("Tracts:", n_distinct(acs_clean$tract), "\n")
cat("Years:", sort(unique(acs_clean$year)), "\n")
cat("Remaining NAs per column:\n")
print(colSums(is.na(acs_clean)))

write.csv(acs_clean, "census_2010_2019.csv", row.names = FALSE)





# ============================================================
# Ambient Population Calculation for LA Census Tracts
# Formula: Ambient Pop = Residential Pop - Work Outflow + Work Inflow
# v2: Fixed tract matching — census has no "." (e.g. 101110)
#     work/home files have decimals (e.g. 1011.10)
#     Solution: remove "." and pad decimals to 2 digits on both sides
# ============================================================

library(tidyverse)
library(stringr)

# ============================================================
# STEP 1: Tract normalization function
#
# Converts any tract format to a plain integer-like string
# with NO dot and the decimal part zero-padded to 2 digits:
#
#   "2074"    (Los Angeles, CA)  ->  "207400"
#   "2679.01" (Los Angeles, CA)  ->  "267901"
#   "2655.21" (Los Angeles, CA)  ->  "265521"
#   "1011.10" (Los Angeles, CA)  ->  "101110"
#
# Census side (already no dot):
#   "207400"  ->  "207400"   (unchanged, already normalized)
#   "101110"  ->  "101110"   (unchanged)
# ============================================================

normalize_tract <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  
  # If there is a decimal point, split and zero-pad the decimal part to 2 digits
  has_dot <- str_detect(x, "\\.")
  
  result <- ifelse(
    has_dot,
    {
      integer_part  <- str_extract(x, "^[0-9]+")
      decimal_part  <- str_extract(x, "(?<=\\.)[0-9]+")
      # Zero-pad decimal part on the RIGHT to 2 characters
      decimal_padded <- str_pad(decimal_part, width = 2, side = "right", pad = "0")
      paste0(integer_part, decimal_padded)
    },
    x  # census tracts with no dot are already in the correct format
  )
  
  return(result)
}

# ============================================================
# STEP 2: Load Residential Population from Census
# ============================================================

census <- read.csv("census_2010_2019.csv") %>%
  mutate(tract = normalize_tract(tract))

# ============================================================
# STEP 3: Helper to parse label column from work/home CSVs
# Extracts the numeric tract portion before " (Los Angeles, CA)"
# ============================================================

parse_tract_from_label <- function(label) {
  # Extract everything before the first space (the tract number part)
  raw <- str_extract(label, "^[0-9]+\\.?[0-9]*")
  normalize_tract(raw)
}

# ============================================================
# STEP 4: Load Work-Inflow Population (from /work folder)
# ============================================================

years <- 2010:2019

work_inflow_all <- map_dfr(years, function(yr) {
  path <- file.path("work", paste0("polygon_", yr, ".csv"))
  
  if (!file.exists(path)) {
    message("Missing work inflow file: ", path)
    return(NULL)
  }
  
  read_csv(path, show_col_types = FALSE) %>%
    select(label, c000) %>%
    mutate(
      tract       = parse_tract_from_label(label),
      year        = yr,
      work_inflow = c000
    ) %>%
    select(tract, year, work_inflow)
})

# ============================================================
# STEP 5: Load Work-Outflow Population (from /home folder)
# ============================================================

work_outflow_all <- map_dfr(years, function(yr) {
  path <- file.path("home", paste0("polygon_", yr, ".csv"))
  
  if (!file.exists(path)) {
    message("Missing work outflow file: ", path)
    return(NULL)
  }
  
  read_csv(path, show_col_types = FALSE) %>%
    select(label, c000) %>%
    mutate(
      tract        = parse_tract_from_label(label),
      year         = yr,
      work_outflow = c000
    ) %>%
    select(tract, year, work_outflow)
})

# ============================================================
# STEP 6: Diagnostic — inspect parsed tract formats before joining
# ============================================================

cat("\n=== Tract overlap check ===\n")
cat("Census tracts:              ", length(census_tracts), "\n")
cat("Work inflow tracts:         ", length(inflow_tracts), "\n")
cat("Work outflow tracts:        ", length(outflow_tracts), "\n")
cat("Census ∩ inflow (matched):  ", sum(census_tracts %in% inflow_tracts), "\n")
cat("Census ∩ outflow (matched): ", sum(census_tracts %in% outflow_tracts), "\n")
cat("Census tracts NOT in inflow:", sum(!census_tracts %in% inflow_tracts), "\n")

# ============================================================
# STEP 7: Join and calculate ambient population
#
# Formula:
#   Ambient Population = Residential Population
#                        - Work Outflow (residents leaving to work elsewhere)
#                        + Work Inflow  (workers arriving from outside)
# ============================================================

census <- census %>%
  left_join(work_inflow_all,  by = c("tract", "year")) %>%
  left_join(work_outflow_all, by = c("tract", "year")) %>%
  mutate(
    work_inflow  = replace_na(work_inflow,  0),
    work_outflow = replace_na(work_outflow, 0),
    # If work_outflow > total_population (incl. when total_population is 0),
    # use work_outflow as the population floor
    total_population = if_else(
      work_outflow > total_population,
      work_outflow,
      total_population
    ),
    ambient_population = total_population - work_outflow + work_inflow
  ) %>%
  select(-c(work_inflow, work_outflow))

# ============================================================
# STEP 8: Preview and save
# ============================================================

cat("\n=== Result preview ===\n")
print(head(census, 20))

cat("\n=== Summary ===\n")
print(summary(census))

write.csv(census, "census_2010_2019.csv", row.names = FALSE)
cat("Saved to census.csv\n")
          