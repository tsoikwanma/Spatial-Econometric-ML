# ----- Library -----
library(fixest)
library(sf)
library(tidyverse)
library(spdep)
library(fixest) # https://cran.r-project.org/web/packages/fixest/vignettes/fixest_walkthrough.html
library(lmtest)
library(performance)


# ----- 1. Read the Data -----
panel <- read.csv("panel_final.csv")
tract <- st_read("Census_Tracts_2010_Population.shp")
tract <- tract %>%
  mutate(tract_id = as.integer(TRACTCE10))

affected_tracts <- c("930401", "800204", "990200", "980020")

tract <- tract %>%
  filter(!tract_id %in% affected_tracts)

# Tracts with zero total_crime across ALL years
always_zero_tracts <- panel %>%
  group_by(tract_id) %>%
  summarise(total_obs = n(),
            zero_obs  = sum(total_crime == 0),
            max_crime = max(total_crime)) %>%
  filter(max_crime == 0)

print(always_zero_tracts)
# winsorization which is < 1% here

panel <- panel %>%
  filter(!tract_id %in% always_zero_tracts$tract_id)

tract <- tract %>%
  filter(!tract_id %in% always_zero_tracts$tract_id)

# Also check singletons (only 1 observation in the group)
panel %>%
  group_by(tract_id) %>%
  filter(n() == 1)

# ----- 2. Spatial Weights Matrix (Contiguity) -----
nb_queen <- poly2nb(tract, queen = TRUE)
summary(nb_queen) # 6.01

lw_queen <- nb2listw(
  nb_queen,
  style = "W",   # row-standardized
  zero.policy = TRUE
)

summary(lw_queen)

plot(st_geometry(tract), border = "grey")
plot(nb_queen, st_coordinates(st_centroid(tract)),
     add = TRUE, col = "red")

# ----- 3. Spatial Autocorrelation (Moran's I for Contiguity W) -----
# H0 – no spatial autocorrelation (when p-value is more than alpha e.g. 0.05)
# H1 – spatial autocorrelation exists (when p-value is less than alpha e.g. 0.05)
# Standard deviate is typical form of test statistic, expressed as (MoranI – Expetation)/variance^0.5

##### for crime count total yearly #####
crime_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    crime_year = sum(total_crime, na.rm = TRUE),  # fix: was crime_count
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- crime_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(crime_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(crime_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

lag_list <- lapply(years, function(yr) {
  df <- crime_yearly %>%
    filter(year == yr) %>%
    arrange(tract_id)          # must match lw_queen tract order
  
  df$lag_crime <- lag.listw(lw_queen, df$crime_year, zero.policy = TRUE)
  df$crime_std <- as.numeric(scale(df$crime_year))
  df$lag_std   <- as.numeric(scale(df$lag_crime))
  df
})

crime_yearly_lag <- bind_rows(lag_list)

crime_yearly_lag <- crime_yearly_lag %>%
  mutate(
    moran_quad = case_when(
      crime_std >= 0 & lag_std >= 0 ~ "High–High",
      crime_std <  0 & lag_std <  0 ~ "Low–Low",
      crime_std >= 0 & lag_std <  0 ~ "High–Low",
      crime_std <  0 & lag_std >= 0 ~ "Low–High"
    ),
    moran_quad = factor(moran_quad,
                        levels = c("High–High", "Low–Low", "High–Low", "Low–High"))
  )

tract_yearly <- tract %>%
  left_join(crime_yearly_lag, by = "tract_id")

ggplot(tract_yearly) +
  geom_sf(aes(fill = moran_quad), color = NA) +
  scale_fill_manual(
    values = c(
      "High–High" = "#d7191c",
      "Low–Low"   = "#2c7bb6",
      "High–Low"  = "#fdae61",
      "Low–High"  = "#abd9e9"
    ),
    na.value = "grey85",          # tracts with no data
    name = "Moran Quadrant"
  ) +
  facet_wrap(~ year, ncol = 5) +
  labs(
    #title    = "Moran Scatterplot Maps of Annual Crime (2010 - 2019)",
    #subtitle = "Queen contiguity weights · LA Census Tracts (2020–2024)",
    caption  = "High–High / Low–Low = spatial clusters  |  High–Low / Low–High = spatial outliers"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position  = "bottom",
    strip.text       = element_text(), # face = "bold"
    panel.grid       = element_blank(),
    axis.text        = element_blank(),
    axis.ticks       = element_blank()
  )

##### for entertainment poi yearly #####
entertainment_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    entertainment_year = sum(entertainment_poi_count, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- entertainment_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(entertainment_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(entertainment_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

##### for police poi yearly #####
police_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    police_year = sum(police_station_count, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- police_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(police_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(police_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

##### for poverty yearly #####
poverty_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    poverty_year = sum(poverty_rate, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- poverty_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(poverty_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(poverty_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

##### for unemployment yearly #####
unemployment_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    unemployment_year = sum(unemployment_rate, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- unemployment_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(unemployment_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(unemployment_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

##### for housing yearly #####
housing_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    housing_year = sum(total_housing_units, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- housing_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(housing_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(housing_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05

##### for population yearly #####
population_yearly <- panel %>%
  group_by(tract_id, year) %>%
  summarise(
    population_year = sum(ambient_population, na.rm = TRUE),
    .groups = "drop"
  )

run_moran_year <- function(year_value) {
  y <- population_yearly %>%
    filter(year == year_value) %>%
    arrange(tract_id) %>%       # critical: must match order in lw_queen
    pull(population_year)
  
  moran.test(y, lw_queen, zero.policy = TRUE)
}

years <- sort(unique(population_yearly$year))
moran_results <- lapply(years, run_moran_year)
names(moran_results) <- years

moran_table <- data.frame(
  year        = years,
  moran_I     = sapply(moran_results, \(x) x$estimate["Moran I statistic"]),
  expectation = sapply(moran_results, \(x) x$estimate["Expectation"]),
  variance    = sapply(moran_results, \(x) x$estimate["Variance"]),
  p_value     = sapply(moran_results, \(x) x$p.value),
  row.names   = NULL
)

print(moran_table) # all below 0.05


# ----- 4. Baseline Panel Count Models (without Spatial Lags) -----
panel$tract_id <- as.factor(panel$tract_id)
panel$time_id     <- as.factor(panel$time_id)

m_poisson_fe <- fepois(total_crime ~ entertainment_poi_count + police_station_count + 
                         ambient_population +
                         poverty_rate + unemployment_rate + median_household_income + 
                         total_housing_units + 
                         pct_bachelors_higher | 
                         tract_id + time_id, 
                       data = panel)

m_nb_fe <- fenegbin(total_crime ~ entertainment_poi_count + police_station_count + 
                      ambient_population +
                      poverty_rate + unemployment_rate + median_household_income + 
                      total_housing_units + 
                      pct_bachelors_higher | 
                      tract_id + time_id, 
                    data = panel)
AIC(m_poisson_fe, m_nb_fe) # 196950.0 111805.9
BIC(m_poisson_fe, m_nb_fe) # 204290.1 119146.0

# LR test
lr_stat <- 2 * (logLik(m_nb_fe) - logLik(m_poisson_fe))
p_value <- pchisq(lr_stat, df = 1, lower.tail = FALSE)
cat("LR statistic:", lr_stat, "\n")
cat("p-value: <", .Machine$double.eps, "\n")
# significant so use NB

check_overdispersion(m_poisson_fe)

# Calculate the dispersion parameter manually from Poisson model
mu <- fitted(m_poisson_fe)
y <- panel$total_crime
dispersion_ratio <- sum(((y - mu)^2) / mu) / df.residual(m_poisson_fe)
cat("Dispersion Ratio:", dispersion_ratio)
# Ratio > 1: Overdispersion (common in crime data).
# Ratio = 1: Perfect Poisson fit.
# Ratio < 1: Underdispersion (rare).



# ----- 5. Spatial Panel Count Models (with Spatial Lags) -----
m_nb_fe_spatial <- fenegbin(
  total_crime ~ entertainment_poi_count + police_station_count + 
    ambient_population +
    poverty_rate + unemployment_rate + median_household_income + 
    total_housing_units + pct_bachelors_higher +
  slag_entertainment +   # spatial lag of covariates (SLX-type)
  slag_poverty +
  slag_housing + slag_police + 
  slag_unemployment |
  tract_id + time_id,
  data = panel
)

summary(m_nb_fe_spatial)
summary(m_nb_fe_spatial, vcov = ~ time_id)
summary(m_nb_fe_spatial, vcov = ~ tract_id)
summary(m_nb_fe_spatial, vcov = ~ tract_id + time_id)

# Test if spatial lags improved the model
# LR test: spatial vs non-spatial
lr_spatial <- 2 * (logLik(m_nb_fe_spatial) - logLik(m_nb_fe))
p_spatial  <- pchisq(lr_spatial, df = 5, lower.tail = FALSE)  # df = number of slag terms added
cat("LR statistic:", lr_spatial, "\n")
cat("p-value:", format(p_spatial, scientific = TRUE), "\n")

# AIC BIC comparison
AIC(m_nb_fe, m_nb_fe_spatial) # 111805.9 111759.4
BIC(m_nb_fe, m_nb_fe_spatial) # 119146.0 119135.6

##### check spatial autocorrelation
# Step 1 — add row index to panel
panel <- panel %>% mutate(row_id = row_number())

# Step 2 — extract the obs used by fixest (it stores this internally)
obs_used <- obs(m_nb_fe_spatial)   # fixest stores which obs were used

# Step 3 — create a panel subset matching model observations
panel_used <- panel[obs_used, ]

# Step 4 — attach residuals to the used subset
panel_used <- panel_used %>%
  mutate(resid = residuals(m_nb_fe_spatial))

# Step 5 — identify active tracts (those remaining after fixest dropped zeros)
active_tracts <- panel_used %>%
  distinct(tract_id) %>%
  pull(tract_id)

# Step 6 — subset shapefile to active tracts only
tract_active <- tract %>% filter(tract_id %in% active_tracts)

# Step 7 — rebuild W matrix on active tracts only
nb_queen_active <- poly2nb(tract_active, queen = TRUE)
lw_queen_active <- nb2listw(nb_queen_active, style = "W", zero.policy = TRUE)

# Step 8 — ensure panel_used is sorted to match tract_active order
tract_active_order <- tract_active$tract_id

panel_used <- panel_used %>%
  mutate(tract_id = factor(tract_id, levels = tract_active_order)) %>%
  arrange(time_id, tract_id)

moran_results <- panel_used %>%
  group_by(time_id) %>%
  group_split() %>%
  purrr::map(~{
    tryCatch(
      moran.test(.x$resid, lw_queen_active, zero.policy = TRUE),
      error = function(e) NULL
    )
  }) %>%
  purrr::compact()

print(moran_table) # all below 0.05

# Extract and summarise
moran_stats <- sapply(moran_results, function(x) x$statistic)
moran_pvals <- sapply(moran_results, function(x) x$p.value)
cat("Mean Moran's I statistic :", round(mean(moran_stats), 4), "\n")
cat("Mean p-value             :", round(mean(moran_pvals), 4), "\n")
cat("% time periods significant:", round(mean(moran_pvals < 0.05) * 100, 1), "%\n")

# "Following standard practice in count panel models with fixed effects,
#  120 census tracts (X% of sample) were excluded from estimation due to
#  zero crime counts across all observation periods. These represent
#  structurally crime-free tracts. Results should be interpreted as
#  applying to tracts with non-negligible crime activity."

# Despite inclusion of spatially lagged covariates, residual spatial autocorrelation persists in the negative binomial model (Moran's I = X, p < 0.05). This suggests the presence of substantive spatial spillover effects in crime — whereby crime in neighbouring tracts directly influences local crime levels — that cannot be captured through covariate spatial lags alone. A fully specified spatial panel count model with endogenous spatial lag would require simultaneous equation estimation methods not yet available for negative binomial panel models. This limitation motivates the use of spatial machine learning methods, which can capture these spillover patterns non-parametrically through spatially lagged crime features.
