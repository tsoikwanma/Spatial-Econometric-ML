# =============================================================================
# EDA: City of Los Angeles Crime Panel Data (2010–2019)
# 1,008 Census Tracts | Target: total_crime
# =============================================================================

# --- 0. LIBRARIES -------------------------------------------------------------
library(tidyverse)
library(sf)
library(ggplot2)
library(scales)
library(patchwork)
library(viridis)
library(corrplot)
library(moments)    # skewness, kurtosis
library(knitr)      # for kable tables
library(cowplot)
library(grid)

# --- 1. DATA LOADING ----------------------------------------------------------
panel <- read.csv("panel_final.csv")
tract <- st_read("Census_Tracts_2010_Population.shp")

tract <- tract %>%
  mutate(tract_id = as.integer(TRACTCE10))

affected_tracts <- c("930401", "800204", "990200", "980020")

tract <- tract %>%
  filter(!tract_id %in% affected_tracts)

# Basic type enforcement
panel <- panel %>%
  mutate(
    tract_id = as.factor(tract_id),
    year     = as.integer(year)
  )

# 1A. Total crime count per year (bar chart)
yearly_total <- panel %>%
  group_by(year) %>%
  summarise(total = sum(total_crime, na.rm = TRUE), .groups = "drop")

p1a <- ggplot(yearly_total, aes(x = factor(year), y = total, fill = factor(year))) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = comma(total)), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_viridis_d(option = "C", begin = 0.15, end = 0.85) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(
    title    = "Total Crime Count Across All Census Tracts by Year (2010 - 2019)",
    x        = "Year",
    y        = "Total Crime Count"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray40"),
    axis.title    = element_text(face = "bold"),
    panel.grid.major.x = element_blank()
  )

print(p1a)

# 1B. Distribution of total_crime (per tract-year observation)
# Compute mean and median for annotation
crime_mean   <- mean(panel$total_crime, na.rm = TRUE)
crime_median <- median(panel$total_crime, na.rm = TRUE)

p1b <- ggplot(panel, aes(x = total_crime)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "#2166ac", color = "white", alpha = 0.85) +
  geom_density(color = "#d6604d", linewidth = 1.1, adjust = 1.5) +
  geom_vline(xintercept = crime_mean,   linetype = "dashed",
             color = "#d6604d", linewidth = 0.9) +
  geom_vline(xintercept = crime_median, linetype = "dotted",
             color = "#1a9641", linewidth = 0.9) +
  annotate("text", x = crime_mean   + 30, y = Inf, vjust = 1.5,
           label = paste0("Mean = ", round(crime_mean, 1)),
           color = "#d6604d", size = 3.5) +
  annotate("text", x = crime_median - 30, y = Inf, vjust = 3,
           label = paste0("Median = ", round(crime_median, 1)),
           color = "#1a9641", size = 3.5, hjust = 1) +
  scale_x_continuous() +
  labs(
    title    = "Distribution of Total Crime Count",
    #subtitle = "Histogram with kernel density overlay",
    x        = "Total Crime Count",
    y        = "Density") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(size = 12),
    #plot.subtitle = element_text(color = "gray40"),
    #axis.title    = element_text(face = "bold")
  )

print(p1b)

hist(panel$total_crime)

# Log-transformed distribution
p1b_log <- ggplot(panel, aes(x = log1p(total_crime))) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "#4393c3", color = "white", alpha = 0.85) +
  geom_density(color = "#d6604d", linewidth = 1.1, adjust = 1.5) +
  labs(
    title    = "Distribution of log(1 + Total Crime Count)",
    subtitle = "Log-transformation for count data normality check",
    x        = "log(1 + Total Crime)",
    y        = "Density"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    axis.title  = element_text(face = "bold")
  )

print(p1b_log)



# 1C. Descriptive Statistics for total_crime
desc_stats <- panel %>%
  summarise(
    N             = n(),
    Mean          = round(mean(total_crime, na.rm = TRUE), 2),
    Median        = round(median(total_crime, na.rm = TRUE), 2),
    SD            = round(sd(total_crime, na.rm = TRUE), 2),
    Variance      = round(var(total_crime, na.rm = TRUE), 2),
    Min           = min(total_crime, na.rm = TRUE),
    Max           = max(total_crime, na.rm = TRUE),
    Q1            = round(quantile(total_crime, 0.25, na.rm = TRUE), 2),
    Q3            = round(quantile(total_crime, 0.75, na.rm = TRUE), 2),
    IQR           = round(IQR(total_crime, na.rm = TRUE), 2),
    Skewness      = round(skewness(total_crime, na.rm = TRUE), 4),
    Kurtosis      = round(kurtosis(total_crime, na.rm = TRUE), 4),
    Overdispersion = round(var(total_crime, na.rm = TRUE) / mean(total_crime, na.rm = TRUE), 4)
    # Overdispersion ratio > 1 suggests negative binomial may be preferred over Poisson
  )

# Print as a readable table
kable(t(desc_stats), col.names = c("Value"),
      caption = "Descriptive Statistics: total_crime (per tract-year)")

vars_to_summarise <- c(
  "total_crime",
  "poverty_rate",
  "unemployment_rate",
  "median_household_income",
  "total_housing_units",
  "pct_bachelors_higher",
  "ambient_population",
  "entertainment_poi_count",
  "police_station_count"
)

desc_stats_all <- map_dfr(vars_to_summarise, function(v) {
  x <- panel[[v]]
  
  tibble(
    Variable  = v,
    Mean      = round(mean(x, na.rm = TRUE), 2),
    Median    = round(median(x, na.rm = TRUE), 2),
    SD        = round(sd(x, na.rm = TRUE), 2),
    Variance  = round(var(x, na.rm = TRUE), 2),
    Min       = round(min(x, na.rm = TRUE), 2),
    Max       = round(max(x, na.rm = TRUE), 2),
    Q1        = round(quantile(x, 0.25, na.rm = TRUE, names = FALSE), 2),
    Q3        = round(quantile(x, 0.75, na.rm = TRUE, names = FALSE), 2),
    IQR       = round(IQR(x, na.rm = TRUE), 2))
}) %>%
  mutate(
    Variable = c(
      "Total crime",
      "Poverty rate",
      "Unemployment rate",
      "Median household income",
      "Total housing units",
      "Bachelor's or higher (%)",
      "Ambient population",
      "Entertainment POI count",
      "Police station count"
    )
  )

kable(
  desc_stats_all,
  caption = "Descriptive statistics for selected variables (full panel dataset)"
)

# Yearly descriptive summary
yearly_desc <- panel %>%
  group_by(year) %>%
  summarise(
    Total  = sum(total_crime, na.rm = TRUE),
    Mean   = round(mean(total_crime, na.rm = TRUE), 2),
    Median = round(median(total_crime, na.rm = TRUE), 2),
    SD     = round(sd(total_crime, na.rm = TRUE), 2),
    Min    = min(total_crime, na.rm = TRUE),
    Max    = max(total_crime, na.rm = TRUE),
    Variance      = round(var(total_crime, na.rm = TRUE), 2),
    Q1            = round(quantile(total_crime, 0.25, na.rm = TRUE), 2),
    Q3            = round(quantile(total_crime, 0.75, na.rm = TRUE), 2),
    IQR           = round(IQR(total_crime, na.rm = TRUE), 2)
    #.groups = "drop"
  )

kable(yearly_desc, caption = "Yearly Descriptive Statistics: total_crime")

# Visualise yearly mean ± SD
p1c <- ggplot(yearly_desc, aes(x = year, y = Mean)) +
  geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD), fill = "#abd9e9", alpha = 0.5) +
  geom_line(color = "#2c7bb6", linewidth = 1.2) +
  geom_point(color = "#2c7bb6", size = 3) +
  geom_point(aes(y = Median), color = "#d7191c", size = 2.5, shape = 17) +
  scale_x_continuous(breaks = 2010:2019) +
  labs(
    title    = "Yearly Mean (±SD) and Median of Total Crime per Tract",
    caption = "Blue line = Mean ± SD band; Red triangles = Median",
    x        = "Year",
    y        = "Crime Count per Tract"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    axis.title  = element_text(face = "bold"),
    panel.grid.minor.x = element_blank()
  )

print(p1c)



# Boxplot of total_crime by year
p1c_box <- ggplot(panel, aes(x = factor(year), y = total_crime, fill = factor(year))) +
  geom_boxplot(outlier.shape = 21, outlier.size = 0.8,
               outlier.alpha = 0.4, show.legend = FALSE) +
  scale_fill_viridis_d(option = "D", begin = 0.1, end = 0.9) +
  scale_y_continuous(labels = comma) +
  labs(
    title    = "Distribution of Total Crime Count by Year (per Census Tract)",
    x        = "Year",
    y        = "Total Crime Count"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    axis.title  = element_text(face = "bold"),
    panel.grid.major.x = element_blank()
  )

print(p1c_box)



# 1D. Heatmap: Yearly crime by census tract (2 rows × 5 columns, 2010–2019)
panel <- read.csv("panel_final.csv")
panel <- panel %>%
  mutate(
    tract_id = as.integer(tract_id),
    year = as.integer(year)
  )

tract <- tract %>%
  mutate(tract_id = as.integer(TRACTCE10))

p1d_data <- tract %>%
  left_join(panel, by = "tract_id")
# Result: one row per tract × year (1,008 tracts × 10 years = 10,080 sf rows)

p1d <- ggplot(p1d_data) +
  geom_sf(aes(fill = total_crime), color = NA) +
  facet_wrap(~ year, nrow = 2, ncol = 5) +
  scale_fill_viridis_c(
    option = "magma",
    trans = "sqrt",   # helps if crime counts are skewed
    name = "Total crime"
  ) +
  #labs(
    #title = "Crime distribution across LA census tracts (2010–2019)") +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

print(p1d)

# 1E. Heatmap: Yearly crime by census tract (2 rows × 5 columns, 2010–2019)
vars_to_map <- c(
  "poverty_rate",
  "unemployment_rate",
  "median_household_income",
  "pct_bachelors_higher",
  "total_housing_units",
  "ambient_population",
  "entertainment_poi_count",
  "police_station_count"
)

tract_avg <- panel %>%
  group_by(tract_id) %>%
  summarise(
    across(all_of(vars_to_map), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

map_data <- tract %>%
  left_join(tract_avg, by = "tract_id")

make_map <- function(data, var, title_text, trans_type = "identity") {
  ggplot(data) +
    geom_sf(
      aes(fill = .data[[var]]),
      color = "grey65",
      size = 0.08
    ) +
    scale_fill_viridis_c(
      option = "magma",
      trans = trans_type,
      na.value = "white"
    ) +
    labs(title = title_text) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        #face = "bold",
        size = 12
      ),
      legend.position = "none",
      plot.margin = ggplot2::margin(2, 2, 2, 2, unit = "pt")
    )
}

p1 <- make_map(map_data, "poverty_rate",            "Poverty rate")
p2 <- make_map(map_data, "unemployment_rate",       "Unemployment rate")
p3 <- make_map(map_data, "median_household_income",       "Median household income")
p4 <- make_map(map_data, "pct_bachelors_higher",             "People with bachelor’s degree or higher")
p5 <- make_map(map_data, "total_housing_units",     "Total housing units")
p6 <- make_map(map_data, "ambient_population",      "Ambient population")
p7 <- make_map(map_data, "entertainment_poi_count", "Entertainment POI count")
p8 <- make_map(map_data, "police_station_count",    "Police station count")

legend_df <- data.frame(
  x = seq(0, 1, length.out = 200),
  y = 1,
  z = seq(0, 1, length.out = 200)
)

legend_plot <- ggplot(legend_df, aes(x = x, y = y, fill = z)) +
  geom_tile() +
  scale_fill_viridis_c(
    option = "magma",
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("Low", "High"),
    name = NULL,
    guide = guide_colorbar(
      direction = "horizontal",
      title.position = "top",
      label.position = "bottom",
      barwidth = unit(10, "cm"),
      barheight = unit(0.5, "cm")
    )
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 11)
  )

legend_grob <- get_legend(legend_plot)

maps_grid <- plot_grid(
  p1, p2, p3, p4,
  p5, p6, p7, p8,
  ncol = 4,
  align = "hv"
)

title_grob <- ggdraw() +
  draw_label(
    "Average across years in census tract",
    #fontface = "bold",
    size = 20
  )

p1e <- plot_grid(
  ggdraw(),
  maps_grid,
  legend_grob,
  ncol = 1,
  rel_heights = c(0.08, 1, 0.08)
)

print(p1e)


# =============================================================================
# SECTION 2 — PREDICTOR EDA
# =============================================================================

# Numeric predictors (excluding IDs, year)
numeric_vars <- c(
  "total_crime",
  "poverty_rate", "unemployment_rate",
  "median_household_income",
  "total_housing_units",
  "pct_bachelors_higher", "ambient_population",
  "entertainment_poi_count", "police_station_count"
)

# -----------------------------------------------------------------------------
# 2A. Correlation heatmap (numeric predictors vs total_crime)
# -----------------------------------------------------------------------------
cor_data <- panel %>%
  select(all_of(numeric_vars)) %>%
  drop_na()

cor_matrix <- cor(cor_data, use = "complete.obs", method = "pearson")

# Full correlation heatmap
corrplot(
  cor_matrix,
  method      = "color",
  type        = "lower",
  order       = "hclust",
  tl.cex      = 0.75,
  tl.col      = "black",
  addCoef.col = "black",
  number.cex  = 0.45,
  col         = colorRampPalette(c("#d73027", "white", "#1a9641"))(200)
  #title       = "Pearson Correlation Matrix",
  #mar         = c(0, 0, 2, 0)
)

# Correlations with total_crime specifically (bar chart)
cor_with_target <- sort(cor_matrix["total_crime", -which(colnames(cor_matrix) == "total_crime")])

cor_df <- data.frame(
  variable    = names(cor_with_target),
  correlation = as.numeric(cor_with_target)
) %>%
  mutate(direction = ifelse(correlation >= 0, "Positive", "Negative"))

p2a <- ggplot(cor_df, aes(x = reorder(variable, correlation),
                          y = correlation, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "solid", color = "gray30") +
  geom_text(aes(label = round(correlation, 2),
                hjust = ifelse(correlation >= 0, -0.15, 1.15)),
            size = 3.2) +
  coord_flip() +
  scale_fill_manual(values = c("Positive" = "#2166ac", "Negative" = "#d6604d")) +
  scale_y_continuous(limits = c(-0.7, 0.7), labels = number_format(accuracy = 0.1)) +
  labs(
    title    = "Pearson Correlation of Predictors with Total Crime (Sorted by correlation magnitude)",
    #subtitle = "Sorted by correlation magnitude",
    x        = NULL, y = "Pearson r",
    fill     = "Direction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    axis.title  = element_text(face = "bold"),
    legend.position = "bottom"
  )

print(p2a)



# -----------------------------------------------------------------------------
# 2B. Distributions of all numeric predictors (faceted histograms)
# -----------------------------------------------------------------------------
panel_long <- panel %>%
  select(all_of(setdiff(numeric_vars, "total_crime"))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "value")

p2b <- ggplot(panel_long, aes(x = value)) +
  geom_histogram(bins = 40, fill = "#4393c3", color = "white", alpha = 0.85) +
  facet_wrap(~ variable, scales = "free", ncol = 4) +
  scale_x_continuous(labels = label_number(scale_cut = cut_short_scale())) +
  labs(
    title    = "Distributions of All Numeric Predictors",
    subtitle = "Each panel uses independent axis scales",
    x = NULL, y = "Count"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title  = element_text(face = "bold", size = 13),
    strip.text  = element_text(face = "bold", size = 8),
    axis.text.x = element_text(size = 7)
  )

print(p2b)


# -----------------------------------------------------------------------------
# 2C. Scatter plots: Key predictors vs total_crime
# -----------------------------------------------------------------------------
key_predictors <- c("poverty_rate", "unemployment_rate",
                    "median_household_income", "total_population",
                    "ambient_population",
                    "pct_bachelors_higher")

panel_scatter <- panel %>%
  select(total_crime, all_of(key_predictors)) %>%
  pivot_longer(-total_crime, names_to = "variable", values_to = "value")

p2c <- ggplot(panel_scatter, aes(x = value, y = total_crime)) +
  geom_point(alpha = 0.12, size = 0.8, color = "#2166ac") +
  geom_smooth(method = "loess", se = TRUE,
              color = "#d6604d", fill = "#fdae61", linewidth = 1) +
  facet_wrap(~ variable, scales = "free_x", ncol = 4) +
  scale_y_continuous(labels = comma) +
  scale_x_continuous(labels = label_number(scale_cut = cut_short_scale())) +
  labs(
    title    = "Scatter Plots: Key Predictors vs Total Crime",
    subtitle = "LOESS smoother in red; shaded = 95% CI",
    x = NULL, y = "Total Crime Count"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title  = element_text(face = "bold", size = 13),
    strip.text  = element_text(face = "bold", size = 8),
    axis.text.x = element_text(size = 7)
  )

print(p2c)



# -----------------------------------------------------------------------------
# 2D. Night crime vs total crime — proportion analysis
# -----------------------------------------------------------------------------
panel <- panel %>%
  mutate(night_crime_pct = night_crime / total_crime * 100)

p2d <- ggplot(panel, aes(x = total_crime, y = night_crime)) +
  geom_point(alpha = 0.15, size = 0.8, color = "#4d004b") +
  geom_smooth(method = "lm", color = "#ce1256", linewidth = 1.1) +
  scale_x_continuous(labels = comma) +
  scale_y_continuous(labels = comma) +
  labs(
    title    = "Night Crime vs Total Crime (per Tract-Year)",
    subtitle = "Strong linear relationship expected",
    x        = "Total Crime Count",
    y        = "Night Crime Count"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

p2d_pct <- ggplot(panel, aes(x = factor(year), y = night_crime_pct)) +
  geom_boxplot(fill = "#8c6bb1", alpha = 0.7,
               outlier.shape = 21, outlier.size = 0.7) +
  scale_x_discrete() +
  labs(
    title    = "Night Crime as % of Total Crime by Year",
    x        = "Year",
    y        = "Night Crime (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

p2d_combined <- p2d + p2d_pct
print(p2d_combined)
ggsave("plot_10_night_crime_analysis.png", p2d_combined,
       width = 14, height = 6, dpi = 300)


# -----------------------------------------------------------------------------
# 2E. POI and Police Station counts — frequency tables
# -----------------------------------------------------------------------------
p2e_poi <- panel %>%
  count(year, entertainment_poi_count) %>%
  ggplot(aes(x = factor(entertainment_poi_count), y = n, fill = factor(year))) +
  geom_col(position = "dodge") +
  scale_fill_viridis_d(name = "Year") +
  labs(
    title = "Entertainment POI Count Distribution by Year",
    x = "Entertainment POI Count", y = "Number of Tracts"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

p2e_police <- panel %>%
  count(year, police_station_count) %>%
  ggplot(aes(x = factor(police_station_count), y = n, fill = factor(year))) +
  geom_col(position = "dodge") +
  scale_fill_viridis_d(name = "Year") +
  labs(
    title = "Police Station Count Distribution by Year",
    x = "Police Station Count", y = "Number of Tracts"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p2e_poi / p2e_police)


# =============================================================================
# SECTION 3 — PANEL STRUCTURE & TEMPORAL TRENDS
# =============================================================================

# -----------------------------------------------------------------------------
# 3A. Temporal trend: Mean crime over time for selected percentile tracts
# -----------------------------------------------------------------------------
tract_quantile <- panel %>%
  group_by(tract_id) %>%
  summarise(avg = mean(total_crime), .groups = "drop") %>%
  mutate(grp = case_when(
    avg >= quantile(avg, 0.90) ~ "Top 10% (High Crime)",
    avg <= quantile(avg, 0.10) ~ "Bottom 10% (Low Crime)",
    TRUE ~ "Middle 80%"
  ))

panel_trend <- panel %>%
  left_join(tract_quantile %>% select(tract_id, grp), by = "tract_id") %>%
  group_by(year, grp) %>%
  summarise(mean_crime = mean(total_crime), .groups = "drop")

p3a <- ggplot(panel_trend, aes(x = year, y = mean_crime,
                               color = grp, group = grp)) +
  geom_line(linewidth = 1.3) +
  geom_point(size = 3) +
  scale_color_manual(values = c(
    "Top 10% (High Crime)"  = "#d73027",
    "Middle 80%"            = "#4dac26",
    "Bottom 10% (Low Crime)"= "#4575b4"
  )) +
  scale_x_continuous(breaks = 2010:2019) +
  scale_y_continuous(labels = comma) +
  labs(
    title    = "Temporal Crime Trends by Tract Crime Level",
    subtitle = "Mean crime count by tract quintile group, 2010–2019",
    x        = "Year", y = "Mean Crime Count",
    color    = "Tract Group"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    legend.position = "bottom"
  )

print(p3a)



# -----------------------------------------------------------------------------
# 3B. Spatial map: Mean total crime per tract (2010–2019 average)
# -----------------------------------------------------------------------------
tract_avg_crime <- panel %>%
  group_by(tract_id) %>%
  summarise(mean_crime = mean(total_crime), .groups = "drop") %>%
  mutate(tract_id = as.integer(as.character(tract_id)))

tract_map <- tract %>%
  left_join(tract_avg_crime, by = "tract_id")

p3b <- ggplot(tract_map) +
  geom_sf(aes(fill = mean_crime), color = NA) +
  scale_fill_viridis_c(
    option   = "inferno",
    name     = "Mean Annual\nCrime Count",
    labels   = comma,
    na.value = "grey80"
  ) +
  labs(
    title    = "Spatial Distribution of Mean Annual Crime Count",
    subtitle = "Average over 2010–2019 per census tract, City of Los Angeles",
    caption  = "Source: LA Crime Panel Data"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(color = "gray40", hjust = 0.5),
    legend.position = "right"
  )

print(p3b)



# -----------------------------------------------------------------------------
# 3D. Between-tract vs within-tract variance decomposition
# -----------------------------------------------------------------------------
panel_int <- panel %>%
  mutate(tract_id_int = as.integer(as.character(tract_id)))

grand_mean <- mean(panel$total_crime)

variance_decomp <- panel_int %>%
  group_by(tract_id) %>%
  summarise(
    tract_mean    = mean(total_crime),
    within_var    = var(total_crime),
    n             = n(),
    .groups       = "drop"
  ) %>%
  summarise(
    between_variance = var(tract_mean),
    within_variance  = mean(within_var, na.rm = TRUE),
    total_variance   = var(panel$total_crime)
  ) %>%
  mutate(
    pct_between = round(between_variance / total_variance * 100, 2),
    pct_within  = round(within_variance  / total_variance * 100, 2)
  )

kable(variance_decomp,
      caption = "Variance Decomposition: Between-Tract vs Within-Tract")


# =============================================================================
# SECTION 4 — OVERDISPERSION TEST (critical for count model selection)
# =============================================================================

# Variance-to-mean ratio per year
dispersion_test <- panel %>%
  group_by(year) %>%
  summarise(
    mean  = mean(total_crime),
    var   = var(total_crime),
    ratio = round(var / mean, 3),
    .groups = "drop"
  )

kable(dispersion_test,
      caption = "Overdispersion Check: Variance-to-Mean Ratio by Year
      (ratio >> 1 suggests Negative Binomial over Poisson)")

p4 <- ggplot(dispersion_test, aes(x = factor(year), y = ratio)) +
  geom_col(fill = "#8856a7", width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 1) +
  geom_text(aes(label = ratio), vjust = -0.5, size = 3.5, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  annotate("text", x = 0.7, y = 1.1, label = "Poisson threshold (= 1)",
           color = "red", size = 3, hjust = 0) +
  labs(
    title    = "Overdispersion Ratio (Variance/Mean) of Total Crime by Year",
    subtitle = "Values >> 1 indicate overdispersion → favors Negative Binomial model",
    x = "Year", y = "Var / Mean"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 13),
    panel.grid.major.x = element_blank()
  )

print(p4)


