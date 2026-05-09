# ==============================================================================
# Compare 2019 Actual Crime vs XGB Predicted Crime
# Contextual vs Spatio-temporal models
# Shared legend, same colour scale
# ==============================================================================

# ---- 0. Setup ----

library(tidyverse)
library(sf)
library(ggplot2)
library(viridis)
library(patchwork)
library(scales)

# Set your working directory

# ---- 1. Load saved model results ----
# Make sure these files actually exist.
# In your original scripts, the save() lines are currently commented out.
# If needed, go back to each model script and uncomment:
# save(xgb_expanding_ctx_results, file = "xgb_expanding_ctx_results.RData")
# save(xgb_expanding_st_results,  file = "xgb_expanding_st_results.RData")

load("xgb_expanding_ctx_results.RData")
load("xgb_expanding_st_results.RData")

# ---- 2. Extract full 2019 map objects ----

ctx_map <- xgb_expanding_ctx_results$full_2019$map_sf
st_map  <- xgb_expanding_st_results$full_2019$map_sf

# Quick checks
stopifnot(inherits(ctx_map, "sf"))
stopifnot(inherits(st_map, "sf"))

stopifnot("tract_id" %in% names(ctx_map))
stopifnot("tract_id" %in% names(st_map))
stopifnot("actual_2019" %in% names(ctx_map))
stopifnot("predicted_2019" %in% names(ctx_map))
stopifnot("predicted_2019" %in% names(st_map))

# ---- 3. Build one combined sf object ----
# Use contextual map as the base because it already contains geometry and actual_2019.
# Join the ST prediction by tract_id.

compare_sf <- ctx_map %>%
  select(
    tract_id,
    actual_2019,
    pred_ctx_2019 = predicted_2019,
    geometry
  ) %>%
  left_join(
    st_map %>%
      st_drop_geometry() %>%
      select(
        tract_id,
        pred_st_2019 = predicted_2019
      ),
    by = "tract_id"
  )

# ---- 4. Convert to long format for faceted mapping ----

compare_long <- compare_sf %>%
  pivot_longer(
    cols = c(actual_2019, pred_ctx_2019, pred_st_2019),
    names_to = "map_type",
    values_to = "crime_count"
  ) %>%
  mutate(
    map_type = factor(
      map_type,
      levels = c("pred_ctx_2019", "actual_2019", "pred_st_2019"),
      labels = c(
        "XGBoost Contextual\nPredicted 2019 Crime Count",
        "Observed\nActual 2019 Crime Count",
        "XGBoost Spatio-temporal\nPredicted 2019 Crime Count"
      )
    )
  )

# ---- 5. Define one shared colour scale ----
# This makes the three maps directly comparable.

common_limits <- range(compare_long$crime_count, na.rm = TRUE)

# Optional: if one extreme tract makes the map too dark, use quantile limits instead.
# Uncomment these two lines if you prefer a less outlier-driven scale:
# common_limits <- quantile(compare_long$crime_count, probs = c(0.01, 0.99), na.rm = TRUE)
# compare_long$crime_count <- pmin(pmax(compare_long$crime_count, common_limits[1]), common_limits[2])

common_breaks <- pretty(common_limits, n = 5)

# ---- 6. Make 3-panel map with shared legend at bottom ----

p_compare <- ggplot(compare_long) +
  geom_sf(aes(fill = crime_count), color = NA) +
  facet_wrap(~ map_type, nrow = 1) +
  scale_fill_viridis_c(
    name = "Crime Count",
    option = "plasma",
    limits = common_limits,
    breaks = common_breaks,
    na.value = "grey85"
  ) +
  labs(
    #title = "Observed and Predicted 2019 Crime Counts Across Census Tracts",
    #subtitle = "Same colour scale for all three maps: contextual prediction, observed crime, and spatio-temporal prediction",
    caption = "Full 2019 all complete-case tract maps are for spatial comparison / robustness checking only"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, color = "grey35", hjust = 0.5),
    plot.caption = element_text(size = 8, color = "grey45", hjust = 0.5),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "bottom",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.key.width = unit(2.8, "cm"),
    panel.spacing = unit(0.4, "cm")
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(12, "cm"),
      barheight = unit(0.45, "cm")
    )
  )

print(p_compare)
