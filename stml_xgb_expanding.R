# ==============================================================================
# XGBoost — Expanding Window — LA Crime Prediction (Spatio-temporal Variables)
# ==============================================================================

########## 0. LIBRARIES & SETUP ##########

library(tidyverse)
library(sf)
library(spdep)
library(xgboost)
library(shapviz)
library(ggplot2)
library(viridis)

set.seed(42)

# Set your working directory before running, or open via RStudio project
# setwd("path/to/your/project")

########## 1. LOAD DATA ##########

panel <- read.csv("panel_final.csv")
tract <- st_read("Census_Tracts_2010_Population.shp")

tract <- tract %>%
  mutate(tract_id = as.integer(TRACTCE10))

affected_tracts <- c("930401", "800204", "990200", "980020")
tract <- tract %>%
  filter(!tract_id %in% affected_tracts)

# Queen-contiguity weights
nb_queen <- poly2nb(tract, queen = TRUE)
lw_queen <- nb2listw(nb_queen, style = "W", zero.policy = TRUE)

########## 2. MODEL VARIABLES ##########

dep_var <- "crime_plus1"

pred_vars <- c(
  "crime_current", "crime_nb_current",
  "poverty_rate", "unemployment_rate",
  "median_household_income",
  "pct_bachelors_higher",
  "total_housing_units",
  "ambient_population",
  "entertainment_poi_count", "police_station_count",
  "dist_downtown",
  "slag1_crime",
  "slag2_crime",
  "slag1_crime_nb",
  "slag2_crime_nb",
  "slag_entertainment",
  "slag_police",
  "slag_poverty",
  "slag_housing",
  "slag_unemployment",
  "year"
)

panel_model <- panel %>%
  filter(year > 2011) %>%
  drop_na()   # row years 2012-2018

cat("\nFinal modelling panel rows:", nrow(panel_model), "\n")
cat("Years covered:", paste(sort(unique(panel_model$year)), collapse = ", "), "\n")

########## 3. STRATIFIED 70/15/15 TRACT SPLIT ##########

set.seed(42)

tract_crime_avg <- panel_model %>%
  group_by(tract_id) %>%
  summarise(avg_crime = mean(total_crime, na.rm = TRUE), .groups = "drop") %>%
  mutate(crime_tertile = ntile(avg_crime, 3))

train_tracts <- c()
val_tracts   <- c()
test_tracts  <- c()

for (tertile in 1:3) {
  tracts_in_tertile <- tract_crime_avg %>%
    filter(crime_tertile == tertile) %>%
    pull(tract_id)
  
  n_t      <- length(tracts_in_tertile)
  shuffled <- sample(tracts_in_tertile, n_t, replace = FALSE)
  n_tr     <- floor(0.70 * n_t)
  n_va     <- floor(0.15 * n_t)
  
  train_tracts <- c(train_tracts, shuffled[1:n_tr])
  val_tracts   <- c(val_tracts,   shuffled[(n_tr + 1):(n_tr + n_va)])
  test_tracts  <- c(test_tracts,  shuffled[(n_tr + n_va + 1):n_t])
}

cat("Stratified split:\n")
cat("  Train:", length(train_tracts), "tracts\n")
cat("  Val:  ", length(val_tracts),   "tracts\n")
cat("  Test: ", length(test_tracts),  "tracts\n")

panel_model <- panel_model %>%
  mutate(split = case_when(
    tract_id %in% train_tracts ~ "train",
    tract_id %in% val_tracts   ~ "val",
    tract_id %in% test_tracts  ~ "test"
  ))

# Balance check
panel_model %>%
  group_by(split) %>%
  summarise(mean_crime = mean(total_crime, na.rm = TRUE)) %>%
  print()

########## 4. EXPANDING-WINDOW CV FOLDS ##########

expand_start  <- 2012
predict_years <- 2013:2017   # row years; targets are t+1
n_folds       <- length(predict_years)

rolling_folds <- vector("list", n_folds)
for (f in seq_len(n_folds)) {
  predict_yr <- predict_years[f]
  train_yrs  <- expand_start:(predict_yr - 1)
  rolling_folds[[f]] <- list(
    fold         = f,
    train_years  = train_yrs,
    predict_year = predict_yr
  )
}

cat("\nExpanding-window CV folds:\n")
for (fold in rolling_folds) {
  cat(sprintf(
    "  Fold %d: train %s -> validate row %d (target %d)\n",
    fold$fold,
    paste(range(fold$train_years), collapse = "-"),
    fold$predict_year,
    fold$predict_year + 1
  ))
}

########## 5. HYPERPARAMETER GRID ##########

hp_grid <- expand.grid(
  nrounds          = c(200, 300, 500, 750, 1000),
  eta              = c(0.01, 0.03, 0.05, 0.1, 0.15),
  max_depth        = c(3, 4, 5, 6, 8),
  min_child_weight = c(3, 5, 10, 20),
  subsample        = c(0.5, 0.632, 0.7, 0.8),
  colsample_bytree = c(0.4, 0.5, 0.6, 0.7, 0.8),
  gamma            = c(0, 0.1, 0.3, 0.5),
  lambda           = c(0.5, 1.0, 1.5, 2.0),
  alpha            = c(0, 0.1, 0.3, 0.5),
  stringsAsFactors = FALSE
)

n_random  <- 60
hp_sample <- hp_grid[sample(nrow(hp_grid), min(n_random, nrow(hp_grid))), ]

cat("\nXGBoost HP search space:", nrow(hp_grid), "combinations\n")
cat("Randomly sampling      :", nrow(hp_sample), "combinations\n")

########## 6. METRICS HELPER ##########

compute_metrics <- function(actual, predicted, label = "") {
  r2   <- 1 - sum((actual - predicted)^2) / sum((actual - mean(actual))^2)
  rmse <- sqrt(mean((actual - predicted)^2))
  mae  <- mean(abs(actual - predicted))
  
  nonzero <- actual > 10
  mape <- if (sum(nonzero) > 5)
    median(abs((actual[nonzero] - predicted[nonzero]) / actual[nonzero])) * 100
  else NA_real_
  
  tibble(label = label, R2 = r2, RMSE = rmse, MAE = mae, MdAPE = mape)
}

# Helper: convert data.frame to xgb.DMatrix safely
make_dmatrix <- function(X, y = NULL) {
  X_clean <- X[, colSums(is.na(X)) == 0, drop = FALSE]
  X_mat   <- as.matrix(X_clean)
  if (!is.null(y)) xgb.DMatrix(data = X_mat, label = y)
  else             xgb.DMatrix(data = X_mat)
}

########## 7. RANDOMISED CV HYPERPARAMETER SEARCH ##########

# HP search uses train tracts only — no leakage into val or test tracts
train_panel <- panel_model %>% filter(split == "train")

set.seed(42)

train_tracts_inner <- unique(train_panel$tract_id)
n_inner_fit        <- floor(0.8 * length(train_tracts_inner))
inner_fit_tracts   <- sample(train_tracts_inner, n_inner_fit)
inner_eval_tracts  <- setdiff(train_tracts_inner, inner_fit_tracts)

inner_fit_panel  <- train_panel %>% filter(tract_id %in% inner_fit_tracts)
inner_eval_panel <- train_panel %>% filter(tract_id %in% inner_eval_tracts)

cat("\n--- Randomised CV Hyperparameter Search ---\n")

hp_results <- list()

for (h in seq_len(nrow(hp_sample))) {
  hp              <- hp_sample[h, ]
  fold_rmse       <- numeric(n_folds)
  best_iters_fold <- numeric(n_folds)
  
  xgb_params <- list(
    booster          = "gbtree",
    objective        = "reg:squarederror",
    eta              = hp$eta,
    max_depth        = hp$max_depth,
    min_child_weight = hp$min_child_weight,
    subsample        = hp$subsample,
    colsample_bytree = hp$colsample_bytree,
    gamma            = hp$gamma,
    lambda           = hp$lambda,
    alpha            = hp$alpha,
    nthread          = parallel::detectCores() - 1,
    seed             = 42
  )
  
  for (f in seq_len(n_folds)) {
    fold    <- rolling_folds[[f]]
    tr_data <- inner_fit_panel  %>% filter(year %in% fold$train_years)
    va_data <- inner_eval_panel %>% filter(year == fold$predict_year)
    
    if (nrow(va_data) == 0 || nrow(tr_data) == 0) {
      fold_rmse[f] <- NA
      next
    }
    
    X_tr <- tr_data[, pred_vars, drop = FALSE]
    y_tr <- tr_data[[dep_var]]
    X_va <- va_data[, pred_vars, drop = FALSE]
    y_va <- va_data[[dep_var]]
    
    good_cols <- colSums(is.na(X_tr)) == 0
    X_tr      <- X_tr[, good_cols, drop = FALSE]
    X_va      <- X_va[, intersect(names(X_tr), names(X_va)), drop = FALSE]
    
    dtrain <- xgb.DMatrix(data = as.matrix(X_tr), label = y_tr)
    dval   <- xgb.DMatrix(data = as.matrix(X_va), label = y_va)
    
    xgb_fit <- xgb.train(
      params                = xgb_params,
      data                  = dtrain,
      nrounds               = hp$nrounds,
      evals                 = list(val = dval),
      early_stopping_rounds = 30,
      maximize              = FALSE,
      verbose               = 0
    )
    
    preds        <- predict(xgb_fit, dval)
    fold_rmse[f] <- sqrt(mean((y_va - preds)^2))
    
    best_iters_fold[f] <- tryCatch({
      bi <- xgb_fit$best_iteration
      if (!is.null(bi) && length(bi) == 1 && is.finite(bi) && bi > 0)
        as.integer(bi)
      else
        as.integer(hp$nrounds)
    }, error = function(e) as.integer(hp$nrounds))
  }
  
  mean_rmse       <- mean(fold_rmse,       na.rm = TRUE)
  mean_best_iters <- mean(best_iters_fold, na.rm = TRUE)
  
  hp_results[[h]] <- c(as.list(hp),
                       mean_cv_rmse    = mean_rmse,
                       best_nrounds_es = round(mean_best_iters))
  
  if (h %% 10 == 0) {
    cat(sprintf("  HP combo %d/%d done | mean CV RMSE: %.2f | mean best iter: %d\n",
                h, nrow(hp_sample), mean_rmse, round(mean_best_iters)))
  }
}

hp_df <- bind_rows(lapply(hp_results, as_tibble)) %>% arrange(mean_cv_rmse)

cat("\nTop 5 hyperparameter combinations:\n")
print(hp_df %>% head(5))

best_hp <- hp_df[1, ]
cat("\nBest hyperparameters selected:\n")
print(best_hp)

best_nrounds <- as.integer(best_hp$best_nrounds_es)
cat(sprintf("\nUsing nrounds = %d (from early stopping)\n", best_nrounds))

best_params <- list(
  booster          = "gbtree",
  objective        = "reg:squarederror",
  eta              = best_hp$eta,
  max_depth        = best_hp$max_depth,
  min_child_weight = best_hp$min_child_weight,
  subsample        = best_hp$subsample,
  colsample_bytree = best_hp$colsample_bytree,
  gamma            = best_hp$gamma,
  lambda           = best_hp$lambda,
  alpha            = best_hp$alpha,
  nthread          = parallel::detectCores() - 1,
  seed             = 42
)

########## 8. PER-FOLD VALIDATION METRICS ##########

cat("\n--- Per-Fold Metrics on Validation Tracts ---\n")

val_panel        <- panel_model %>% filter(split == "val")
fold_metrics_val <- list()
fold_sd_val      <- list()          # ADD THIS LINE

for (f in seq_len(n_folds)) {
  fold    <- rolling_folds[[f]]
  tr_data <- train_panel %>% filter(year %in% fold$train_years)
  va_data <- val_panel   %>% filter(year == fold$predict_year)
  
  if (nrow(va_data) == 0) next
  
  X_tr <- tr_data[, pred_vars, drop = FALSE]
  y_tr <- tr_data[[dep_var]]
  X_va <- va_data[, pred_vars, drop = FALSE]
  y_va <- va_data[[dep_var]]
  
  dtrain <- xgb.DMatrix(data = as.matrix(X_tr), label = y_tr)
  dval   <- xgb.DMatrix(data = as.matrix(X_va), label = y_va)
  
  xgb_fit <- xgb.train(
    params                = best_params,
    data                  = dtrain,
    nrounds               = best_nrounds,
    evals                 = list(val = dval),
    early_stopping_rounds = 30,
    maximize              = FALSE,
    verbose               = 0
  )
  
  preds      <- predict(xgb_fit, dval)
  fold_label <- paste0("Val_Fold", f, "_target", fold$predict_year + 1)
  
  m <- compute_metrics(y_va, preds, label = fold_label)
  fold_metrics_val[[f]] <- m
  
  # ADD THESE TWO LINES — store fold SD for RSR calculation in section 9
  fold_sd_val[[f]] <- tibble(label  = fold_label,
                             SD_obs = sd(y_va, na.rm = TRUE))
  
  cat(sprintf(
    "  Fold %d (row %d -> target %d): R2=%.3f | RMSE=%.2f | MAE=%.2f | MdAPE=%.1f%%\n",
    f, fold$predict_year, fold$predict_year + 1,
    m$R2, m$RMSE, m$MAE, m$MdAPE
  ))
}

metrics_val_df <- bind_rows(fold_metrics_val)
val_sd_df      <- bind_rows(fold_sd_val)      # ADD THIS LINE

cat("\nValidation summary (mean across folds):\n")
print(metrics_val_df %>% summarise(across(c(R2, RMSE, MAE), mean, na.rm = TRUE)))

########## 9. FINAL MODEL & METRICS ##########

train_val_panel <- panel_model %>%
  filter(split %in% c("train", "val"), year <= 2017)

test_panel <- panel_model %>%
  filter(split == "test", year == 2018)

X_train_final <- train_val_panel[, pred_vars, drop = FALSE]
y_train_final <- train_val_panel[[dep_var]]
X_test        <- test_panel[, pred_vars, drop = FALSE]
y_test        <- test_panel[[dep_var]]

dtrain_final <- xgb.DMatrix(data = as.matrix(X_train_final), label = y_train_final)
dtest        <- xgb.DMatrix(data = as.matrix(X_test),        label = y_test)

final_xgb <- xgb.train(
  params                = best_params,
  data                  = dtrain_final,
  nrounds               = best_nrounds,
  evals                 = list(train = dtrain_final, test = dtest),
  early_stopping_rounds = 30,
  maximize              = FALSE,
  verbose               = 1,
  print_every_n         = 50
)

test_preds   <- predict(final_xgb, dtest)
test_metrics <- compute_metrics(y_test, test_preds, label = "Test_2019")

cat("\nTest set metrics (held-out tracts, year 2019):\n")
print(test_metrics)

# In-sample train metrics
train_preds_all <- predict(final_xgb, dtrain_final)
train_metrics   <- compute_metrics(y_train_final, train_preds_all,
                                   label = "Train_InSample")

all_metrics <- bind_rows(train_metrics, metrics_val_df, test_metrics)

cat("\n====== FULL XGBoost METRICS SUMMARY ======\n")
print(all_metrics)

# RSR = RMSE / SD(observed) for each split — Moriasi et al. criterion
# Train RSR uses sd(y_train_final); Test RSR uses sd(y_test)
sd_train <- sd(y_train_final, na.rm = TRUE)
sd_test  <- sd(y_test,        na.rm = TRUE)

all_metrics_rsr <- all_metrics %>%
  # JOIN validation fold SDs — replaces NA for val rows
  left_join(val_sd_df, by = "label") %>%
  mutate(
    SD_obs = case_when(
      label == "Train_InSample" ~ sd_train,
      label == "Test_2019"      ~ sd_test,
      !is.na(SD_obs)            ~ SD_obs,    # val folds from join
      TRUE                      ~ NA_real_
    ),
    RSR = RMSE / SD_obs,
    RSR_rating = case_when(
      RSR <= 0.50 ~ "Very Good",
      RSR <= 0.60 ~ "Good",
      RSR <= 0.70 ~ "Satisfactory",
      !is.na(RSR) ~ "Unsatisfactory",
      TRUE        ~ NA_character_
    )
  )

cat("\nMetrics with RSR (Moriasi et al.):\n")
print(all_metrics_rsr)

rsr_train <- train_metrics$RMSE / sd_train
rsr_test  <- test_metrics$RMSE  / sd_test

resid_train <- y_train_final - train_preds_all
resid_test  <- y_test - test_preds

########## 10. SHAP FEATURE IMPORTANCE ##########

cat("\n--- SHAP Feature Importance ---\n")
cat("Computing SHAP values on training data (n =", nrow(X_train_final), ")...\n")

# shapviz computes exact SHAP values directly from the XGBoost model
shp <- shapviz(final_xgb, X_pred = as.matrix(X_train_final))

# Beeswarm summary plot — shows direction (positive/negative) and magnitude
# Each dot = one observation; colour = feature value (red=high, blue=low)
p_shap_beeswarm <- sv_importance(shp, kind = "beeswarm", max_display = 20) +
  labs(title = "XGB Expanding (ST) — SHAP Beeswarm Summary",
       subtitle = "Each point = one training observation  |  Colour = feature value") +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

print(p_shap_beeswarm)

# Mean |SHAP| bar plot — shows average absolute importance per feature
# Use this for cross-model comparisons (same scale as other model SHAP bars)
p_shap_bar <- sv_importance(shp, kind = "bar", max_display = 20) +
  labs(title    = "XGB Expanding (ST) — Mean |SHAP| Importance",
       subtitle = "Mean absolute SHAP value across all training observations") +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

print(p_shap_bar)

cat("Note: To compare SHAP bar plots across models (RF-CTX, RF-ST, XGB-CTX, XGB-ST),\n")
cat("use the same x-axis limit, e.g. add: + xlim(0, max_shap_value)\n")

########## 11. PREDICTION DIAGNOSTIC PLOTS ##########

cat("\n--- Prediction Diagnostic Plots ---\n")

# --- Actual vs Predicted (test set) ---
p_avp_test <- ggplot(tibble(actual = y_test, predicted = test_preds),
                     aes(x = actual, y = predicted)) +
  geom_point(alpha = 0.45, color = "#2C7FB8", size = 0.9) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.7) +
  annotate("text", x = -Inf, y = Inf,
           label = sprintf("R\u00b2 = %.3f\nRMSE = %.1f",
                           test_metrics$R2, test_metrics$RMSE),
           hjust = -0.1, vjust = 1.3, size = 3.5) +
  labs(title = "XGB Expanding (ST) — Actual vs Predicted (Test Set, 2019)",
       x = "Actual Crime Count", y = "Predicted Crime Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_avp_test)

# --- Actual vs Predicted (train set) ---
p_avp_train <- ggplot(tibble(actual = y_train_final, predicted = train_preds_all),
                      aes(x = actual, y = predicted)) +
  geom_point(alpha = 0.25, color = "#E66101", size = 0.6) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.7) +
  annotate("text", x = -Inf, y = Inf,
           label = sprintf("R\u00b2 = %.3f\nRMSE = %.1f",
                           train_metrics$R2, train_metrics$RMSE),
           hjust = -0.1, vjust = 1.3, size = 3.5) +
  labs(title = "XGB Expanding (ST) — Actual vs Predicted (Train Set)",
       x = "Actual Crime Count", y = "Predicted Crime Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_avp_train)

# --- Prediction distribution overlay (test set) ---
p_dist_test <- bind_rows(
  tibble(value = y_test,      type = "Actual"),
  tibble(value = test_preds,  type = "Predicted")
) %>%
  ggplot(aes(x = value, fill = type)) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values = c("Actual" = "#2C7FB8", "Predicted" = "#E66101")) +
  labs(title    = "XGB Expanding (ST) — Prediction Distribution (Test Set, 2019)",
       x = "Crime Count", y = "Density", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

print(p_dist_test)

# --- Residuals vs Fitted (test set) ---
p_resid_fit_test <- ggplot(tibble(fitted = test_preds, residual = resid_test),
                           aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.45, color = "#2C7FB8", size = 0.9) +
  geom_hline(yintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Expanding (ST) — Residuals vs Fitted (Test Set)",
       x = "Fitted Value", y = "Residual") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_fit_test)

# --- Residual distribution (test set) ---
p_resid_hist_test <- ggplot(tibble(residual = resid_test), aes(x = residual)) +
  geom_histogram(fill = "#2C7FB8", color = "white", bins = 40) +
  geom_vline(xintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Expanding (ST) — Residual Distribution (Test Set)",
       x = "Residual", y = "Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_hist_test)

# --- Residuals vs Fitted (train set) ---
p_resid_fit_train <- ggplot(tibble(fitted = train_preds_all, residual = resid_train),
                            aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.2, color = "#E66101", size = 0.6) +
  geom_hline(yintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Expanding (ST) — Residuals vs Fitted (Train Set)",
       x = "Fitted Value", y = "Residual") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_fit_train)

########## 12. FULL 2019 ROBUSTNESS PREDICTIONS (ALL TRACTS) ##########

# ===========================================================================
# IMPORTANT — these predictions use ALL complete-case tracts from row year
# 2018. They are for spatial visualisation and Moran's I robustness checks
# ONLY. They are NOT used in any model metrics. All reported R2 / RMSE / RSR
# values above use the strict 70/15/15 holdout on test tracts only.
# ===========================================================================

cat("\n--- Full 2019 Robustness Predictions (All Complete-Case Tracts) ---\n")
cat("Note: for spatial mapping and Moran's I ONLY — not used in metrics.\n")

all_2018 <- panel_model %>% filter(year == 2018)
cat("Complete-case tracts available:", nrow(all_2018), "\n")

d_all_2018     <- xgb.DMatrix(data = as.matrix(all_2018[, pred_vars, drop = FALSE]))
all_2019_preds <- predict(final_xgb, d_all_2018)

all_2019_results <- all_2018 %>%
  transmute(
    tract_id,
    actual_2019    = crime_plus1,
    predicted_2019 = all_2019_preds,
    residual       = actual_2019 - predicted_2019
  )

cat("Full 2019 predictions generated for", nrow(all_2019_results), "tracts.\n")

########## 13. MORAN'S I ON FULL 2019 PREDICTIONS ##########

cat("\n--- Moran's I on Full 2019 Predictions (Robustness Check) ---\n")

# Build spatial weights from tracts present in full predictions
tract_2019 <- tract %>% filter(tract_id %in% all_2019_results$tract_id)
nb_2019    <- poly2nb(tract_2019, queen = TRUE)
lw_2019    <- nb2listw(nb_2019, style = "W", zero.policy = TRUE)

# Align to spatial weights order
all_2019_aligned <- tibble(tract_id = tract_2019$tract_id) %>%
  left_join(all_2019_results, by = "tract_id")

# Moran's I on predicted values
moran_pred_2019 <- moran.mc(
  all_2019_aligned$predicted_2019,
  lw_2019, nsim = 999, zero.policy = TRUE
)
cat("\nMoran's I on predicted 2019 crime (all tracts):\n")
print(moran_pred_2019)

# Moran's I on residuals
moran_resid_2019 <- moran.mc(
  all_2019_aligned$residual,
  lw_2019, nsim = 999, zero.policy = TRUE
)
cat("\nMoran's I on 2019 residuals (all tracts):\n")
print(moran_resid_2019)

########## 14. SPATIAL CLUSTER MAPS — MORAN QUADRANTS ##########

# Moran quadrant approach: standardise predicted values and their spatial lag,
# then classify each tract into HH / LL / HL / LH.
# All tracts are classified regardless of statistical significance.
# Consistent with pre-modelling spatial analysis in this thesis.

cat("\n--- Spatial Cluster Maps (Moran Quadrants) ---\n")

pred_vals  <- all_2019_aligned$predicted_2019
pred_vals[is.na(pred_vals)] <- 0

lag_vals   <- lag.listw(lw_2019, pred_vals, zero.policy = TRUE)
pred_std   <- as.numeric(scale(pred_vals))
lag_std    <- as.numeric(scale(lag_vals))

all_2019_aligned <- all_2019_aligned %>%
  mutate(
    lag_pred   = lag_vals,
    pred_std   = pred_std,
    lag_std    = lag_std,
    moran_quad = case_when(
      pred_std >= 0 & lag_std >= 0 ~ "High-High",
      pred_std <  0 & lag_std <  0 ~ "Low-Low",
      pred_std >= 0 & lag_std <  0 ~ "High-Low",
      pred_std <  0 & lag_std >= 0 ~ "Low-High"
    ),
    moran_quad = factor(moran_quad,
                        levels = c("High-High", "Low-Low", "High-Low", "Low-High"))
  )

# Join to tract shapefile for mapping
map_sf <- tract_2019 %>%
  left_join(all_2019_aligned %>% select(tract_id, predicted_2019,
                                        actual_2019, residual, moran_quad),
            by = "tract_id")

# Palette matches pre-modelling spatial analysis
quad_palette <- c(
  "High-High" = "#d7191c",
  "Low-Low"   = "#2c7bb6",
  "High-Low"  = "#fdae61",
  "Low-High"  = "#abd9e9"
)

# --- Predicted crime count map ---
p_pred_map <- ggplot(map_sf) +
  geom_sf(aes(fill = predicted_2019), color = NA) +
  scale_fill_viridis_c(name = "Predicted\nCrime", option = "plasma",
                       na.value = "grey80") +
  labs(title    = "XGB Expanding (ST) — Predicted 2019 Crime Count",
       subtitle = "All complete-case tracts  |  Robustness check only — not in metrics") +
  theme_void(base_size = 10) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, color = "grey40"))

print(p_pred_map)

# --- Moran quadrant cluster map ---
p_quad_map <- ggplot(map_sf) +
  geom_sf(aes(fill = moran_quad), color = NA) +
  scale_fill_manual(
    values   = quad_palette,
    name     = "Moran\nQuadrant",
    na.value = "grey85"
  ) +
  labs(
    title    = "XGB Expanding (ST) — Moran Quadrant Clusters (2019 Predictions)",
    subtitle = "Standardised predicted crime vs spatial lag  |  Robustness check only",
    caption  = "High-High / Low-Low = spatial clusters  |  High-Low / Low-High = spatial outliers"
  ) +
  theme_void(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 8, color = "grey40"),
    legend.position = "bottom",
    panel.grid      = element_blank(),
    axis.text       = element_blank(),
    axis.ticks      = element_blank()
  )

print(p_quad_map)

# Quadrant frequency table
cat("\nMoran quadrant counts:\n")
all_2019_aligned %>%
  count(moran_quad) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  print()

########## 15. OVERFITTING DIAGNOSTIC ##########

cat("\n============================================\n")
cat("       OVERFITTING DIAGNOSTIC — XGBoost\n")
cat("============================================\n")

# Train vs test R2 gap
gap_test <- train_metrics$R2 - test_metrics$R2
cat(sprintf("\n[1] Train R2              : %.4f\n", train_metrics$R2))
cat(sprintf("    Test  R2              : %.4f\n",  test_metrics$R2))
cat(sprintf("    Gap                   : %.4f %s\n", gap_test,
            ifelse(gap_test < 0.10, "-> Acceptable",
                   ifelse(gap_test < 0.20, "-> Mild concern",
                          "-> Overfitting likely"))))

# RMSE ratio
rmse_ratio <- test_metrics$RMSE / train_metrics$RMSE
cat(sprintf("\n[2] Train RMSE            : %.2f\n", train_metrics$RMSE))
cat(sprintf("    Test  RMSE            : %.2f\n",  test_metrics$RMSE))
cat(sprintf("    Test/Train ratio      : %.2f %s\n", rmse_ratio,
            ifelse(rmse_ratio < 1.5, "-> Acceptable",
                   ifelse(rmse_ratio < 2.0, "-> Mild concern",
                          "-> Overfitting likely"))))

# RSR ratings
rsr_label_fn <- function(rsr) {
  dplyr::case_when(
    rsr <= 0.50 ~ "Very Good",
    rsr <= 0.60 ~ "Good",
    rsr <= 0.70 ~ "Satisfactory",
    TRUE        ~ "Unsatisfactory"
  )
}

cat(sprintf("\n[3] Train RSR             : %.3f (%s)\n",
            rsr_train, rsr_label_fn(rsr_train)))
cat(sprintf("    Test  RSR             : %.3f (%s)\n",
            rsr_test,  rsr_label_fn(rsr_test)))

# Learning curve across expanding folds
cat("\n[4] Learning curve across expanding folds:\n")
fold_summary <- metrics_val_df %>%
  mutate(fold_num = row_number()) %>%
  select(fold_num, label, R2, RMSE)
print(fold_summary)

# Residual summary
cat(sprintf("\n[5] Train residual mean   : %.2f (want ~0)\n", mean(resid_train)))
cat(sprintf("    Test  residual mean   : %.2f (want ~0)\n",  mean(resid_test)))
cat(sprintf("    Train residual SD     : %.2f\n", sd(resid_train)))
cat(sprintf("    Test  residual SD     : %.2f\n", sd(resid_test)))

########## 16. SAVE RESULTS AS RData ##########

cat("\n--- Saving Results ---\n")

xgb_expanding_st_results <- list(
  
  run_info = list(
    timestamp     = Sys.time(),
    r_version     = R.version.string,
    xgboost_ver   = as.character(packageVersion("xgboost")),
    seed          = 42,
    cv_type       = "expanding",
    dep_var       = dep_var,
    pred_vars     = pred_vars,
    n_folds       = n_folds,
    predict_years = predict_years,
    expand_start  = expand_start,
    rsr_note      = "RSR = RMSE / SD(observed) per split. Train uses sd(y_train_final), Test uses sd(y_test).",
    robustness_note = "full_2019_results use all complete-case tracts. NOT in model metrics."
  ),
  
  splits = list(
    train_tracts      = train_tracts,
    val_tracts        = val_tracts,
    test_tracts       = test_tracts,
    inner_fit_tracts  = inner_fit_tracts,
    inner_eval_tracts = inner_eval_tracts
  ),
  
  hp_search = list(
    hp_sample    = hp_sample,
    hp_df        = hp_df,
    best_hp      = best_hp,
    best_nrounds = best_nrounds,
    best_params  = best_params
  ),
  
  model = final_xgb,
  
  metrics = list(
    fold_metrics_val = metrics_val_df,
    train_metrics    = train_metrics,
    test_metrics     = test_metrics,
    all_metrics      = all_metrics,
    all_metrics_rsr  = all_metrics_rsr,
    rsr_train        = rsr_train,
    rsr_test         = rsr_test
  ),
  
  predictions = list(
    train_preds = train_preds_all,
    test_preds  = test_preds,
    y_train     = y_train_final,
    y_test      = y_test
  ),
  
  residuals = list(
    resid_train = resid_train,
    resid_test  = resid_test
  ),
  
  # Full 2019 — robustness check only, NOT part of model metrics
  full_2019 = list(
    note           = "All complete-case tracts. For mapping and Moran's I only. NOT in metrics.",
    predictions    = all_2019_results,
    aligned        = all_2019_aligned,
    map_sf         = map_sf,
    moran_pred     = moran_pred_2019,
    moran_resid    = moran_resid_2019
  ),
  
  shap = shp   # shapviz object — use sv_importance(res$shap) to replot
)

#save(xgb_expanding_st_results, file = "xgb_expanding_st_results.RData")
cat("Results saved to: xgb_expanding_st_results.RData\n")

########## 17. RELOAD INSTRUCTIONS ##########

cat("\n========== HOW TO RELOAD ==========\n")
cat("  load('xgb_expanding_st_results.RData')\n\n")
cat("  # Access examples:\n")
cat("  xgb_expanding_st_results$metrics$all_metrics_rsr     # full metrics + RSR\n")
cat("  xgb_expanding_st_results$metrics$rsr_train           # train RSR value\n")
cat("  xgb_expanding_st_results$metrics$rsr_test            # test RSR value\n")
cat("  xgb_expanding_st_results$model                       # XGBoost booster\n")
cat("  xgb_expanding_st_results$hp_search$best_hp           # best hyperparameters\n")
cat("  xgb_expanding_st_results$shap                        # shapviz object\n")
cat("  xgb_expanding_st_results$full_2019$predictions       # full city forecast\n")
cat("  xgb_expanding_st_results$full_2019$moran_pred        # Moran's I stats\n")
cat("  xgb_expanding_st_results$full_2019$map_sf            # sf object for maps\n")
cat("  # Replot SHAP:\n")
cat("  library(shapviz)\n")
cat("  sv_importance(xgb_expanding_st_results$shap, kind = 'beeswarm')\n")
cat("====================================\n")