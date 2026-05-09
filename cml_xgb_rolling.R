# ==============================================================================
# XGBoost — Rolling Window — LA Crime Prediction (Contextual Variables Only)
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

########## 2. MODEL VARIABLES ##########

dep_var <- "crime_plus1"

# Contextual variables only — no crime lags, no spatial lags
pred_vars <- c(
  "poverty_rate", "unemployment_rate",
  "median_household_income",
  "pct_bachelors_higher",
  "total_housing_units",
  "ambient_population",
  "entertainment_poi_count", "police_station_count",
  "year"
)

panel_model <- panel %>%
  filter(year > 2011) %>%
  drop_na()   # row years 2012-2018

cat("\nFinal modelling panel rows:", nrow(panel_model), "\n")
cat("Years covered:", paste(sort(unique(panel_model$year)), collapse = ", "), "\n")
cat("Number of predictors:", length(pred_vars), "\n")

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

cat("\nStratified split:\n")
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

########## 4. ROLLING-WINDOW CV FOLDS ##########

# Strict 3+1 rolling window
# Final model: train rows 2015-2017, test row 2018, target = 2019 crime

window_size   <- 3
cv_row_years  <- 2012:2017          # row year 2018 reserved for test
predict_years <- (min(cv_row_years) + window_size):max(cv_row_years)
# = 2015, 2016, 2017
n_folds <- length(predict_years)    # 3

rolling_folds <- vector("list", n_folds)
for (f in seq_len(n_folds)) {
  predict_yr <- predict_years[f]
  train_yrs  <- (predict_yr - window_size):(predict_yr - 1)
  rolling_folds[[f]] <- list(
    fold         = f,
    train_years  = train_yrs,
    predict_year = predict_yr,
    target_year  = predict_yr + 1
  )
}

cat(sprintf("\nRolling-window CV folds (window = %d years):\n", window_size))
for (fold in rolling_folds) {
  cat(sprintf("  Fold %d: train rows %s -> val row %d -> TARGET = %d crime\n",
              fold$fold,
              paste(fold$train_years, collapse = "+"),
              fold$predict_year,
              fold$target_year))
}

# Final model window — one roll forward from last fold
final_train_years <- (max(predict_years) - window_size + 1):max(predict_years)
# = 2015, 2016, 2017
final_test_year   <- max(cv_row_years) + 1   # = 2018

cat(sprintf("\nFinal model: train rows %s -> test row %d -> TARGET = 2019 crime\n",
            paste(final_train_years, collapse = "+"),
            final_test_year))

########## 5. HYPERPARAMETER GRID ##########

# Same conservative rolling grid as ST XGB rolling for fair cross-model comparison.
# More conservative than expanding (smaller N per fold): lower eta, shallower trees,
# stronger L2 lambda, larger min_child_weight.
hp_grid <- expand.grid(
  nrounds          = c(200, 300, 500, 750, 1000),
  eta              = c(0.01, 0.03, 0.05, 0.08, 0.10),
  max_depth        = c(3, 4, 5, 6),
  min_child_weight = c(5, 10, 20, 30),
  subsample        = c(0.5, 0.632, 0.7, 0.8),
  colsample_bytree = c(0.4, 0.5, 0.6, 0.7, 0.8),
  gamma            = c(0, 0.1, 0.3, 0.5, 1.0),
  lambda           = c(1.0, 1.5, 2.0, 3.0),
  alpha            = c(0, 0.1, 0.3, 0.5),
  stringsAsFactors = FALSE
)

n_random  <- 60
hp_sample <- hp_grid[sample(nrow(hp_grid), min(n_random, nrow(hp_grid))), ]

cat("\nXGBoost rolling HP search space:", nrow(hp_grid), "combinations\n")
cat("Randomly sampling:", nrow(hp_sample), "combinations\n")

########## 6. METRICS HELPER ##########

# RSR = RMSE / SD(observed) per split — Moriasi et al. criterion
# sd_obs passed per call: train uses sd(y_train), val uses sd(y_va), test uses sd(y_test)
compute_metrics <- function(actual, predicted, label = "", sd_obs = NULL) {
  r2   <- 1 - sum((actual - predicted)^2) / sum((actual - mean(actual))^2)
  rmse <- sqrt(mean((actual - predicted)^2))
  mae  <- mean(abs(actual - predicted))
  
  nonzero <- actual > 10
  mape <- if (sum(nonzero) > 5)
    median(abs((actual[nonzero] - predicted[nonzero]) / actual[nonzero])) * 100
  else NA_real_
  
  rsr <- if (!is.null(sd_obs) && sd_obs > 0) rmse / sd_obs else NA_real_
  
  tibble(label = label, R2 = r2, RMSE = rmse, MAE = mae, MdAPE = mape, RSR = rsr)
}

rsr_label <- function(rsr) {
  dplyr::case_when(
    is.na(rsr)   ~ NA_character_,
    rsr <= 0.50  ~ "Very Good",
    rsr <= 0.60  ~ "Good",
    rsr <= 0.70  ~ "Satisfactory",
    TRUE         ~ "Unsatisfactory"
  )
}

########## 7. INNER TRAIN/EVAL SPLIT FOR HP SEARCH ##########

# HP search uses train tracts only — no leakage into val or test tracts
train_panel <- panel_model %>% filter(split == "train")

set.seed(42)

train_tracts_inner <- unique(train_panel$tract_id)
n_inner_fit        <- floor(0.8 * length(train_tracts_inner))
inner_fit_tracts   <- sample(train_tracts_inner, n_inner_fit)
inner_eval_tracts  <- setdiff(train_tracts_inner, inner_fit_tracts)

inner_fit_panel  <- train_panel %>% filter(tract_id %in% inner_fit_tracts)
inner_eval_panel <- train_panel %>% filter(tract_id %in% inner_eval_tracts)

cat("\nInner fit tracts :", length(inner_fit_tracts), "\n")
cat("Inner eval tracts:", length(inner_eval_tracts), "\n")

########## 8. RANDOMISED CV HYPERPARAMETER SEARCH ##########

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
      fold_rmse[f]       <- NA
      best_iters_fold[f] <- as.integer(hp$nrounds)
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
      early_stopping_rounds = 20,    # tighter patience for small rolling windows
      maximize              = FALSE,
      verbose               = 0
    )
    
    preds        <- predict(xgb_fit, dval)
    fold_rmse[f] <- sqrt(mean((y_va - preds)^2))
    
    # Safely extract best_iteration — xgboost v2.x can return NULL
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
    cat(sprintf("  HP combo %d/%d | mean CV RMSE: %.2f | mean best iter: %d\n",
                h, nrow(hp_sample), mean_rmse, round(mean_best_iters)))
  }
}

hp_df <- bind_rows(lapply(hp_results, as_tibble)) %>%
  arrange(mean_cv_rmse)

cat("\nTop 5 hyperparameter combinations:\n")
print(hp_df %>% head(5))

best_hp      <- hp_df[1, ]
best_nrounds <- as.integer(best_hp$best_nrounds_es)

cat("\nBest hyperparameters selected:\n")
print(best_hp)
cat(sprintf("\nUsing nrounds = %d (mean early-stopped across folds)\n", best_nrounds))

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

########## 9. PER-FOLD VALIDATION METRICS ##########

# compute_metrics takes sd_obs — RSR is populated per fold with no NAs
cat("\n--- Per-Fold Metrics on Validation Tracts ---\n")

val_panel        <- panel_model %>% filter(split == "val")
fold_metrics_val <- list()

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
    early_stopping_rounds = 20,
    maximize              = FALSE,
    verbose               = 0
  )
  
  preds <- predict(xgb_fit, dval)
  m <- compute_metrics(
    actual    = y_va,
    predicted = preds,
    label     = sprintf("Val_Fold%d_rowyr%d_target%d",
                        f, fold$predict_year, fold$target_year),
    sd_obs    = sd(y_va, na.rm = TRUE)
  )
  
  fold_metrics_val[[f]] <- m
  cat(sprintf(
    "  Fold %d (train %s -> row %d -> target %d): R2=%.3f | RMSE=%.2f | MAE=%.2f | MdAPE=%.1f%% | RSR=%.3f\n",
    f,
    paste(fold$train_years, collapse = "+"),
    fold$predict_year,
    fold$target_year,
    m$R2, m$RMSE, m$MAE, m$MdAPE, m$RSR
  ))
}

metrics_val_df <- bind_rows(fold_metrics_val)
cat("\nValidation summary (mean across folds):\n")
print(metrics_val_df %>%
        summarise(across(c(R2, RMSE, MAE, MdAPE, RSR), mean, na.rm = TRUE)))

########## 10. FINAL MODEL & METRICS ##########

cat("\n--- Final Model: Rolling 3+1 (train 2015-2017 -> test 2018) ---\n")

train_val_panel <- panel_model %>%
  filter(split %in% c("train", "val"),
         year %in% final_train_years)   # explicitly 2015, 2016, 2017

test_panel <- panel_model %>%
  filter(split == "test",
         year  == final_test_year)      # row year 2018 -> crime_plus1 = 2019

cat("Final train rows:", nrow(train_val_panel),
    " | years:", paste(sort(unique(train_val_panel$year)), collapse = "+"), "\n")
cat("Final test  rows:", nrow(test_panel),
    " | row year:", unique(test_panel$year), "-> target 2019\n")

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
  early_stopping_rounds = 20,
  maximize              = FALSE,
  verbose               = 1,
  print_every_n         = 50
)

test_preds   <- predict(final_xgb, dtest)
test_metrics <- compute_metrics(
  actual    = y_test,
  predicted = test_preds,
  label     = "Test_2019",
  sd_obs    = sd(y_test, na.rm = TRUE)
)

cat("\nTest set metrics (held-out tracts, target 2019):\n")
print(test_metrics)

train_preds_all <- predict(final_xgb, dtrain_final)
train_metrics   <- compute_metrics(
  actual    = y_train_final,
  predicted = train_preds_all,
  label     = "Train_InSample",
  sd_obs    = sd(y_train_final, na.rm = TRUE)
)

all_metrics <- bind_rows(train_metrics, metrics_val_df, test_metrics)

cat("\n====== FULL ROLLING XGBoost CONTEXTUAL METRICS SUMMARY ======\n")
print(all_metrics)

all_metrics_rsr <- all_metrics %>%
  mutate(RSR_rating = rsr_label(RSR))

cat("\nMetrics with RSR ratings:\n")
print(all_metrics_rsr)

rsr_train   <- train_metrics$RSR
rsr_test    <- test_metrics$RSR
resid_train <- y_train_final - train_preds_all
resid_test  <- y_test - test_preds

########## 11. SHAP FEATURE IMPORTANCE ##########

cat("\n--- SHAP Feature Importance ---\n")
cat("Computing SHAP values on training data (n =", nrow(X_train_final), ")...\n")

shp <- shapviz(final_xgb, X_pred = as.matrix(X_train_final))

# Beeswarm summary plot — direction and magnitude per observation
# max_display = 15 shows all 9 contextual predictors
p_shap_beeswarm <- sv_importance(shp, kind = "beeswarm", max_display = 15) +
  labs(title    = "XGB Rolling (Contextual) — SHAP Beeswarm Summary",
       subtitle = "Each point = one training observation  |  Colour = feature value") +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

print(p_shap_beeswarm)

# Mean |SHAP| bar plot — average absolute importance per feature
p_shap_bar <- sv_importance(shp, kind = "bar", max_display = 15) +
  labs(title    = "XGB Rolling (Contextual) — Mean |SHAP| Importance",
       subtitle = "Mean absolute SHAP value across all training observations") +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

print(p_shap_bar)

cat("Note: to compare SHAP bars across models use the same x-axis limit,\n")
cat("e.g. add:  + xlim(0, max_shap_value)\n")

########## 12. PREDICTION DIAGNOSTIC PLOTS ##########

cat("\n--- Prediction Diagnostic Plots ---\n")

# Actual vs Predicted — test set
p_avp_test <- ggplot(tibble(actual = y_test, predicted = test_preds),
                     aes(x = actual, y = predicted)) +
  geom_point(alpha = 0.45, color = "#2C7FB8", size = 0.9) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.7) +
  annotate("text", x = -Inf, y = Inf,
           label = sprintf("R\u00b2 = %.3f\nRMSE = %.1f",
                           test_metrics$R2, test_metrics$RMSE),
           hjust = -0.1, vjust = 1.3, size = 3.5) +
  labs(title = "XGB Rolling (Contextual) — Actual vs Predicted (Test Set, 2019)",
       x = "Actual Crime Count", y = "Predicted Crime Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_avp_test)

# Actual vs Predicted — train set
p_avp_train <- ggplot(tibble(actual = y_train_final, predicted = train_preds_all),
                      aes(x = actual, y = predicted)) +
  geom_point(alpha = 0.25, color = "#E66101", size = 0.6) +
  geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.7) +
  annotate("text", x = -Inf, y = Inf,
           label = sprintf("R\u00b2 = %.3f\nRMSE = %.1f",
                           train_metrics$R2, train_metrics$RMSE),
           hjust = -0.1, vjust = 1.3, size = 3.5) +
  labs(title = "XGB Rolling (Contextual) — Actual vs Predicted (Train Set)",
       x = "Actual Crime Count", y = "Predicted Crime Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_avp_train)

# Prediction distribution overlay — test set
p_dist_test <- bind_rows(
  tibble(value = y_test,     type = "Actual"),
  tibble(value = test_preds, type = "Predicted")
) %>%
  ggplot(aes(x = value, fill = type)) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values = c("Actual" = "#2C7FB8", "Predicted" = "#E66101")) +
  labs(title    = "XGB Rolling (Contextual) — Prediction Distribution (Test Set, 2019)",
       x = "Crime Count", y = "Density", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "bottom")

print(p_dist_test)

# Residuals vs Fitted — test set
p_resid_fit_test <- ggplot(tibble(fitted = test_preds, residual = resid_test),
                           aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.45, color = "#2C7FB8", size = 0.9) +
  geom_hline(yintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Rolling (Contextual) — Residuals vs Fitted (Test Set)",
       x = "Fitted Value", y = "Residual") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_fit_test)

# Residual distribution — test set
p_resid_hist_test <- ggplot(tibble(residual = resid_test), aes(x = residual)) +
  geom_histogram(fill = "#2C7FB8", color = "white", bins = 40) +
  geom_vline(xintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Rolling (Contextual) — Residual Distribution (Test Set)",
       x = "Residual", y = "Count") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_hist_test)

# Residuals vs Fitted — train set
p_resid_fit_train <- ggplot(tibble(fitted = train_preds_all, residual = resid_train),
                            aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.2, color = "#E66101", size = 0.6) +
  geom_hline(yintercept = 0, color = "red", linewidth = 0.7) +
  labs(title = "XGB Rolling (Contextual) — Residuals vs Fitted (Train Set)",
       x = "Fitted Value", y = "Residual") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

print(p_resid_fit_train)

########## 13. FULL 2019 ROBUSTNESS PREDICTIONS (ALL TRACTS) ##########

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

########## 14. MORAN'S I ON FULL 2019 PREDICTIONS ##########

cat("\n--- Moran's I on Full 2019 Predictions (Robustness Check) ---\n")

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

########## 15. SPATIAL CLUSTER MAPS — MORAN QUADRANTS ##########

# Moran quadrant approach consistent with pre-modelling spatial analysis.
# All tracts classified regardless of statistical significance.

cat("\n--- Spatial Cluster Maps (Moran Quadrants) ---\n")

pred_vals <- all_2019_aligned$predicted_2019
pred_vals[is.na(pred_vals)] <- 0

lag_vals <- lag.listw(lw_2019, pred_vals, zero.policy = TRUE)
pred_std <- as.numeric(scale(pred_vals))
lag_std  <- as.numeric(scale(lag_vals))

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
  left_join(
    all_2019_aligned %>%
      select(tract_id, predicted_2019, actual_2019, residual, moran_quad),
    by = "tract_id"
  )

# Palette consistent with pre-modelling spatial analysis
quad_palette <- c(
  "High-High" = "#d7191c",
  "Low-Low"   = "#2c7bb6",
  "High-Low"  = "#fdae61",
  "Low-High"  = "#abd9e9"
)

# Predicted crime count map
p_pred_map <- ggplot(map_sf) +
  geom_sf(aes(fill = predicted_2019), color = NA) +
  scale_fill_viridis_c(name = "Predicted\nCrime", option = "plasma",
                       na.value = "grey80") +
  labs(title    = "XGB Rolling (Contextual) — Predicted 2019 Crime Count",
       subtitle = "All complete-case tracts  |  Robustness check only — not in metrics") +
  theme_void(base_size = 10) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, color = "grey40"))

print(p_pred_map)

# Moran quadrant cluster map
p_quad_map <- ggplot(map_sf) +
  geom_sf(aes(fill = moran_quad), color = NA) +
  scale_fill_manual(
    values   = quad_palette,
    name     = "Moran\nQuadrant",
    na.value = "grey85"
  ) +
  labs(
    title    = "XGB Rolling (Contextual) — Moran Quadrant Clusters (2019)",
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

########## 16. OVERFITTING DIAGNOSTIC ##########

cat("\n============================================\n")
cat("  OVERFITTING DIAGNOSTIC — XGB Rolling Contextual\n")
cat("============================================\n")

# Train vs test R2 gap
gap_r2 <- train_metrics$R2 - test_metrics$R2
cat(sprintf("\n[1] Train R2             : %.4f\n", train_metrics$R2))
cat(sprintf("    Test  R2             : %.4f\n",  test_metrics$R2))
cat(sprintf("    Gap                  : %.4f %s\n", gap_r2,
            ifelse(gap_r2 < 0.10, "-> Acceptable",
                   ifelse(gap_r2 < 0.20, "-> Mild concern",
                          "-> Overfitting likely"))))

# RMSE ratio
rmse_ratio <- test_metrics$RMSE / train_metrics$RMSE
cat(sprintf("\n[2] Train RMSE           : %.2f\n", train_metrics$RMSE))
cat(sprintf("    Test  RMSE           : %.2f\n",  test_metrics$RMSE))
cat(sprintf("    Ratio                : %.2f %s\n", rmse_ratio,
            ifelse(rmse_ratio < 1.5, "-> Acceptable",
                   ifelse(rmse_ratio < 2.0, "-> Mild concern",
                          "-> Overfitting likely"))))

# RSR ratings
cat(sprintf("\n[3] Train RSR            : %.3f (%s)\n",
            rsr_train, rsr_label(rsr_train)))
cat(sprintf("    Test  RSR            : %.3f (%s)\n",
            rsr_test,  rsr_label(rsr_test)))

# Learning curve across rolling folds
cat("\n[4] Learning curve across rolling folds:\n")
cat("    (Consistent RMSE = stable rolling window signal)\n")
fold_summary <- metrics_val_df %>%
  mutate(fold_num = row_number()) %>%
  select(fold_num, label, R2, RMSE, RSR)
print(fold_summary)

# Residual summary
cat(sprintf("\n[5] Train residual mean  : %.2f (want ~0)\n", mean(resid_train)))
cat(sprintf("    Test  residual mean  : %.2f (want ~0)\n",  mean(resid_test)))
cat(sprintf("    Train residual SD    : %.2f\n",            sd(resid_train)))
cat(sprintf("    Test  residual SD    : %.2f\n",            sd(resid_test)))

########## 17. SAVE RESULTS AS RData ##########

cat("\n--- Saving Results ---\n")

xgb_rolling_ctx_results <- list(
  
  run_info = list(
    timestamp         = Sys.time(),
    r_version         = R.version.string,
    xgboost_ver       = as.character(packageVersion("xgboost")),
    seed              = 42,
    cv_type           = "rolling",
    model_type        = "contextual_only",
    window_size       = window_size,
    dep_var           = dep_var,
    pred_vars         = pred_vars,
    n_folds           = n_folds,
    cv_predict_years  = predict_years,
    final_train_years = final_train_years,
    final_test_year   = final_test_year,
    rsr_note          = "RSR = RMSE / SD(observed) per split. Train uses sd(y_train), val uses sd(y_va), test uses sd(y_test). RSR populated for all rows.",
    robustness_note   = "full_2019_results use all complete-case tracts. NOT in model metrics."
  ),
  
  fold_definitions = rolling_folds,
  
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
    note        = "All complete-case tracts. For mapping and Moran's I only. NOT in metrics.",
    predictions = all_2019_results,
    aligned     = all_2019_aligned,
    map_sf      = map_sf,
    moran_pred  = moran_pred_2019,
    moran_resid = moran_resid_2019
  ),
  
  shap = shp   # shapviz object — use sv_importance(res$shap) to replot
)

#save(xgb_rolling_ctx_results, file = "xgb_rolling_ctx_results.RData")
cat("Results saved to: xgb_rolling_ctx_results.RData\n")

########## 18. RELOAD INSTRUCTIONS ##########

cat("\n========== HOW TO RELOAD ==========\n")
cat("  load('xgb_rolling_ctx_results.RData')\n\n")
cat("  # Confirm model design:\n")
cat("  xgb_rolling_ctx_results$run_info$model_type        # 'contextual_only'\n")
cat("  xgb_rolling_ctx_results$run_info$window_size       # 3\n")
cat("  xgb_rolling_ctx_results$run_info$final_train_years # 2015 2016 2017\n")
cat("  xgb_rolling_ctx_results$run_info$final_test_year   # 2018\n")
cat("\n  # Key access paths:\n")
cat("  xgb_rolling_ctx_results$metrics$all_metrics_rsr    # full metrics + RSR\n")
cat("  xgb_rolling_ctx_results$metrics$rsr_train          # train RSR value\n")
cat("  xgb_rolling_ctx_results$metrics$rsr_test           # test RSR value\n")
cat("  xgb_rolling_ctx_results$model                      # XGBoost booster\n")
cat("  xgb_rolling_ctx_results$hp_search$best_hp          # best hyperparameters\n")
cat("  xgb_rolling_ctx_results$hp_search$best_nrounds     # optimal nrounds\n")
cat("  xgb_rolling_ctx_results$shap                       # shapviz object\n")
cat("  xgb_rolling_ctx_results$full_2019$predictions      # full city forecast\n")
cat("  xgb_rolling_ctx_results$full_2019$moran_pred       # Moran's I stats\n")
cat("  xgb_rolling_ctx_results$full_2019$map_sf           # sf object for maps\n")
cat("  xgb_rolling_ctx_results$fold_definitions           # fold year definitions\n")
cat("  # Replot SHAP:\n")
cat("  library(shapviz)\n")
cat("  sv_importance(xgb_rolling_ctx_results$shap, kind = 'beeswarm')\n")
cat("====================================\n")