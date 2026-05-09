# Spatiotemporal Crime Prediction using Econometric and Machine Learning: A study of City of Los Angeles

This project focuses on predicting crime patterns using econometric models (Fixed-effects Negative Binomial), conventional machine learning models, and spatiotemporal machine learning models (XGBoost and Random Forest). The project uses processed panel data and compares actual crime values with predicted values from different models.

## Files Description

### Data Preparation

#### `data processing.R`

Cleans and prepares the raw data for analysis.

#### `census.R`

Processes census-related variables used in the prediction models.

#### `osm extraction.R`

Extracts or processes OpenStreetMap-related features.

#### `panel_final.csv`

Final balanced panel dataset used for modeling. Each row represents one geographic unit at one specific time period.

### Exploratory Analysis

#### `eda.R`

Performs exploratory data analysis to understand crime patterns and key variables.

### Econometric Models

#### `econometric models.R`

Runs econometric models as a baseline or comparison method.

### Machine Learning Models

The project includes Random Forest and XGBoost models using different prediction strategies. Two sets of variables are used: contextual-only variables and contextual-with-spatiotemporal variables.

#### Conventional Machine Learning Models

##### `cml_rf_expanding.R`

Random Forest model using an expanding window approach.

##### `cml_rf_rolling.R`

Random Forest model using a rolling window approach.

##### `cml_xgb_expanding.R`

XGBoost model using an expanding window approach.

##### `cml_xgb_rolling.R`

XGBoost model using a rolling window approach.

#### Spatiotemporal Machine Learning Models

##### `stml_rf_expanding.R`

Spatiotemporal Random Forest model using an expanding window approach.

##### `stml_rf_rolling.R`

Spatiotemporal Random Forest model using a rolling window approach.

##### `stml_xgb_expanding.R`

Spatiotemporal XGBoost model using an expanding window approach.

##### `stml_xgb_rolling.R`

Spatiotemporal XGBoost model using a rolling window approach.

### Model Evaluation

#### `comparison_actual_predicted.R`

Compares actual crime values with predicted values from the models.
