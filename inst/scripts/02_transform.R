# 02_transform.R ####
# Author: Simon Dedman
# Date: 2026-01-28
# Purpose: Test assumptions and transform data as needed
#
# Description:
#   1. Test assumptions (homogeneity, normality)
#   2. Diagnostic plots (residuals, QQ)
#   3. Distributional transformations (log, sqrt, reciprocal, power, arcsin)
#   4. Outlier handling (winsorize)
#   5. Scaling for modeling (stdize, range_stdize)
#   6. Encoding categorical variables (one-hot)
#
# Inputs:
#   - Cleaned data from 01_tidy-data.R
#
# Outputs:
#   - Diagnostic plots in outputs/02_transform/
#   - Transformed data objects




# Functions ####
## Assumption test functions ####

# Helper functions for this lecture now live in the package (statscourse::
# transform_helpers.R); library(statscourse) below loads them.
library(statscourse)



## Diagnostic plot functions ####






## Distributional transformation functions ####





















## Outlier functions ####



## Scaling functions ####







## Encoding functions ####





# Load data ####
# Load cleaned data from previous script
# source(here::here("inst", "scripts", "01_tidy-data.R"))
# Or load saved data:
# load(here::here("data", "cleaned_data.rda"))




# Test assumptions ####
## Example usage ####
# Fit a model first
# model <- lm(response ~ predictor, data = df)

# Test homogeneity of variance
# test_homogeneity(response ~ group, data = df)

# Test normality of residuals
# test_normality(residuals(model))

# Plot diagnostics
# plot_residuals_fitted(model, here::here("outputs", "02_transform", "residuals_fitted.png"))
# plot_residuals_histogram(residuals(model), here::here("outputs", "02_transform", "residuals_hist.png"))
# plot_qq(residuals(model), here::here("outputs", "02_transform", "qq_plot.png"))




# Apply distributional transformations ####
## Example usage ####
# Log transform
# df$var_log <- transform_log(df$var)
# df$var_original <- untransform_log(df$var_log)

# Square root transform
# df$var_sqrt <- transform_sqrt(df$var)
# df$var_original <- untransform_sqrt(df$var_sqrt)




# Handle outliers ####
## Example usage ####
# df$var_wins <- winsorize(df$var, probs = c(0.05, 0.95))




# Scale for modeling ####
## Example usage ####
# Standardize (0-1 with SD scaling)
# df$var_std <- stdize(df$var)
# df$var_original <- unstdize(df$var_std)

# Range standardize (simple 0-1)
# df$var_range <- range_stdize(df$var)
# df$var_original <- unrange_stdize(df$var_range)




# Encode categorical variables ####
## Example usage ####
# df_encoded <- df |>
#   one_hot_encode(category1) |>
#   one_hot_encode(category2)
