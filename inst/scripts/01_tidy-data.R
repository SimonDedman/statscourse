# 01_tidy-data.R ####
# Author: Simon Dedman
# Date: 2026-01-28
# Purpose: Explore and clean shark data for analysis
#
# Description:
#   - Load raw shark data
#   - Generate histograms for numeric columns to identify outliers
#   - Generate bar plots for character columns to reveal patterns
#   - Filter data based on exploratory findings (gear type, country)
#
# Inputs:
#   - data/sharkdata.rda
#
# Outputs:
#   - outputs/01_explore-clean/histograms/*.png
#   - outputs/01_explore-clean/barplots/*.png


# Functions ####
## plot_numeric_histograms ####
# Helper functions for this lecture now live in the package (statscourse::
# plot_helpers.R); library(statscourse) below loads them.
library(statscourse)

## plot_character_barplots ####

## plot_spatial_map ####

usethis::use_package("rnaturalearth")


# Shark data (sharkdata) ####
## Load data ####
load(here::here("data", "sharkdata.rda"))


## Explore numeric columns ####
plot_numeric_histograms(
  sharkdata,
  here::here("outputs", "01_explore-clean", "histograms")
)

# Based on histograms, remove outliers from specific columns: check:
# lat ~27
# lon ~-80: both gear==Polyball, USA
# hook_buoy_number >60: gear==Gillnet


## Explore character columns ####
plot_character_barplots(
  sharkdata,
  here::here("outputs", "01_explore-clean", "barplots")
)

# Based on bar plots:
# country==USA is minority, drop
# gear != Drumline is minority, drop
# bait: could subset to bonito only?


## Filter data ####
sharkdata <- sharkdata |> # 1461 to 1364
  dplyr::filter(
    gear %in% c("Drumline-top", "Drumline-bottom"),
    country != "USA"
  )


## Spatial distribution ####
plot_spatial_map(
  sharkdata,
  here::here("outputs", "01_explore-clean", "sharkdata_spatial_distribution_cleaned.png"),
  title = "Shark Data Spatial Distribution After Cleaning"
)




# Static Explanatory Data (expvarstat) ####
## Load data ####
load(here::here("data", "expvarstat.rda"))

## Explore numeric columns ####
plot_numeric_histograms(
  expvarstat,
  here::here("outputs", "01_explore-clean", "histograms")
)

## Explore character columns ####
plot_character_barplots(
  expvarstat,
  here::here("outputs", "01_explore-clean", "barplots")
)

## Spatial distribution ####
plot_spatial_map(
  expvarstat,
  here::here("outputs", "01_explore-clean", "expvarstat_spatial_distribution.png"),
  title = "Static Explanatory Data Spatial Distribution"
)


# Dynamic Explanatory Data (expvardy) ####
## Load data ####
load(here::here("data", "expvardy.rda"))

## Explore numeric columns ####
plot_numeric_histograms(
  expvardy,
  here::here("outputs", "01_explore-clean", "histograms")
)

## Explore character columns ####
plot_character_barplots(
  expvardy,
  here::here("outputs", "01_explore-clean", "barplots")
)

## Spatial distribution ####
plot_spatial_map(
  expvardy,
  here::here("outputs", "01_explore-clean", "expvardy_spatial_distribution.png"),
  title = "Dynamic Explanatory Data Spatial Distribution"
)




# Join tables ####
## summarise to remove duplicates ####
expvarstatunique <- expvarstat |> # remove dupes, nrow 31473 before; 30055 after; 1418 removed. 159 vars before, 140 after, 19 removed
  dplyr::group_by(latitude, longitude) |>
  dplyr::summarise(
    dplyr::across(tidyselect::where(is.numeric), mean, na.rm = TRUE),
    dplyr::across(tidyselect::where(~ is.character(.x) | lubridate::is.POSIXt(.x)), dplyr::first)
  ) |> # library(lubridate)
  dplyr::mutate(
    dplyr::across(tidyselect::where(is.numeric), ~ ifelse(is.nan(.x), NA, .x)), # convert NaN to NA. POSIX needs lubridate
    dplyr::across(tidyselect::where(~ is.character(.x)), ~ ifelse(is.nan(.x), NA, .x))
  ) |> # https://community.rstudio.com/t/why-does-tidyrs-fill-work-with-nas-but-not-nans/25506/5
  dplyr::ungroup()

expvardyunique <- expvardy |> # remove dupes, nrow 31473 before; 30055 after; 1418 removed. 159 vars before, 140 after, 19 removed
  dplyr::group_by(latitude, longitude, event_dt, event_ts) |>
  dplyr::summarise(
    dplyr::across(tidyselect::where(is.numeric), mean, na.rm = TRUE),
    dplyr::across(tidyselect::where(~ is.character(.x) | lubridate::is.POSIXt(.x)), dplyr::first)
  ) |> # library(lubridate)
  dplyr::mutate(
    dplyr::across(tidyselect::where(is.numeric), ~ ifelse(is.nan(.x), NA, .x)), # convert NaN to NA. POSIX needs lubridate
    dplyr::across(tidyselect::where(~ is.character(.x)), ~ ifelse(is.nan(.x), NA, .x))
  ) |> # https://community.rstudio.com/t/why-does-tidyrs-fill-work-with-nas-but-not-nans/25506/5
  dplyr::ungroup()

sharkdatajoined <- sharkdata |> # 1364*26 -> 1364*33
  dplyr::left_join(
    expvarstatunique,
    by = c("latitude", "longitude")
  ) |>
  dplyr::left_join(
    expvardyunique,
    by = c("event_dt", "event_ts", "latitude", "longitude")
  )


## Explore numeric columns ####
plot_numeric_histograms(
  sharkdatajoined,
  here::here("outputs", "01_explore-clean", "histograms")
)

## Explore character columns ####
plot_character_barplots(
  sharkdatajoined,
  here::here("outputs", "01_explore-clean", "barplots")
)

## Spatial distribution ####
plot_spatial_map(
  sharkdatajoined,
  here::here("outputs", "01_explore-clean", "expvardy_spatial_distribution.png"),
  title = "Dynamic Explanatory Data Spatial Distribution"
)

# Save cleaned and joined data ####
usethis::use_data(sharkdatajoined, overwrite = TRUE)
