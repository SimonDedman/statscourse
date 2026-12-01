#' Shark capture records (raw course example)
#'
#' Example shark capture data used in the course, read from
#' `data-raw/mydata.csv` by `data-raw/DATASET.R`.
#'
#' @format A tibble with 1461 rows and 26 columns: `ID`, `event_dt`,
#'   `event_ts`, `gear`, `set_no`, `hook_bouy_no`, `time_in`, `time_out`,
#'   `soak_time`, `country`, `site`, `latitude`, `longitude`, `hook_depth_m`,
#'   `bait_type`, `bait_present`, `bite_off`, `common`, `species`, `sex`,
#'   `claspers_calcified`, `pcl`, `fl`, `tl`, `stl`, `estimate`.
#' @source `data-raw/mydata.csv`
"sharkdata"

#' Static explanatory variables for the capture locations
#'
#' Site-level variables, read from `data-raw/expvar-static.csv` by
#' `data-raw/DATASET.R`.
#'
#' @format A tibble with 1461 rows and 5 columns: `latitude`, `longitude`,
#'   `depth_m`, `substrate`, `habitat`.
#' @source `data-raw/expvar-static.csv`
"expvarstat"

#' Dynamic explanatory variables for each capture event
#'
#' Event-level environmental variables, read from
#' `data-raw/expvar-dynamic.csv` by `data-raw/DATASET.R`.
#'
#' @format A tibble with 1461 rows and 8 columns: `event_dt`, `event_ts`,
#'   `latitude`, `longitude`, `temperature_C`, `salinity_ppt`, `tide`,
#'   `do_mg_l`.
#' @source `data-raw/expvar-dynamic.csv`
"expvardy"

#' Cleaned shark captures joined to explanatory variables
#'
#' [sharkdata] cleaned and joined to [expvarstat] and [expvardy] by
#' `inst/scripts/01_tidy-data.R`.
#'
#' @format A tibble with 1364 rows and 33 columns: the 26 columns of
#'   [sharkdata] plus `depth_m`, `substrate`, `habitat`, `temperature_C`,
#'   `salinity_ppt`, `do_mg_l`, `tide`.
#' @source Built by `inst/scripts/01_tidy-data.R`.
"sharkdatajoined"
