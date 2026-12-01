# Helper functions from the 01_tidy-data.R lecture script.

#' Plot histograms for all numeric columns
#'
#' @param df Data frame to plot
#' @param output_dir Output directory path (will be created if needed)
#'
#' @export
plot_numeric_histograms <- function(df, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df_name <- deparse(substitute(df))

  numeric_cols <- df |>
    dplyr::select(tidyselect::where(is.numeric)) |>
    names()

  purrr::walk(numeric_cols, \(col_name) {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[col_name]])) +
      ggplot2::geom_histogram(bins = 30) +
      ggplot2::labs(
        title = paste("Histogram of", col_name),
        x = col_name,
        y = "Frequency"
      ) +
      ggplot2::theme_minimal()

    ggplot2::ggsave(
      filename = file.path(output_dir, paste0(df_name, "_", col_name, "_histogram.png")),
      plot = p,
      width = 6,
      height = 4
    )
  })
}

#' Plot bar plots for all character columns
#'
#' @param df Data frame to plot
#' @param output_dir Output directory path (will be created if needed)
#'
#' @export
plot_character_barplots <- function(df, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df_name <- deparse(substitute(df))

  char_cols <- df |>
    dplyr::select(tidyselect::where(is.character)) |>
    names()

  purrr::walk(char_cols, \(col_name) {
    p <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = forcats::fct_infreq(.data[[col_name]]))
    ) +
      ggplot2::geom_bar() +
      ggplot2::labs(
        title = paste("Bar plot of", col_name),
        x = col_name,
        y = "Count"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    ggplot2::ggsave(
      filename = file.path(output_dir, paste0(df_name, "_", col_name, "_barplot.png")),
      plot = p,
      width = 8,
      height = 5
    )
  })
}

#' Plot spatial distribution map
#'
#' @param df Data frame with lon/lat columns
#' @param output_path Full output file path
#' @param lon_col Name of longitude column (default "longitude")
#' @param lat_col Name of latitude column (default "latitude")
#' @param title Plot title
#'
#' @export
plot_spatial_map <- function(df,
                             output_path,
                             lon_col = "longitude",
                             lat_col = "latitude",
                             title = "Spatial Distribution") {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")

  lon_vals <- df[[lon_col]]
  lat_vals <- df[[lat_col]]

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = world, fill = "antiquewhite") +
    ggplot2::geom_point(
      data = df,
      ggplot2::aes(x = .data[[lon_col]], y = .data[[lat_col]]),
      color = "blue",
      alpha = 0.5,
      size = 1
    ) +
    ggplot2::coord_sf(
      xlim = c(
        min(lon_vals) - 0.01 * abs(min(lon_vals)),
        max(lon_vals) + 0.01 * abs(max(lon_vals))
      ),
      ylim = c(
        min(lat_vals) - 0.01 * abs(min(lat_vals)),
        max(lat_vals) + 0.01 * abs(max(lat_vals))
      ),
      expand = FALSE
    ) +
    ggplot2::labs(
      title = title,
      x = "Longitude",
      y = "Latitude"
    ) +
    ggplot2::theme_minimal()

  ggplot2::ggsave(
    filename = output_path,
    plot = p,
    width = 8,
    height = 5
  )
}

