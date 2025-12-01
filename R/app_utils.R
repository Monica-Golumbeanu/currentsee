#' Get Filter Variables
#'
#' Identifies which columns in the data should be used as filter variables
#' by excluding core Sankey construction columns.
#'
#' @param data A data frame containing the pathway data
#' @return A character vector of column names to be used as filter variables
#' @export
get_filter_vars <- function(data) {
  core_cols <- c("-4", "-3", "-2", "-1", "0", "1", "2", "3", "4",
                 "mean_prev", "mean_itn_cov", "mean_irs_cov",
                 "mean_cm_cov", "mean_chem_cov", "mean_vacc_cov")
  c("current", setdiff(names(data), c("current", core_cols)))
}

#' Apply Filter Selections
#'
#' Subsets the data based on user filter selections from Shiny inputs.
#' Filters are only applied when selection is not NULL or "All".
#'
#' @param data A data frame to be filtered
#' @param filter_vars Character vector of column names to filter on
#' @param input Shiny input object containing filter selections
#' @return A filtered data frame
#' @export
apply_filters <- function(data, filter_vars, input) {
  filtered_data <- data

  for (var in filter_vars) {
    selection <- input[[var]]
    if (!is.null(selection) && selection != "All") {
      filtered_data <- filtered_data[filtered_data[[var]] == selection, , drop = FALSE]
    }
  }

  filtered_data
}

#' Validate Current Selection
#'
#' Validates that the 'current' column has exactly one non-NA value
#' that is not "All", which is required for Sankey plot generation.
#'
#' @param data A data frame containing a 'current' column
#' @param step_columns Character vector of column names representing steps
#' @return NULL (function validates or throws error via shiny::validate)
#' @export
validate_current_selection <- function(data, step_columns) {
  current_vals <- unique(as.character(data$current))
  current_vals <- current_vals[!is.na(current_vals)]

  shiny::validate(
    shiny::need(
      length(current_vals) == 1 && current_vals != "All",
      "Choose a value for 'current' in the left panel to show the Sankey."
    ),
    shiny::need(
      nrow(data) > 0,
      "No matching pathways for this combination of filters."
    ),
    shiny::need(
      !all(apply(
        data[ , step_columns, drop = FALSE],
        1,
        function(row) all(is.na(row)))),
      "No possible steps."
    )
  )
}

#' Create Sankey Plot
#'
#' Generates a Sankey diagram with standardized parameters after
#' validating the input data.
#'
#' @param data A data frame containing pathway data
#' @param step_columns Character vector of column names representing steps
#' @return A Sankey plot object from currentsee::make_sankey()
#' @export
create_sankey_plot <- function(data, step_columns) {
  validate_current_selection(data, setdiff(step_columns, 0))

  shiny::validate(
    shiny::need(
      nrow(data[, step_columns]) > 0,
      "No matching pathways for this combination of filters."
    )
  )

  currentsee::make_sankey(
    data[, step_columns],
    node_width = 0.2,
    flow_label_font_size = 4,
    node_label_font_size = 5
  )
}

#' Create plots of the distributions of site features for all steps in a
#' Sankey diagram
#'
#' @param df_all data frame with all the filtered data
#' @param step_columns columns of the steps
#' @return ggplot2 list object with all the plots
#' @importFrom purrr map
#' @export
make_plots_per_step <- function(df_all, step_columns) {
  validate_current_selection(df_all, setdiff(step_columns, 0))

  shiny::validate(
    shiny::need(
      nrow(df_all[, step_columns]) > 0,
      "No matching pathways for this combination of filters."
    )
  )

  step_cols <- c("-3", "-2", "-1", "0", "1", "2", "3")

  # For each step column
  map(step_cols, function(step) {
    # print(step)
    df_step <- df_all %>%
      filter(!is.na(!!sym(step)))  # keep only rows with a package
    # print(df_step)
    # get unique packages for this step
    packages <- unique(df_step[[step]])
    # print(packages)
    # create plots per package
    plots_per_package <- map(packages, function(pkg) {
      df_pkg <- df_step %>% dplyr::filter(!!sym(step) == pkg)
      # print(df_pkg)
      list(
        package = pkg,
        distr = plot_distr_cov(df_pkg),
        bars = plot_bar_levels(df_pkg)
      )
    })

    list(
      step = step,
      plots = plots_per_package
    )

  })
}

#' Create plots of the distributions of site features
#'
#' Generates violin plots for numeric mean coverages
#'
#' @param df_step step in the Sankey diagram
#'
#' @return ggplot2 object representing the distribution plot
#' @import ggplot2
#' @export
plot_distr_cov <- function(df_step) {
  df_long <- df_step |>
    dplyr::select(model, mean_itn_cov, mean_irs_cov, mean_cm_cov, mean_chem_cov, mean_vacc_cov) |>
    pivot_longer(
      cols = starts_with("mean_"),
      names_to = "coverage_type",
      values_to = "value"
    )

  ggplot(df_long, aes(x = coverage_type, y = value, fill = model)) +
    # geom_violin(alpha = 0.7, trim = FALSE) +
    geom_boxplot(width = 0.1, position = position_dodge(0.9)) +
    labs(title = "Coverage distributions by model", x = NULL, y = "Mean coverage") +
    theme_bw() +
    ylim(-1, 1) +
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 45, hjust = 1))
}

#' Create barplots of the feature levels
#'
#' @param df_step step in the Sankey diagram
#'
#' @return ggplot2 object representing the barplot
#' @import ggplot2
#' @export
plot_bar_levels <- function(df_step) {
  df_long <- df_step |>
    select(model, itn_level, irs_level, cm_level, chem_level, vaccine_level) |>
    pivot_longer(
      cols = ends_with("_level"),
      names_to = "intervention",
      values_to = "level"
    )

  ggplot(df_long, aes(x = level, fill = model)) +
    geom_bar(aes(y = ..prop.., group = model),
             stat = "count",
             position = position_dodge(width = 0.9)) +
    scale_y_continuous(labels = scales::percent_format()) +
    labs(title = "Intervention level by model", x = "Level", y = "Proportion") +
    facet_wrap(~ intervention, scales = "free_y") +
    theme_bw() +
    theme(legend.position = "top")
}


#' Calculate Plot Width
#'
#' Calculates dynamic plot width based on the number of non-empty columns
#' within a specified step range.
#'
#' @param data A data frame containing the plot data
#' @param step_range Numeric vector of step values to include (e.g., -20:20)
#' @param width_per_col Numeric, width in pixels per column (default: 220)
#' @return Numeric value representing total plot width in pixels
#' @export
calculate_plot_width <- function(data, step_range, width_per_col = 220) {
  n_cols <- sum(names(data[, !sapply(data, function(x) all(is.na(x)))]) %in% paste(step_range))
  n_cols * width_per_col
}

#' Create Coverage Value Box
#'
#' Generates a styled HTML div showing data coverage percentage with
#' color-coded background and optional warning for low coverage.
#'
#' @param original_rows Numeric, total number of rows in original dataset
#' @param filtered_rows Numeric, number of rows after filtering
#' @return HTML div element with coverage information and styling
#' @export
create_coverage_box <- function(original_rows, filtered_rows) {
  percentage <- if (original_rows == 0) 0 else round((filtered_rows / original_rows) * 100, 1)

  # Dynamic color based on coverage percentage
  bg_color <- dplyr::case_when(
    percentage >= 80 ~ "#28a745",
    percentage >= 60 ~ "#6cb04a",
    percentage >= 40 ~ "#9bc53d",
    percentage >= 25 ~ "#ffc107",
    percentage >= 15 ~ "#fd7e14",
    TRUE ~ "#dc3545"
  )

  # Warning for very low coverage
  subtitle_text <- if (percentage < 10) {
    shiny::div(
      style = "font-size: 0.9em; margin-top: 8px; font-weight: bold;",
      "\u26a0 very few records matched"
    )
  } else {
    NULL
  }

  shiny::div(
    style = paste0(
      "background: linear-gradient(135deg, ", bg_color, " 0%, ",
      grDevices::adjustcolor(bg_color, alpha.f = 0.8), " 100%); ",
      "border-radius: 12px; padding: 20px; text-align: center; ",
      "color: white; box-shadow: 0 4px 15px rgba(0,0,0,0.2); ",
      "margin-bottom: 20px; transition: all 0.3s ease;"
    ),
    shiny::div(
      style = "display: flex; align-items: center; justify-content: center; margin-bottom: 10px;",
      bsicons::bs_icon("funnel", size = "1.2em", style = "margin-right: 15px;"),
      shiny::span("Records Matched", style = "font-size: 1.2em; font-weight: 500; margin-left: 8px;")
    ),
    shiny::div(
      style = "font-size: 2.5em; font-weight: bold; margin-bottom: 5px;",
      paste0(percentage, "%")
    ),
    subtitle_text
  )
}
