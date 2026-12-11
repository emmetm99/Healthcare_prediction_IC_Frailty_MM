# 7. Create saved performance, calibration, and subgroup-gap graphs from the
# outputs of segments 5 and 6.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

METRIC_OUTPUT_FILE <- file.path(INTERMEDIATE_DIR, "06_accuracy_fairness_outputs.rds")
PREDICTION_FILE <- file.path(INTERMEDIATE_DIR, "05_all_oos_predictions.rds")

if (!file.exists(METRIC_OUTPUT_FILE)) {
  stop("Run 06_Accuracy_Fairness_Bootstrap.R first. Missing: ", METRIC_OUTPUT_FILE)
}
if (!file.exists(PREDICTION_FILE)) {
  stop("Run 05_Out_of_Sample_Validation.R first. Missing: ", PREDICTION_FILE)
}

Metric_Outputs <- readRDS(METRIC_OUTPUT_FILE)

All_OOS_Predictions <- readRDS(PREDICTION_FILE)
GRAPH_DIR <- file.path(PLOT_DIR, "out_of_sample")
dir.create(GRAPH_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 7.1 Choose metrics and labels ----
# Plot only metrics with saved uncertainty intervals. Accuracy labels use
# "classification discrimination" for AUC; calibration-bias labels state the
# sign convention explicitly (prediction minus observed value).
PERFORMANCE_GRAPH_METRICS <- c(
  "AUC", "MAE", "RMSE", "Intensive_MAE", "Intensive_RMSE",
  "OOS_Mean_LogLik", "Use_Calibration_Bias", "Count_Calibration_Bias"
)
FAIRNESS_GRAPH_METRICS <- c(
  "AUC", "MAE", "RMSE", "OOS_Mean_LogLik",
  "Use_Calibration_Bias", "Count_Calibration_Bias"
)
METRIC_LABELS <- c(
  AUC = "Classification discrimination (weighted AUC)",
  MAE = "Total-count MAE",
  RMSE = "Total-count RMSE",
  Intensive_MAE = "Positive-count MAE",
  Intensive_RMSE = "Positive-count RMSE",
  OOS_Mean_LogLik = "Mean hurdle log-likelihood",
  Use_Calibration_Bias = "Use calibration bias (predicted − observed)",
  Count_Calibration_Bias = "Count calibration bias (predicted − observed)"
)

# ---- 7.2 Define plot-building helpers ----
# Draw the point estimate and bootstrap percentile interval across lag, model,
# outcome and validation design. Facets have separate y-scales for readability.
make_performance_plot <- function(metric, ci_data) {
  plot_data <- ci_data %>%
    dplyr::filter(Metric == metric, is.finite(Median)) %>%
    dplyr::mutate(Lag = factor(Lag, levels = sort(unique(Lag))))
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = Lag, y = Point_Estimate, colour = Model, group = Model)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
    ggplot2::geom_line(linewidth = 0.55, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.7, na.rm = TRUE) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = Lower_CI, ymax = Upper_CI),
      width = 0.12, linewidth = 0.45, na.rm = TRUE
    ) +
    ggplot2::facet_grid(Outcome ~ Validation, scales = "free_y") +
    ggplot2::labs(
      title = NULL, subtitle = NULL,
      x = "Prediction lag (waves)", y = METRIC_LABELS[[metric]], colour = "Model"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

# Plot max-minus-min subgroup ranges by stratifier. The gap is a magnitude, so
# the chart does not imply that one named group is inherently higher or better.
make_fairness_gap_plot <- function(outcome, metric, gap_data) {
  plot_data <- gap_data %>%
    dplyr::filter(Outcome == outcome, Metric == metric, is.finite(Median)) %>%
    dplyr::mutate(
      Lag = factor(Lag, levels = sort(unique(Lag))),
      Stratifier = factor(Stratifier, levels = unique(Stratifier))
    )
  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = Lag, y = Point_Estimate, colour = Model, group = Model)
  ) +
    ggplot2::geom_line(linewidth = 0.5, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.5, na.rm = TRUE) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = Lower_CI, ymax = Upper_CI),
      width = 0.12, linewidth = 0.4, na.rm = TRUE
    ) +
    ggplot2::facet_grid(Stratifier ~ Validation, scales = "free_y") +
    ggplot2::labs(
      title = NULL, subtitle = NULL,
      x = "Prediction lag (waves)",
      y = paste(METRIC_LABELS[[metric]], "range across groups"), colour = "Model"
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

# Bin predictions into deciles separately for each validation/outcome/lag/model.
# Each point compares weighted mean prediction with weighted mean observation;
# use calibration is distinct from total-count calibration.
make_calibration_bins <- function(data, outcome_type = c("use", "count")) {
  outcome_type <- match.arg(outcome_type)
  if (outcome_type == "use") {
    source <- data %>% dplyr::filter(!is.na(Observed_Use), is.finite(Pred_Use))
    source %>%
      dplyr::group_by(Validation, Outcome, Lag, Model) %>%
      dplyr::mutate(Prediction_Bin = dplyr::ntile(Pred_Use, 10L)) %>%
      dplyr::group_by(Validation, Outcome, Lag, Model, Prediction_Bin) %>%
      dplyr::summarise(
        Predicted = weighted_mean_safe(Pred_Use, Wgt_Scaled),
        Observed = weighted_mean_safe(Observed_Use, Wgt_Scaled),
        N = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::mutate(Component = "Any use")
  } else {
    source <- data %>% dplyr::filter(!is.na(Observed_Count), is.finite(Pred_Total_Count))
    source %>%
      dplyr::group_by(Validation, Outcome, Lag, Model) %>%
      dplyr::mutate(Prediction_Bin = dplyr::ntile(Pred_Total_Count, 10L)) %>%
      dplyr::group_by(Validation, Outcome, Lag, Model, Prediction_Bin) %>%
      dplyr::summarise(
        Predicted = weighted_mean_safe(Pred_Total_Count, Wgt_Scaled),
        Observed = weighted_mean_safe(Observed_Count, Wgt_Scaled),
        N = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::mutate(Component = "Total count")
  }
}

# Plot the decile summaries against the identity line. A calibrated model follows
# the diagonal; over/underprediction can be seen relative to that reference.
make_calibration_plot <- function(binned_data, validation, component) {
  data <- binned_data %>%
    dplyr::filter(Validation == validation, Component == component)
  observed_label <- if (component == "Any use") {
    "Weighted observed proportion using service"
  } else {
    "Weighted observed mean count"
  }
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = Predicted, y = Observed, colour = factor(Lag), group = factor(Lag))
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.5, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.2, na.rm = TRUE) +
    ggplot2::facet_grid(Outcome ~ Model, scales = "free") +
    ggplot2::labs(
      title = NULL, subtitle = NULL,
      x = "Weighted mean prediction", y = observed_label, colour = "Lag"
    ) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

# Calibration bins can be empty or have unusable weights; return NA rather than
# a non-finite result for those cells.
weighted_mean_safe <- function(x, weights) {
  keep <- is.finite(x) & is.finite(weights) & weights > 0
  if (!any(keep)) return(NA_real_)
  sum(x[keep] * weights[keep]) / sum(weights[keep])
}

# ---- 7.3 Plot performance and fairness intervals ----
# Join bootstrap limits to the non-bootstrap point estimates. The plotted point
# is the mean split-level summary, while the interval comes from the bootstrap.
Performance_Points <- Metric_Outputs$performance_summary %>%
  dplyr::select(Validation, Outcome, Lag, Model, dplyr::all_of(PERFORMANCE_GRAPH_METRICS)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(PERFORMANCE_GRAPH_METRICS),
    names_to = "Metric", values_to = "Point_Estimate"
  )

Performance_CI <- Metric_Outputs$bootstrap_performance_ci %>%
  dplyr::left_join(Performance_Points, by = c("Validation", "Outcome", "Lag", "Model", "Metric"))

Fairness_Points <- Metric_Outputs$fairness_gap_summary %>%
  dplyr::select(Validation, Outcome, Lag, Model, Stratifier, Metric, Gap) %>%
  dplyr::rename(Point_Estimate = Gap)
Fairness_Gap_CI <- Metric_Outputs$bootstrap_fairness_gap_ci %>%
  dplyr::left_join(
    Fairness_Points,
    by = c("Validation", "Outcome", "Lag", "Model", "Stratifier", "Metric")
  )

OOS_Plot_Objects <- list()

# Save performance and fairness-gap plots separately; each file can be reviewed
# or regenerated without rerunning model fitting or bootstrap calculations.
if (nrow(Performance_CI) > 0L) {
  for (metric in intersect(PERFORMANCE_GRAPH_METRICS, unique(Performance_CI$Metric))) {
    plot <- make_performance_plot(metric, Performance_CI)
    plot_key <- paste0("performance_", tolower(metric))
    OOS_Plot_Objects[[plot_key]] <- plot
    ggplot2::ggsave(
      filename = file.path(GRAPH_DIR, paste0(plot_key, ".png")),
      plot = plot, width = 14, height = 10, units = "in", dpi = 300
    )
  }
}

if (nrow(Fairness_Gap_CI) > 0L) {
  for (outcome in sort(unique(Fairness_Gap_CI$Outcome))) {
    for (metric in intersect(FAIRNESS_GRAPH_METRICS, unique(Fairness_Gap_CI$Metric))) {
      plot <- make_fairness_gap_plot(outcome, metric, Fairness_Gap_CI)
      plot_key <- paste0("fairness_gap_", tolower(outcome), "_", tolower(metric))
      OOS_Plot_Objects[[plot_key]] <- plot
      ggplot2::ggsave(
        filename = file.path(GRAPH_DIR, paste0(plot_key, ".png")),
        plot = plot, width = 14, height = 12, units = "in", dpi = 300
      )
    }
  }
}

# ---- 7.4 Build weighted calibration plots ----
# Normalize weights within each source-wave cell before pooling rows to form
# calibration bins, so a wave's raw weight total does not dominate the plot.
Calibration_Input <- All_OOS_Predictions %>%
  dplyr::group_by(Validation, Outcome, Lag, Split, Model, wave) %>%
  dplyr::mutate(
    Wgt_Scaled = WgtCalibrIndividual / mean(WgtCalibrIndividual)
  ) %>%
  dplyr::ungroup()

Calibration_Bins_Use <- make_calibration_bins(Calibration_Input, "use")

Calibration_Bins_Count <- make_calibration_bins(Calibration_Input, "count")

Calibration_Bins <- dplyr::bind_rows(Calibration_Bins_Use, Calibration_Bins_Count)
for (validation in unique(All_OOS_Predictions$Validation)) {
  for (component in c("Any use", "Total count")) {
    plot <- make_calibration_plot(Calibration_Bins, validation, component)
    plot_key <- paste0("calibration_", tolower(gsub("[^A-Za-z0-9]+", "_", validation)), "_", tolower(gsub("[^A-Za-z0-9]+", "_", component)))
    OOS_Plot_Objects[[plot_key]] <- plot
    ggplot2::ggsave(
      filename = file.path(GRAPH_DIR, paste0(plot_key, ".png")),
      plot = plot, width = 14, height = 10, units = "in", dpi = 300
    )
  }
}

# ---- 7.5 Save plot objects and calibration-bin data ----
# Also save the ggplot objects and bin-level data for later tuning or tabulation.
saveRDS_atomic(
  list(
    plots = OOS_Plot_Objects,
    calibration_bins = Calibration_Bins,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "07_graph_outputs.rds")
)
message("Saved ", length(OOS_Plot_Objects), " graphs to ", GRAPH_DIR)
