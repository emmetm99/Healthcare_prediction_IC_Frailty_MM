# 6. Calculate weighted and unweighted predictive metrics, subgroup performance
# gaps, and respondent-cluster bootstrap intervals from the saved OOS predictions.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

PREDICTION_FILE <- file.path(INTERMEDIATE_DIR, "05_all_oos_predictions.rds")
if (!file.exists(PREDICTION_FILE)) {
  stop("Run 05_Out_of_Sample_Validation.R first. Missing: ", PREDICTION_FILE)
}

All_OOS_Predictions <- readRDS(PREDICTION_FILE)

if (nrow(All_OOS_Predictions) == 0L) stop("The OOS prediction file is empty.")
PREDICTION_FILE_MTIME <- as.numeric(file.info(PREDICTION_FILE)$mtime)
PREDICTION_FILE_SIZE <- as.numeric(file.info(PREDICTION_FILE)$size)
PREDICTION_FILE_MD5 <- unname(tools::md5sum(PREDICTION_FILE))
BOOTSTRAP_CACHE_DIR <- file.path(INTERMEDIATE_DIR, "bootstrap_cells")
BOOTSTRAP_PROGRESS_DIR <- file.path(INTERMEDIATE_DIR, "bootstrap_progress")
dir.create(BOOTSTRAP_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(BOOTSTRAP_PROGRESS_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 6.1 Metric definitions and shared settings ----
# Metric inputs and stratifiers used throughout this segment. Calibration bias is
# prediction minus observation, so a negative value indicates underprediction.
# Fairness outputs include performance by subgroup and the max-minus-min range;
# emergency/planned status is retained only for the hospital temporal analysis.
METRIC_NAMES <- c(
  "AUC", "MAE", "RMSE", "Intensive_MAE", "Intensive_RMSE",
  "Intensive_Mean_LogLik", "OOS_Mean_LogLik",
  "Use_Calibration_Bias", "Count_Calibration_Bias"
)
BOOTSTRAP_METRICS <- METRIC_NAMES
BOOTSTRAP_KEYS <- c("Validation", "Outcome", "Lag")
SUBGROUP_STRATIFIERS <- c(
  "Age band", "Gender", "Education", "Supplementary health insurance",
  "IC quintile (absolute)", "Frailty quintile (absolute)",
  "Multimorbidity quintile (absolute)", "IC quintile (age residual)",
  "Frailty quintile (age residual)", "Multimorbidity quintile (age residual)",
  "Observed service use", "Hospitalisation emergency status"
)
CI_LEVELS <- c(0.025, 0.50, 0.975)

# ---- 6.2 Metric and likelihood helpers ----
# A frequency-weighted mean is used for unweighted-by-survey metrics, where
# bootstrap respondent multiplicities act as frequency weights.
safe_mean <- function(x, frequency = rep(1, length(x))) {
  keep <- is.finite(x) & is.finite(frequency) & frequency > 0
  if (!any(keep)) return(NA_real_)
  sum(x[keep] * frequency[keep]) / sum(frequency[keep])
}

# Survey-weighted mean that safely returns NA when no positive finite weights
# remain after outcome-specific missingness is applied.
weighted_mean_safe <- function(x, weights) {
  keep <- is.finite(x) & is.finite(weights) & weights > 0
  if (!any(keep)) return(NA_real_)
  sum(x[keep] * weights[keep]) / sum(weights[keep])
}

# Calculate weighted AUC from weighted case/control pairs. Tied predicted values
# receive half credit; a split with only one outcome class has no defined AUC.
weighted_auc <- function(observed, predicted, weights) {
  keep <- is.finite(observed) & is.finite(predicted) & is.finite(weights) & weights > 0
  observed <- observed[keep]
  predicted <- predicted[keep]
  weights <- weights[keep]
  if (length(unique(observed)) < 2L) return(NA_real_)
  auc_groups <- tibble::tibble(observed = observed, predicted = predicted, weight = weights) %>%
    dplyr::group_by(predicted) %>%
    dplyr::summarise(
      cases = sum(weight[observed == 1]),
      controls = sum(weight[observed == 0]),
      .groups = "drop"
    ) %>%
    dplyr::arrange(predicted) %>%
    dplyr::mutate(controls_below = dplyr::lag(cumsum(controls), default = 0))
  case_total <- sum(auc_groups$cases)
  control_total <- sum(auc_groups$controls)
  if (case_total <= 0 || control_total <= 0) return(NA_real_)
  sum(auc_groups$cases * (auc_groups$controls_below + 0.5 * auc_groups$controls)) /
    (case_total * control_total)
}

# Row-level log likelihood for the complete hurdle model: zeros use the Bernoulli
# part, while positive counts use a zero-truncated Poisson distribution.
calculate_hurdle_loglik <- function(data) {
  epsilon <- 1e-12
  p <- pmin(pmax(data$Pred_Use, epsilon), 1 - epsilon)
  lambda <- pmax(data$Pred_Positive_Lambda, epsilon)
  use <- data$Observed_Use
  count <- data$Observed_Count
  contribution <- rep(NA_real_, nrow(data))
  zero_rows <- !is.na(use) & use == 0
  contribution[zero_rows] <- log1p(-p[zero_rows])
  positive_rows <- !is.na(use) & use == 1 & !is.na(count) & count > 0
  contribution[positive_rows] <- log(p[positive_rows]) +
    stats::dpois(count[positive_rows], lambda[positive_rows], log = TRUE) -
    log(-expm1(-lambda[positive_rows]))
  contribution
}

# Positive-count model log likelihood, evaluated only where the observed count
# is positive and available.
calculate_intensive_loglik <- function(data) {
  epsilon <- 1e-12
  count <- data$Observed_Count
  lambda <- pmax(data$Pred_Positive_Lambda, epsilon)
  keep <- !is.na(count) & count > 0 & is.finite(lambda)
  result <- rep(NA_real_, nrow(data))
  result[keep] <- stats::dpois(count[keep], lambda[keep], log = TRUE) -
    log(-expm1(-lambda[keep]))
  result
}

# Return the metric set for one model/group/split. Total-count errors use the
# unconditional prediction p(use) × E[count | use]; intensive errors compare
# positive counts only. Raw and survey-weighted metrics are kept side by side.
calculate_metric_vector <- function(data) {
  use_error <- data$Pred_Use - data$Observed_Use
  count_error <- data$Pred_Total_Count - data$Observed_Count
  intensive <- !is.na(data$Observed_Count) & data$Observed_Count > 0 &
    !is.na(data$Pred_Positive_Count)
  intensive_error <- data$Observed_Count - data$Pred_Positive_Count
  hurdle_ll <- if ("Hurdle_LogLik" %in% names(data)) data$Hurdle_LogLik else calculate_hurdle_loglik(data)
  intensive_ll <- if ("Intensive_LogLik" %in% names(data)) data$Intensive_LogLik else calculate_intensive_loglik(data)
  raw_frequency <- if ("Bootstrap_Frequency" %in% names(data)) data$Bootstrap_Frequency else rep(1, nrow(data))
  survey_weight <- if ("Wgt_Scaled" %in% names(data)) data$Wgt_Scaled else data$WgtCalibrIndividual
  tibble::tibble(
    AUC_Raw = weighted_auc(data$Observed_Use, data$Pred_Use, raw_frequency),
    MAE_Raw = safe_mean(abs(count_error), raw_frequency),
    RMSE_Raw = sqrt(safe_mean(count_error^2, raw_frequency)),
    AUC = weighted_auc(data$Observed_Use, data$Pred_Use, survey_weight),
    MAE = weighted_mean_safe(abs(count_error), survey_weight),
    RMSE = sqrt(weighted_mean_safe(count_error^2, survey_weight)),
    Intensive_MAE = weighted_mean_safe(abs(intensive_error[intensive]), survey_weight[intensive]),
    Intensive_RMSE = sqrt(weighted_mean_safe(intensive_error[intensive]^2, survey_weight[intensive])),
    Intensive_Mean_LogLik = weighted_mean_safe(intensive_ll, survey_weight),
    OOS_Mean_LogLik = weighted_mean_safe(hurdle_ll, survey_weight),
    Use_Calibration_Bias = weighted_mean_safe(use_error, survey_weight),
    Count_Calibration_Bias = weighted_mean_safe(count_error, survey_weight),
    N_Use = sum(!is.na(data$Observed_Use) * raw_frequency),
    N_Count = sum(!is.na(data$Observed_Count) * raw_frequency),
    N_Individuals = dplyr::n_distinct(data$mergeid[raw_frequency > 0])
  )
}

# ---- 6.3 Define fairness groups and weights ----
# Create subgroup membership once per prediction row and reuse it for every model.
# This keeps subgroup cut points comparable across model specifications. Absolute
# and age-residual quintiles are both included; observed use and emergency status
# are outcome-defined groups rather than model predictors.
# The row-level labels are shared across model types within each validation cell.
make_fairness_labels <- function(data) {
  # Generate group labels once per observed prediction row, then join them to
  # every model. Quintiles therefore use the same cut points for all models.
  base <- data %>%
    dplyr::arrange(Model) %>%
    dplyr::distinct(Split, Prediction_Row_ID, .keep_all = TRUE)
  labels <- list()
  add_labels <- function(name, group, order) {
    labels[[length(labels) + 1L]] <<- tibble::tibble(
      Split = base$Split,
      Prediction_Row_ID = base$Prediction_Row_ID,
      Stratifier = name,
      Fairness_Group = as.character(group),
      Group_Order = as.numeric(order)
    )
  }

  age_band <- dplyr::case_when(
    base$AgeAtInterview >= 50 & base$AgeAtInterview < 60 ~ "50-59",
    base$AgeAtInterview >= 60 & base$AgeAtInterview < 70 ~ "60-69",
    base$AgeAtInterview >= 70 & base$AgeAtInterview < 80 ~ "70-79",
    base$AgeAtInterview >= 80 & base$AgeAtInterview < 90 ~ "80-89",
    base$AgeAtInterview >= 90 ~ "90+",
    TRUE ~ NA_character_
  )
  add_labels("Age band", age_band, match(age_band, c("50-59", "60-69", "70-79", "80-89", "90+")))
  add_labels("Gender", base$gender_factor, match(as.character(base$gender_factor), c("Male", "Female")))
  add_labels("Education", base$Education_Group, match(as.character(base$Education_Group), c("Low", "Medium", "High")))

  insurance <- dplyr::case_when(
    base$wave >= 5 & base$HealthInsuranceSup == 0 ~ "No",
    base$wave >= 5 & base$HealthInsuranceSup == 1 ~ "Yes",
    TRUE ~ NA_character_
  )
  add_labels("Supplementary health insurance", insurance, match(insurance, c("No", "Yes")))

  quintile_label <- function(x) {
    q <- rep(NA_integer_, length(x))
    valid <- !is.na(x)
    if (sum(valid) > 0L) q[valid] <- dplyr::ntile(x[valid], 5L)
    paste0("Q", q)
  }
  quintile_order <- function(x) suppressWarnings(as.numeric(sub("^Q", "", x)))
  quintile_columns <- c(
    "IC" = "IC quintile (absolute)",
    "SHAREFIx37" = "Frailty quintile (absolute)",
    "Multimorbidity_Count" = "Multimorbidity quintile (absolute)",
    "IC_AgeResidual_Zero" = "IC quintile (age residual)",
    "Frailty_AgeResidual_Zero" = "Frailty quintile (age residual)",
    "Multimorbidity_AgeResidual_Zero" = "Multimorbidity quintile (age residual)"
  )
  for (variable in names(quintile_columns)) {
    q <- quintile_label(base[[variable]])
    add_labels(unname(quintile_columns[[variable]]), q, quintile_order(q))
  }

  use_group <- dplyr::case_when(
    base$Observed_Use == 0 ~ "No use",
    base$Observed_Use == 1 ~ "Use",
    TRUE ~ NA_character_
  )
  add_labels("Observed service use", use_group, match(use_group, c("No use", "Use")))

  if (all(unique(data$Validation) == "Temporal") && all(unique(data$Outcome) == "Hospital")) {
    emergency_order <- c("No hospitalisation", "Planned/non-emergency", "Emergency")
    add_labels(
      "Hospitalisation emergency status",
      base$Hospital_Emergency_Status,
      match(base$Hospital_Emergency_Status, emergency_order)
    )
  }

  dplyr::bind_rows(labels) %>%
    dplyr::filter(!is.na(Fairness_Group))
}

# Scale survey weights to mean one within each validation/split/model/wave cell.
# In bootstrap runs, respondent resampling frequencies multiply the original
# survey weight before this within-wave normalization.
add_metric_weights <- function(data, frequency_column = NULL) {
  if (is.null(frequency_column) || !frequency_column %in% names(data)) {
    data$Bootstrap_Frequency <- 1
  }
  out <- data %>%
    dplyr::group_by(Validation, Outcome, Lag, Split, Model, wave) %>%
    dplyr::mutate(
      Wgt_Scaled = WgtCalibrIndividual * Bootstrap_Frequency /
        mean(WgtCalibrIndividual * Bootstrap_Frequency)
    ) %>%
    dplyr::ungroup()
  out$Hurdle_LogLik <- calculate_hurdle_loglik(out)
  out$Intensive_LogLik <- calculate_intensive_loglik(out)
  out
}

# Apply the same metric function to any requested grouping, including the
# overall, split-specific and subgroup summaries below.
summarise_metric_groups <- function(data, grouping_vars) {
  data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(grouping_vars))) %>%
    dplyr::group_modify(~ calculate_metric_vector(.x)) %>%
    dplyr::ungroup()
}

# Resample distinct respondents with replacement inside each design-specific
# stratum. Returning a multiplicity for every person lets all their waves and
# model rows enter together, preserving the respondent cluster.
bootstrap_person_frequencies <- function(data) {
  people <- data %>%
    dplyr::distinct(Split, Bootstrap_Stratum, mergeid)
  group_rows <- people %>% dplyr::group_by(Split, Bootstrap_Stratum) %>% dplyr::group_split()
  dplyr::bind_rows(lapply(group_rows, function(group_data) {
    ids <- group_data$mergeid
    sampled <- ids[sample.int(length(ids), size = length(ids), replace = TRUE)]
    frequency <- tabulate(match(sampled, ids), nbins = length(ids))
    tibble::tibble(
      Split = group_data$Split[[1]],
      Bootstrap_Stratum = group_data$Bootstrap_Stratum[[1]],
      mergeid = ids,
      Bootstrap_Frequency = as.numeric(frequency)
    )
  }))
}

# Summarise replicate estimates with percentile limits and a median. Keep a count
# of valid replicates because some subgroup/metric cells may be undefined.
safe_ci <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(Lower_CI = NA_real_, Median = NA_real_, Upper_CI = NA_real_, Valid_Replicates = 0L))
  stats::setNames(
    c(stats::quantile(x, CI_LEVELS[[1]], names = FALSE), stats::median(x),
      stats::quantile(x, CI_LEVELS[[3]], names = FALSE), length(x)),
    c("Lower_CI", "Median", "Upper_CI", "Valid_Replicates")
  )
}

# ---- 6.4 Respondent-cluster bootstrap with resumable chunks ----
# Bootstrap one validation/outcome/lag cell. Completed replicate chunks store
# their arrays and the post-chunk RNG state, so a restart can resume reproducibly.
run_cell_bootstrap <- function(
  cell, fairness_labels, n_replicates, checkpoint_dir,
  checkpoint_signature, seed, checkpoint_interval
) {
  validation <- unique(cell$Validation)
  outcome <- unique(cell$Outcome)
  lag <- unique(cell$Lag)
  if (length(validation) != 1L || length(outcome) != 1L || length(lag) != 1L) {
    stop("Bootstrap cell must contain one validation/outcome/lag combination.")
  }
  bootstrap_stratum <- dplyr::case_when(
    # Preserve the design's sampling unit: country × fold for CV, country for
    # temporal validation, and the held-out country for country validation.
    validation == "10FoldCV" ~ paste(as.character(cell$country_factor), cell$Split, sep = "::"),
    validation == "Temporal" ~ as.character(cell$country_factor),
    TRUE ~ as.character(cell$Heldout_Country)
  )
  cell$Bootstrap_Stratum <- bootstrap_stratum
  overall_array <- array(
    NA_real_, dim = c(n_replicates, length(MODEL_TYPES), length(BOOTSTRAP_METRICS)),
    dimnames = list(NULL, MODEL_TYPES, BOOTSTRAP_METRICS)
  )
  stratifiers <- intersect(SUBGROUP_STRATIFIERS, unique(fairness_labels$Stratifier))
  gap_array <- array(
    NA_real_, dim = c(n_replicates, length(MODEL_TYPES), length(stratifiers), length(BOOTSTRAP_METRICS)),
    dimnames = list(NULL, MODEL_TYPES, stratifiers, BOOTSTRAP_METRICS)
  )

  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  completed <- 0L
  chunk_index <- 1L
  chunk_paths <- sort(list.files(
    checkpoint_dir, pattern = "^chunk_[0-9]{5}\\.rds$", full.names = TRUE
  ))
  last_rng_kind <- NULL
  last_rng_state <- NULL
  for (chunk_file in chunk_paths) {
    saved <- tryCatch(readRDS(chunk_file), error = function(e) NULL)
    expected_start <- completed + 1L
    expected_end <- min(n_replicates, expected_start + checkpoint_interval - 1L)
    saved_n <- if (!is.null(saved)) saved$end - saved$start + 1L else -1L
    valid_chunk <- !is.null(saved) &&
      identical(saved$signature, checkpoint_signature) &&
      identical(saved$start, expected_start) &&
      identical(saved$end, expected_end) &&
      identical(dim(saved$overall), c(saved_n, length(MODEL_TYPES), length(BOOTSTRAP_METRICS))) &&
      identical(dim(saved$gaps), c(saved_n, length(MODEL_TYPES), length(stratifiers), length(BOOTSTRAP_METRICS))) &&
      length(saved$rng_state) > 0L && length(saved$rng_kind) == 3L
    # A missing, corrupted, out-of-order or incompatible chunk invalidates that
    # point onward; discard it and later chunks, then safely regenerate them.
    if (!valid_chunk) {
      chunk_numbers <- suppressWarnings(as.integer(sub(
        "^chunk_([0-9]{5})\\.rds$", "\\1", basename(chunk_paths)
      )))
      unlink(chunk_paths[chunk_numbers >= chunk_index])
      break
    }
    overall_array[expected_start:expected_end, , , drop = FALSE] <- saved$overall
    gap_array[expected_start:expected_end, , , drop = FALSE] <- saved$gaps
    completed <- expected_end
    chunk_index <- chunk_index + 1L
    last_rng_kind <- saved$rng_kind
    last_rng_state <- saved$rng_state
  }

  if (completed > 0L) {
    restore_project_rng(last_rng_kind, last_rng_state)
    message("Resuming bootstrap at replicate ", completed + 1L, " of ", n_replicates)
  } else {
    set_project_seed(seed)
  }

  while (completed < n_replicates) {
    # Keep all waves for each sampled respondent by joining the respondent's
    # bootstrap frequency back to prediction rows before any metric is computed.
    chunk_start <- completed + 1L
    chunk_end <- min(n_replicates, chunk_start + checkpoint_interval - 1L)
    for (replicate in seq.int(chunk_start, chunk_end)) {
      frequency_map <- bootstrap_person_frequencies(cell)
      sampled_base <- cell %>%
        dplyr::left_join(frequency_map, by = c("Split", "Bootstrap_Stratum", "mergeid")) %>%
        dplyr::filter(Bootstrap_Frequency > 0)
      weighted_base <- add_metric_weights(sampled_base, "Bootstrap_Frequency")
      sampled_expanded <- weighted_base %>%
        dplyr::left_join(fairness_labels, by = c("Split", "Prediction_Row_ID")) %>%
        dplyr::bind_rows(
          weighted_base %>% dplyr::mutate(
            Stratifier = "Overall", Fairness_Group = "Overall", Group_Order = 0
          )
        )
      replicate_metrics <- summarise_metric_groups(
        sampled_expanded,
        c("Split", "Model", "Stratifier", "Fairness_Group")
      )
      # Average split-level metrics equally within each replicate. This prevents
      # larger folds/countries from dominating merely because they contain more
      # test records, matching the summaries reported outside the bootstrap.
      equal_unit <- replicate_metrics %>%
        dplyr::group_by(Model, Stratifier, Fairness_Group) %>%
        dplyr::summarise(
          dplyr::across(dplyr::all_of(BOOTSTRAP_METRICS), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
          .groups = "drop"
        )
      for (model in MODEL_TYPES) {
        overall_row <- equal_unit %>% dplyr::filter(Model == model, Stratifier == "Overall")
        if (nrow(overall_row)) {
          overall_array[replicate, model, ] <- as.numeric(unlist(
            overall_row[1, BOOTSTRAP_METRICS], use.names = FALSE
          ))
        }
        for (stratifier in stratifiers) {
          group_metrics <- equal_unit %>% dplyr::filter(Model == model, Stratifier == stratifier)
          if (nrow(group_metrics) < 2L) next
          for (metric in BOOTSTRAP_METRICS) {
            values <- group_metrics[[metric]]
            values <- values[is.finite(values)]
            if (length(values) >= 2L) {
              gap_array[replicate, model, stratifier, metric] <- max(values) - min(values)
            }
          }
        }
      }
    }

    # Commit the completed chunk and its post-chunk RNG state atomically.
    saveRDS_atomic(
      list(
        signature = checkpoint_signature,
        start = chunk_start,
        end = chunk_end,
        overall = overall_array[chunk_start:chunk_end, , , drop = FALSE],
        gaps = gap_array[chunk_start:chunk_end, , , drop = FALSE],
        rng_kind = RNGkind(),
        rng_state = .Random.seed
      ),
      file.path(checkpoint_dir, sprintf("chunk_%05d.rds", chunk_index))
    )
    completed <- chunk_end
    chunk_index <- chunk_index + 1L
    message("Saved bootstrap checkpoint at replicate ", completed, " of ", n_replicates)
  }

  # Build intervals for each model, model-minus-baseline contrasts, and subgroup
  # disparity ranges from the same resampled respondent sets.
  overall_ci <- purrr::map_dfr(MODEL_TYPES, function(model) {
    purrr::map_dfr(BOOTSTRAP_METRICS, function(metric) {
      ci <- safe_ci(overall_array[, model, metric])
      tibble::tibble(
        Validation = validation, Outcome = outcome, Lag = lag,
        Model = model, Metric = metric, !!!as.list(ci)
      )
    })
  })
  comparison_ci <- purrr::map_dfr(setdiff(MODEL_TYPES, "Baseline"), function(model) {
    purrr::map_dfr(BOOTSTRAP_METRICS, function(metric) {
      differences <- overall_array[, model, metric] - overall_array[, "Baseline", metric]
      ci <- safe_ci(differences)
      tibble::tibble(
        Validation = validation, Outcome = outcome, Lag = lag,
        Model = model, Reference_Model = "Baseline", Metric = metric,
        !!!as.list(ci)
      )
    })
  })
  gap_ci <- purrr::map_dfr(MODEL_TYPES, function(model) {
    purrr::map_dfr(stratifiers, function(stratifier) {
      purrr::map_dfr(BOOTSTRAP_METRICS, function(metric) {
        ci <- safe_ci(gap_array[, model, stratifier, metric])
        tibble::tibble(
          Validation = validation, Outcome = outcome, Lag = lag,
          Model = model, Stratifier = stratifier, Metric = metric,
          !!!as.list(ci)
        )
      })
    })
  })
  list(performance = overall_ci, comparison = comparison_ci, fairness_gap = gap_ci)
}
# ---- 6.5 Summarise predictions and subgroup gaps ----
# Derive shared fairness groups for each validation/outcome/lag cell, then join
# those labels to every model's predictions. Model scores do not define groups.

Fairness_Label_Lists <- list()
fairness_cell_keys <- unique(All_OOS_Predictions[, BOOTSTRAP_KEYS])
for (key_index in seq_len(nrow(fairness_cell_keys))) {
  key <- fairness_cell_keys[key_index, , drop = FALSE]
  cell <- All_OOS_Predictions %>%
    dplyr::filter(
      Validation == key$Validation[[1]],
      Outcome == key$Outcome[[1]],
      Lag == key$Lag[[1]]
    )
  Fairness_Label_Lists[[length(Fairness_Label_Lists) + 1L]] <- make_fairness_labels(cell) %>%
    dplyr::mutate(
      Validation = key$Validation[[1]],
      Outcome = key$Outcome[[1]],
      Lag = key$Lag[[1]],
      .before = 1
    )
}
Fairness_Labels <- dplyr::bind_rows(Fairness_Label_Lists)

Weighted_OOS_Predictions <- add_metric_weights(All_OOS_Predictions)

Fairness_OOS_Predictions <- Weighted_OOS_Predictions %>%
  dplyr::left_join(Fairness_Labels, by = c("Validation", "Outcome", "Lag", "Split", "Prediction_Row_ID"))
Overall_OOS_Predictions <- Weighted_OOS_Predictions %>%
  dplyr::mutate(Stratifier = "Overall", Fairness_Group = "Overall", Group_Order = 0)

Labeled_OOS_Predictions <- dplyr::bind_rows(Overall_OOS_Predictions, Fairness_OOS_Predictions)

# Summarise each split first; the following summaries average those split-level
# metrics equally, so the CV, temporal and country designs have the same unit of
# aggregation for model comparison.
OOS_Performance_By_Split <- Labeled_OOS_Predictions %>%
  dplyr::filter(Stratifier == "Overall") %>%
  summarise_metric_groups(c("Validation", "Outcome", "Lag", "Model", "Split"))
OOS_Performance_Summary <- OOS_Performance_By_Split %>%
  dplyr::group_by(Validation, Outcome, Lag, Model) %>%
  dplyr::summarise(
    dplyr::across(dplyr::all_of(c(METRIC_NAMES, "AUC_Raw", "MAE_Raw", "RMSE_Raw")),
                  ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
    Splits = dplyr::n(),
    .groups = "drop"
  )

Fairness_Performance_By_Split <- Labeled_OOS_Predictions %>%
  dplyr::filter(Stratifier != "Overall") %>%
  summarise_metric_groups(c(
    "Validation", "Outcome", "Lag", "Model", "Split",
    "Stratifier", "Fairness_Group", "Group_Order"
  ))
Fairness_Performance_Summary <- Fairness_Performance_By_Split %>%
  dplyr::group_by(Validation, Outcome, Lag, Model, Stratifier, Fairness_Group, Group_Order) %>%
  dplyr::summarise(
    dplyr::across(dplyr::all_of(METRIC_NAMES),
                  ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
    Splits = dplyr::n(),
    .groups = "drop"
  )

# Report subgroup performance and its range. A range measures disparity magnitude
# but does not identify which subgroup has the better or worse value.
Fairness_Gap_Summary <- Fairness_Performance_Summary %>%
  dplyr::group_by(Validation, Outcome, Lag, Model, Stratifier) %>%
  dplyr::summarise(
    dplyr::across(dplyr::all_of(METRIC_NAMES), ~ {
      values <- .x[is.finite(.x)]
      if (length(values) < 2L) NA_real_ else max(values) - min(values)
    }),
    Groups = dplyr::n_distinct(Fairness_Group),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(METRIC_NAMES), names_to = "Metric", values_to = "Gap"
  )

# ---- 6.6 Run or resume bootstrap cells ----
# Cache each bootstrap cell separately so a later run can skip completed cells.
# If a cell is interrupted, `run_cell_bootstrap()` resumes from its last saved
# chunk while matching the prediction content, seed, RNG kind and R version.
Bootstrap_Performance_CI <- list()
Bootstrap_Model_Comparison_CI <- list()
Bootstrap_Fairness_Gap_CI <- list()
if (BOOTSTRAP_REPLICATES > 0L) {
  cell_keys <- unique(All_OOS_Predictions[, BOOTSTRAP_KEYS])
  for (cell_index in seq_len(nrow(cell_keys))) {
    key <- cell_keys[cell_index, , drop = FALSE]
    cell <- All_OOS_Predictions %>%
      dplyr::filter(
        Validation == key$Validation[[1]],
        Outcome == key$Outcome[[1]],
        Lag == key$Lag[[1]]
      )
    labels <- Fairness_Labels %>%
      dplyr::filter(
        Validation == key$Validation[[1]],
        Outcome == key$Outcome[[1]],
        Lag == key$Lag[[1]]
      ) %>%
      dplyr::select(-Validation, -Outcome, -Lag)
    message(
      "Bootstrapping ", key$Validation[[1]], " / ", key$Outcome[[1]],
      " / lag ", key$Lag[[1]], " (", BOOTSTRAP_REPLICATES, " respondent-cluster replicates)"
    )
    cache_key <- gsub(
      "[^A-Za-z0-9_-]+", "-",
      paste(key$Validation[[1]], key$Outcome[[1]], key$Lag[[1]], sep = "_")
    )
    cache_file <- file.path(BOOTSTRAP_CACHE_DIR, paste0(cache_key, ".rds"))
    cell_seed <- RANDOM_SEED + cell_index
    checkpoint_signature <- list(
      specification_id = ANALYSIS_SPECIFICATION_ID,
      prediction_file_size = PREDICTION_FILE_SIZE,
      prediction_file_md5 = PREDICTION_FILE_MD5,
      replicates = BOOTSTRAP_REPLICATES,
      cell = list(
        validation = as.character(key$Validation[[1]]),
        outcome = as.character(key$Outcome[[1]]),
        lag = as.integer(key$Lag[[1]])
      ),
      seed = cell_seed,
      rng_kind = RNG_KIND,
      checkpoint_interval = BOOTSTRAP_CHECKPOINT_INTERVAL,
      r_version = as.character(getRversion())
    )
    checkpoint_dir <- file.path(BOOTSTRAP_PROGRESS_DIR, cache_key)
    cached_boot <- if (file.exists(cache_file)) {
      tryCatch(readRDS(cache_file), error = function(e) NULL)
    } else {
      NULL
    }
    cache_base_matches <- !is.null(cached_boot) &&
      identical(cached_boot$specification_id, ANALYSIS_SPECIFICATION_ID) &&
      identical(cached_boot$prediction_file_size, PREDICTION_FILE_SIZE) &&
      identical(cached_boot$replicates, BOOTSTRAP_REPLICATES)
    current_cache_matches <- cache_base_matches &&
      identical(cached_boot$prediction_file_md5, PREDICTION_FILE_MD5) &&
      identical(cached_boot$rng_kind, RNG_KIND) &&
      identical(cached_boot$r_version, as.character(getRversion()))
    legacy_cache_matches <- cache_base_matches &&
      is.null(cached_boot$prediction_file_md5) &&
      identical(cached_boot$prediction_file_mtime, PREDICTION_FILE_MTIME)
    if (current_cache_matches || legacy_cache_matches) {
      boot <- cached_boot$result
      unlink(checkpoint_dir, recursive = TRUE, force = TRUE)
    } else {
      boot <- run_cell_bootstrap(
        cell, labels, BOOTSTRAP_REPLICATES,
        checkpoint_dir = checkpoint_dir,
        checkpoint_signature = checkpoint_signature,
        seed = cell_seed,
        checkpoint_interval = BOOTSTRAP_CHECKPOINT_INTERVAL
      )
      saveRDS_atomic(
        list(
          result = boot,
          specification_id = ANALYSIS_SPECIFICATION_ID,
          prediction_file_size = PREDICTION_FILE_SIZE,
          prediction_file_md5 = PREDICTION_FILE_MD5,
          replicates = BOOTSTRAP_REPLICATES,
          rng_kind = RNG_KIND,
          r_version = as.character(getRversion())
        ),
        cache_file
      )
      unlink(checkpoint_dir, recursive = TRUE, force = TRUE)
    }
    Bootstrap_Performance_CI[[cell_index]] <- boot$performance
    Bootstrap_Model_Comparison_CI[[cell_index]] <- boot$comparison
    Bootstrap_Fairness_Gap_CI[[cell_index]] <- boot$fairness_gap
  }
}
Bootstrap_Performance_CI <- dplyr::bind_rows(Bootstrap_Performance_CI)

Bootstrap_Model_Comparison_CI <- dplyr::bind_rows(Bootstrap_Model_Comparison_CI)

Bootstrap_Fairness_Gap_CI <- dplyr::bind_rows(Bootstrap_Fairness_Gap_CI)

# ---- 6.7 Save metric tables and bootstrap intervals ----
# Save the complete segment 6 handoff, then export summary tables for inspection
# or use outside R without rerunning the bootstrap.
saveRDS_atomic(
  list(
    performance_by_split = OOS_Performance_By_Split,
    performance_summary = OOS_Performance_Summary,
    fairness_performance_by_split = Fairness_Performance_By_Split,
    fairness_performance_summary = Fairness_Performance_Summary,
    fairness_gap_summary = Fairness_Gap_Summary,
    bootstrap_performance_ci = Bootstrap_Performance_CI,
    bootstrap_model_comparison_ci = Bootstrap_Model_Comparison_CI,
    bootstrap_fairness_gap_ci = Bootstrap_Fairness_Gap_CI,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "06_accuracy_fairness_outputs.rds")
)
write.csv(OOS_Performance_Summary, file.path(OUTPUT_DIR, "06_oos_performance.csv"), row.names = FALSE)

write.csv(Fairness_Performance_Summary, file.path(OUTPUT_DIR, "06_fairness_group_performance.csv"), row.names = FALSE)

write.csv(Fairness_Gap_Summary, file.path(OUTPUT_DIR, "06_fairness_metric_gaps.csv"), row.names = FALSE)

write.csv(Bootstrap_Performance_CI, file.path(OUTPUT_DIR, "06_bootstrap_performance_ci.csv"), row.names = FALSE)

write.csv(Bootstrap_Model_Comparison_CI, file.path(OUTPUT_DIR, "06_bootstrap_model_comparison_ci.csv"), row.names = FALSE)

write.csv(Bootstrap_Fairness_Gap_CI, file.path(OUTPUT_DIR, "06_bootstrap_fairness_gap_ci.csv"), row.names = FALSE)
message("OOS performance, subgroup metrics, fairness gaps, and bootstrap CIs saved.")
