# 5. Fit and score the out-of-sample validation designs. One saved fold map
# assigns each person to exactly one country-stratified CV fold. Outcomes are
# never part of the common predictor-sample restriction.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

MODEL_DATA_FILE <- file.path(INTERMEDIATE_DIR, "03_model_comparison_data.rds")

if (!file.exists(MODEL_DATA_FILE)) {
  stop("Run 03_Summaries_and_Model_Data.R first. Missing: ", MODEL_DATA_FILE)
}

OOS_DATA <- readRDS(MODEL_DATA_FILE)
OOS_SOURCE_DATA_MTIME <- as.numeric(file.info(MODEL_DATA_FILE)$mtime)
OOS_SOURCE_DATA_SIZE <- as.numeric(file.info(MODEL_DATA_FILE)$size)
OOS_PREDICTION_DIR <- file.path(INTERMEDIATE_DIR, "oos_predictions")
dir.create(OOS_PREDICTION_DIR, recursive = TRUE, showWarnings = FALSE)
OOS_MODEL_DIR <- file.path(MODEL_DIR, "out_of_sample")
OOS_COMPONENT_MODEL_DIR <- file.path(OOS_MODEL_DIR, "components")
OOS_AGE_REFERENCE_DIR <- file.path(OOS_MODEL_DIR, "age_reference")
dir.create(OOS_COMPONENT_MODEL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OOS_AGE_REFERENCE_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 5.1 Validation designs and model inputs ----
# Validation has three designs: person-level 10-fold CV, later-wave temporal
# testing, and leave-one-country-out testing. The saved task and component paths
# include the split identity so work can be resumed at the smallest completed unit.
OOS_MODEL_TYPES <- MODEL_TYPES
OOS_VALIDATIONS <- c("10FoldCV", "Temporal", "Country")
OOS_SPLINE_PROBS <- c(0.25, 0.50, 0.75)
OOS_HEALTH_MEASURES <- c("IC", "SHAREFIx37", "Multimorbidity_Count")
OOS_PREDICTOR_BY_MODEL <- list(
  Baseline = character(),
  IC = "IC_AgeResidual",
  Frailty = "Frailty_AgeResidual",
  Multimorbidity = "Multimorbidity_AgeResidual"
)
OOS_COMMON_PREDICTORS <- c(
  "AgeAtInterview", "IC", "SHAREFIx37", "Multimorbidity_Count",
  "country_factor", "gender_factor", "Education_Group",
  "WgtCalibrIndividual"
)
# Keep all lagged outcome columns in the prediction data. They are used only as
# labels or for emergency/planned subgroup summaries; they do not enter the model
# predictor formulas. The common predictor sample itself was created in segment 3.
OOS_FUTURE_OUTCOME_VARIABLES <- unique(c(
  unlist(lapply(PREDICTION_LAGS, function(lag) {
    c(
      paste0(OUTCOME_SPECS$Zero_Source, "_Fwd", lag),
      paste0(OUTCOME_SPECS$Positive_Source, "_Fwd", lag)
    )
  }), use.names = FALSE),
  unlist(lapply(PREDICTION_LAGS, function(lag) {
    paste0(c("Hosp1Planned", "HospMultPlanned"), "_Fwd", lag)
  }), use.names = FALSE)
))
OOS_OUTPUT_VARIABLES <- unique(c(
  "Prediction_Row_ID", OOS_COMMON_PREDICTORS, "mergeid", "wave", "country",
  "gender", "HealthInsuranceSup", "Hosp1Planned", "HospMultPlanned",
  OOS_FUTURE_OUTCOME_VARIABLES
))
OOS_OUTPUT_VARIABLES <- intersect(OOS_OUTPUT_VARIABLES, names(OOS_DATA))
OOS_MISSING_FIELDS <- setdiff(
  c("mergeid", "wave", "country", OOS_COMMON_PREDICTORS,
    OOS_FUTURE_OUTCOME_VARIABLES),
  names(OOS_DATA)
)
if (length(OOS_MISSING_FIELDS) > 0L) {
  stop("The common model data are missing OOS fields: ", paste(OOS_MISSING_FIELDS, collapse = ", "))
}
if (length(OOS_RUN_MODE) != 1L || !(OOS_RUN_MODE %in% c("auto", "reuse", "fit"))) {
  stop("OOS_RUN_MODE must be 'auto', 'reuse', or 'fit'.")
}

# ---- 5.2 Cache, preprocessing and prediction helpers ----
# Convert task labels to portable filenames, then identify each saved component
# by validation design, split, outcome, lag, predictor model and hurdle part.
safe_file_label <- function(x) gsub("[^A-Za-z0-9_-]+", "-", x)

oos_component_model_path <- function(spec, lag, model_type, component, task_id) {
  id_text <- paste(
    task_id$validation, task_id$split, spec$Outcome[[1]], paste0("Lag", lag),
    model_type, component, sep = "_"
  )
  file.path(OOS_COMPONENT_MODEL_DIR, paste0(safe_file_label(id_text), ".rds"))
}

# Compact row signature for cache matching. The original source-file signature
# is also stored, while this signature distinguishes the training split within it.
oos_row_signature <- function(data) {
  ids <- data$Prediction_Row_ID
  c(
    rows = nrow(data),
    individuals = dplyr::n_distinct(data$mergeid),
    row_id_min = min(ids),
    row_id_max = max(ids),
    row_id_sum = sum(ids)
  )
}

# Use spline knots derived from training rows only. In validation, neither the
# held-out outcomes nor held-out predictor distributions should determine a fit.
make_rcs_term <- function(variable, knots) {
  if (length(unique(knots)) < 3L) stop("Non-unique spline knots for ", variable)
  paste0(
    "splines::ns(", variable, ", knots = ",
    paste0("c(", format(knots[2], digits = 15, scientific = FALSE), ")"),
    ", Boundary.knots = c(",
    format(knots[1], digits = 15, scientific = FALSE), ", ",
    format(knots[3], digits = 15, scientific = FALSE), "))"
  )
}

# Scale positive analysis weights separately within each source wave, matching
# the non-OOS procedure and preventing large wave totals from dominating a fit.
scale_weights_by_wave <- function(data) {
  if (anyNA(data$WgtCalibrIndividual) || any(data$WgtCalibrIndividual <= 0)) {
    stop("OOS analysis weights must be observed and positive.")
  }
  data %>%
    dplyr::group_by(wave) %>%
    dplyr::mutate(
      WgtCalibrIndividual_Scaled = WgtCalibrIndividual / mean(WgtCalibrIndividual)
    ) %>%
    dplyr::ungroup()
}

# Derive the hurdle use label with the same source-field rules as segment 4.
derive_observed_use <- function(data, zero_var, positive_var, zero_is_indicator) {
  if (isTRUE(zero_is_indicator)) {
    indicator <- dplyr::case_when(
      is.na(data[[zero_var]]) ~ NA_real_,
      as.numeric(data[[zero_var]]) == 1 ~ 1,
      as.numeric(data[[zero_var]]) %in% c(0, 5) ~ 0,
      TRUE ~ NA_real_
    )
    count_use <- dplyr::if_else(
      is.na(data[[positive_var]]), NA_real_, as.numeric(data[[positive_var]] > 0)
    )
    dplyr::coalesce(indicator, count_use)
  } else {
    dplyr::if_else(
      is.na(data[[zero_var]]), NA_real_, as.numeric(data[[zero_var]] > 0)
    )
  }
}

# ---- 5.3 Training-only age adjustment ----
# Estimate age-reference curves on training data, then apply those curves to both
# training and test records. The resulting age residuals and their spline knots
# therefore cannot leak information from the held-out records into model fitting.
fit_age_curves <- function(train, age_knots, seed_key) {
  age_term <- make_rcs_term("AgeAtInterview", age_knots)
  repeated <- dplyr::n_distinct(train$mergeid) < nrow(train)
  terms <- if (repeated) c(age_term, "(1 | mergeid)") else age_term
  fit_one <- function(response) {
    form <- stats::reformulate(terms, response = response)
    model_path <- file.path(
      OOS_AGE_REFERENCE_DIR,
      paste0(safe_file_label(paste(seed_key, response, sep = "_")), ".rds")
    )
    cache_signature <- list(
      specification_id = ANALYSIS_SPECIFICATION_ID,
      source_data_mtime = OOS_SOURCE_DATA_MTIME,
      source_data_size = OOS_SOURCE_DATA_SIZE,
      training_rows = oos_row_signature(train),
      age_knots = age_knots,
      response = response,
      formula = paste(deparse(form), collapse = "")
    )
    cached <- if (OOS_RUN_MODE != "fit" && file.exists(model_path)) {
      tryCatch(readRDS(model_path), error = function(e) NULL)
    } else {
      NULL
    }
    if (!is.null(cached) && identical(cached$signature, cache_signature)) {
      return(cached$model)
    }

    set_project_seed(stable_seed("oos_age_reference", seed_key, response))
    if (repeated) {
      fit <- lme4::lmer(
        form, data = train, weights = WgtCalibrIndividual_Scaled,
        REML = FALSE, control = lme4::lmerControl(check.rankX = "silent.drop")
      )
    } else {
      fit <- stats::lm(form, data = train, weights = WgtCalibrIndividual_Scaled)
    }
    saveRDS_atomic(list(model = fit, signature = cache_signature), model_path)
    fit
  }
  stats::setNames(lapply(OOS_HEALTH_MEASURES, fit_one), OOS_HEALTH_MEASURES)
}

# Return population-level predictions for mixed models, as in segment 4.
predict_age_curve <- function(model, newdata) {
  if (inherits(model, "merMod")) {
    as.numeric(stats::predict(model, newdata = newdata, re.form = NA, allow.new.levels = TRUE))
  } else {
    as.numeric(stats::predict(model, newdata = newdata))
  }
}

# Express each measure relative to its expected value at age, using training-fit
# reference curves for both sides of the validation split.
add_age_residuals <- function(data, age_models) {
  data$IC_AgeExpected <- predict_age_curve(age_models$IC, data)
  data$Frailty_AgeExpected <- predict_age_curve(age_models$SHAREFIx37, data)
  data$Multimorbidity_AgeExpected <- predict_age_curve(age_models$Multimorbidity_Count, data)
  data %>%
    dplyr::mutate(
      IC_AgeResidual = IC - IC_AgeExpected,
      Frailty_AgeResidual = SHAREFIx37 - Frailty_AgeExpected,
      Multimorbidity_AgeResidual = Multimorbidity_Count - Multimorbidity_AgeExpected
    )
}

# Estimate the full age-residualization recipe from one training split: weights,
# age knots, age-reference models, residuals, and the residual spline knots.
prepare_oos_age_reference <- function(train_data, task_id) {
  train <- scale_weights_by_wave(train_data)
  age_knots <- as.numeric(stats::quantile(
    train$AgeAtInterview, probs = OOS_SPLINE_PROBS, na.rm = TRUE, names = FALSE
  ))
  if (length(unique(age_knots)) < 3L) stop("Non-unique age knots for ", task_id)
  age_models <- fit_age_curves(train, age_knots, task_id)
  train_res <- add_age_residuals(train, age_models)
  residual_knots <- list(
    IC_AgeResidual = as.numeric(stats::quantile(train_res$IC_AgeResidual, OOS_SPLINE_PROBS, na.rm = TRUE, names = FALSE)),
    Frailty_AgeResidual = as.numeric(stats::quantile(train_res$Frailty_AgeResidual, OOS_SPLINE_PROBS, na.rm = TRUE, names = FALSE)),
    Multimorbidity_AgeResidual = as.numeric(stats::quantile(train_res$Multimorbidity_AgeResidual, OOS_SPLINE_PROBS, na.rm = TRUE, names = FALSE))
  )
  if (any(vapply(residual_knots, function(x) length(unique(x)) < 3L, logical(1)))) {
    stop("Non-unique health-residual knots for ", task_id)
  }
  list(
    age_knots = age_knots,
    age_models = age_models,
    residual_knots = residual_knots
  )
}

# Keep a small in-session cache as well as disk caches. This matters because
# several outcomes/lags share an identical training split within a design.
OOS_AGE_REFERENCE_CACHE <- new.env(parent = emptyenv())
get_oos_age_reference <- function(train_data, spec, lag, task_id) {
  temporal_group <- if (spec$Outcome[[1]] %in% c("Hospital", "Prescription")) {
    "hospital_prescription"
  } else {
    "other_outcome"
  }
  cache_lag <- if (task_id$validation == "Temporal") paste(lag, temporal_group, sep = "_") else "shared"
  cache_key <- paste(task_id$validation, task_id$split, cache_lag, sep = "::")
  if (exists(cache_key, envir = OOS_AGE_REFERENCE_CACHE, inherits = FALSE)) {
    return(get(cache_key, envir = OOS_AGE_REFERENCE_CACHE, inherits = FALSE))
  }
  cache_signature <- list(
    specification_id = ANALYSIS_SPECIFICATION_ID,
    source_data_mtime = OOS_SOURCE_DATA_MTIME,
    source_data_size = OOS_SOURCE_DATA_SIZE,
    validation = task_id$validation,
    split = task_id$split,
    cache_lag = cache_lag,
    training_rows = oos_row_signature(train_data)
  )
  cache_file <- file.path(
    OOS_AGE_REFERENCE_DIR,
    paste0(
      safe_file_label(paste(task_id$validation, task_id$split, cache_lag, sep = "_")),
      ".rds"
    )
  )
  cached <- if (OOS_RUN_MODE != "fit" && file.exists(cache_file)) {
    tryCatch(readRDS(cache_file), error = function(e) NULL)
  } else {
    NULL
  }
  if (!is.null(cached) && identical(cached$signature, cache_signature)) {
    reference <- cached$reference
    message("Reusing age-reference models for ", task_id$validation, " / ", task_id$split)
  } else {
    reference <- prepare_oos_age_reference(
      train_data, paste(task_id$validation, task_id$split, cache_lag, sep = " / ")
    )
    saveRDS_atomic(
      list(reference = reference, signature = cache_signature),
      cache_file
    )
  }
  assign(cache_key, reference, envir = OOS_AGE_REFERENCE_CACHE)
  reference
}

# ---- 5.4 Fit and predict hurdle components ----
# Select only rows with an observed label for this hurdle component. A missing
# use indicator can still be recovered from a positive count, but a positive-count
# model requires an observed count strictly greater than zero.
prepare_oos_component <- function(age_reference, spec, lag, component) {
  zero_var <- paste0(spec$Zero_Source[[1]], "_Fwd", lag)
  positive_var <- paste0(spec$Positive_Source[[1]], "_Fwd", lag)
  train_data <- age_reference$train
  if (component == "Zero") {
    train <- train_data %>%
      dplyr::mutate(Use = derive_observed_use(
        train_data, zero_var, positive_var, spec$Zero_Is_Indicator[[1]]
      )) %>%
      dplyr::filter(!is.na(Use))
    response <- "Use"
  } else {
    train <- train_data %>%
      dplyr::filter(!is.na(.data[[positive_var]]), .data[[positive_var]] > 0) %>%
      dplyr::mutate(Positive_Count = as.numeric(.data[[positive_var]]))
    response <- "Positive_Count"
  }
  if (nrow(train) == 0L) stop("No observed training outcomes for ", spec$Outcome[[1]], " / ", component)
  train <- scale_weights_by_wave(train)
  family <- if (component == "Zero") {
    stats::binomial(link = "logit")
  } else {
    glmmTMB::truncated_poisson(link = "log")
  }
  list(
    train = train, test = age_reference$test, response = response, family = family,
    age_knots = age_reference$age_knots,
    residual_knots = age_reference$residual_knots,
    training_signature = oos_row_signature(train)
  )
}

# Construct the same model hierarchy as segment 4. Drop terms that are constant
# in training data or have levels absent from training; this avoids undefined
# coefficients when a held-out fold contains a rare category. Country is omitted
# from the country-held-out model because the held-out level cannot be estimated.
build_oos_terms <- function(model_type, train, test, age_knots, residual_knots, include_country) {
  terms <- c(make_rcs_term("AgeAtInterview", age_knots), "gender_factor", "Education_Group")
  predictor <- OOS_PREDICTOR_BY_MODEL[[model_type]]
  if (length(predictor)) terms <- c(terms, make_rcs_term(predictor, residual_knots[[predictor]]))
  if (include_country && all(unique(as.character(test$country_factor)) %in% unique(as.character(train$country_factor)))) {
    terms <- c(terms, "country_factor")
  }
  factor_terms <- intersect(c("gender_factor", "Education_Group", "country_factor"), terms)
  unseen_factor <- factor_terms[vapply(factor_terms, function(variable) {
    any(!unique(as.character(test[[variable]])) %in% unique(as.character(train[[variable]])))
  }, logical(1))]
  terms <- setdiff(terms, unseen_factor)
  data_terms <- intersect(terms, names(train))
  constant_terms <- data_terms[vapply(train[data_terms], function(x) dplyr::n_distinct(x, na.rm = TRUE) <= 1L, logical(1))]
  setdiff(terms, constant_terms)
}

# Fit/reuse one held-out model component and save its full fitted object. Keeping
# the zero and positive parts separately means an interruption after either fit
# does not require repeating the completed component on restart.
fit_component_and_predict <- function(prepared, model_type, component, spec, lag, task_id) {
  if (component == "Zero" && dplyr::n_distinct(prepared$train$Use) < 2L) {
    stop("No outcome variation for ", task_id, " / zero component")
  }
  include_country <- !identical(task_id$validation, "Country")
  terms <- build_oos_terms(
    model_type, prepared$train, prepared$test, prepared$age_knots,
    prepared$residual_knots, include_country
  )
  formula <- stats::reformulate(c(terms, "(1 | mergeid)"), response = prepared$response)
  model_path <- oos_component_model_path(spec, lag, model_type, component, task_id)
  cache_signature <- list(
    specification_id = ANALYSIS_SPECIFICATION_ID,
    source_data_mtime = OOS_SOURCE_DATA_MTIME,
    source_data_size = OOS_SOURCE_DATA_SIZE,
    validation = task_id$validation,
    split = task_id$split,
    outcome = spec$Outcome[[1]],
    lag = lag,
    model_type = model_type,
    component = component,
    formula = paste(deparse(formula), collapse = ""),
    training_rows = prepared$training_signature
  )
  cached <- if (OOS_RUN_MODE != "fit" && file.exists(model_path)) {
    tryCatch(readRDS(model_path), error = function(e) NULL)
  } else {
    NULL
  }
  if (!is.null(cached) && identical(cached$signature, cache_signature)) {
    return(list(model = cached$model, status = "Reused", path = model_path))
  }

  set_project_seed(stable_seed(
    "oos_component", task_id$validation, task_id$split,
    spec$Outcome[[1]], lag, model_type, component
  ))
  fit <- glmmTMB::glmmTMB(
    formula = formula,
    family = prepared$family,
    data = prepared$train,
    weights = WgtCalibrIndividual_Scaled,
    REML = FALSE,
    control = glmmTMB::glmmTMBControl(
      profile = TRUE, parallel = N_THREADS, rank_check = "adjust"
    )
  )
  saveRDS_atomic(
    list(model = fit, formula = formula, signature = cache_signature),
    model_path
  )
  list(model = fit, status = "Fitted", path = model_path)
}

# Combine the estimated probability of any use with the truncated-Poisson mean
# conditional on a positive count. This yields expected total count as the
# product of the two components; the truncation correction handles counts > 0.
predict_hurdle <- function(zero_model, positive_model, zero_data, positive_data) {
  p_use <- as.numeric(stats::predict(
    zero_model, newdata = zero_data, type = "response", re.form = NA,
    allow.new.levels = TRUE
  ))
  eta <- as.numeric(stats::predict(
    positive_model, newdata = positive_data, type = "link", re.form = NA,
    allow.new.levels = TRUE
  ))
  lambda <- exp(pmin(eta, 700))
  denominator <- -expm1(-lambda)
  positive_mean <- lambda / denominator
  positive_mean[lambda < 1e-8] <- 1
  tibble::tibble(
    Pred_Use = p_use,
    Pred_Positive_Lambda = lambda,
    Pred_Positive_Count = positive_mean,
    Pred_Total_Count = p_use * positive_mean
  )
}

# Hospital emergency/planned status is retained for subgroup reporting only; it
# is not included in either model's predictor terms.
make_emergency_status <- function(data, outcome, lag, observed_use) {
  if (outcome != "Hospital") return(rep(NA_character_, nrow(data)))
  single <- data[[paste0("Hosp1Planned_Fwd", lag)]]
  multiple <- data[[paste0("HospMultPlanned_Fwd", lag)]]
  has_emergency <- (single == 2) | multiple %in% c(2, 3)
  has_planned_status <- single %in% c(1, 2) | multiple %in% c(1, 2, 3)
  dplyr::case_when(
    observed_use == 0 ~ "No hospitalisation",
    observed_use == 1 & has_emergency %in% TRUE ~ "Emergency",
    observed_use == 1 & has_planned_status %in% TRUE ~ "Planned/non-emergency",
    TRUE ~ NA_character_
  )
}

# Execute one validation × outcome × lag × split task. First reuse a complete
# prediction task; otherwise reuse or fit its individual components and save the
# resulting predictions/status. Failed components are recorded so other model
# types can still finish and a later run can retry the missing work.
run_oos_task <- function(train_data, test_data, spec, lag, task_id) {
  id_text <- paste(
    task_id$validation, spec$Outcome[[1]], paste0("Lag", lag),
    task_id$split, sep = "_"
  )
  cache_file <- file.path(OOS_PREDICTION_DIR, paste0(safe_file_label(id_text), ".rds"))
  if (OOS_RUN_MODE != "fit" && file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    component_files <- unlist(lapply(OOS_MODEL_TYPES, function(model_type) {
      vapply(c("Zero", "Positive"), function(component) {
        oos_component_model_path(spec, lag, model_type, component, task_id)
      }, character(1))
    }), use.names = FALSE)
    if (!is.null(cached) &&
        identical(cached$specification_id, ANALYSIS_SPECIFICATION_ID) &&
        identical(cached$source_data_mtime, OOS_SOURCE_DATA_MTIME) &&
        identical(cached$source_data_size, OOS_SOURCE_DATA_SIZE) &&
        all(file.exists(component_files))) {
      return(cached)
    }
  }
  if (OOS_RUN_MODE == "reuse") {
    stop("No matching saved OOS task predictions are available for ", id_text,
         ". Use 'auto' to fit missing tasks or 'fit' to force refitting.")
  }

  zero_var <- paste0(spec$Zero_Source[[1]], "_Fwd", lag)
  positive_var <- paste0(spec$Positive_Source[[1]], "_Fwd", lag)
  component_data <- list()
  status_rows <- list()
  age_reference <- tryCatch({
    reference <- get_oos_age_reference(train_data, spec, lag, task_id)
    reference$train <- add_age_residuals(train_data, reference$age_models)
    reference$test <- add_age_residuals(test_data, reference$age_models)
    reference
  }, error = function(e) e)
  for (component in c("Zero", "Positive")) {
    component_data[[component]] <- if (inherits(age_reference, "error")) {
      age_reference
    } else {
      tryCatch(
        prepare_oos_component(age_reference, spec, lag, component),
        error = function(e) e
      )
    }
    if (inherits(component_data[[component]], "error")) {
      status_rows[[component]] <- tibble::tibble(
        Validation = task_id$validation, Split = task_id$split,
        Outcome = spec$Outcome[[1]], Lag = lag, Model = NA_character_,
        Component = component, Status = "Preparation failed",
        Error = conditionMessage(component_data[[component]])
      )
    }
  }

  predictions <- list()
  prediction_status <- list()
  if (all(!vapply(component_data, inherits, logical(1), "error"))) {
    for (model_type in OOS_MODEL_TYPES) {
      fitted <- lapply(c("Zero", "Positive"), function(component) {
        tryCatch(
          fit_component_and_predict(
            component_data[[component]], model_type, component, spec, lag, task_id
          ),
          error = function(e) e
        )
      })
      names(fitted) <- c("Zero", "Positive")
      fit_errors <- vapply(fitted, inherits, logical(1), "error")
      for (component in names(fitted)) {
        prediction_status[[length(prediction_status) + 1L]] <- tibble::tibble(
          Validation = task_id$validation, Split = task_id$split,
          Outcome = spec$Outcome[[1]], Lag = lag, Model = model_type,
          Component = component,
          Status = if (fit_errors[[component]]) "Fit failed" else fitted[[component]]$status,
          Error = if (fit_errors[[component]]) conditionMessage(fitted[[component]]) else NA_character_,
          File = if (fit_errors[[component]]) NA_character_ else fitted[[component]]$path
        )
      }
      if (any(fit_errors)) next

      pred <- predict_hurdle(
        fitted$Zero$model, fitted$Positive$model,
        component_data$Zero$test, component_data$Positive$test
      )
      observed_use <- derive_observed_use(
        test_data, zero_var, positive_var, spec$Zero_Is_Indicator[[1]]
      )
      output <- test_data %>%
        dplyr::transmute(
          Prediction_Row_ID, mergeid, wave, Target_Wave = wave + lag,
          country, country_factor, gender_factor, Education_Group,
          HealthInsuranceSup, AgeAtInterview, IC, SHAREFIx37,
          Multimorbidity_Count,
          WgtCalibrIndividual,
          Observed_Use = observed_use,
          Observed_Count = as.numeric(.data[[positive_var]]),
          Hospital_Emergency_Status = make_emergency_status(
            test_data, spec$Outcome[[1]], lag, observed_use
          ),
          IC_AgeResidual_Zero = component_data$Zero$test$IC_AgeResidual,
          Frailty_AgeResidual_Zero = component_data$Zero$test$Frailty_AgeResidual,
          Multimorbidity_AgeResidual_Zero = component_data$Zero$test$Multimorbidity_AgeResidual
        ) %>%
        dplyr::bind_cols(pred) %>%
        dplyr::mutate(
          Validation = task_id$validation,
          Split = task_id$split,
          Heldout_Country = task_id$heldout_country,
          Fold = task_id$fold,
          Outcome = spec$Outcome[[1]],
          Lag = lag,
          Model = model_type,
          N_Train = nrow(train_data),
          N_Train_Individuals = dplyr::n_distinct(train_data$mergeid),
          N_Test = nrow(test_data),
          N_Test_Individuals = dplyr::n_distinct(test_data$mergeid)
        )
      predictions[[model_type]] <- output
    }
  }

  result <- list(
    predictions = dplyr::bind_rows(predictions),
    status = dplyr::bind_rows(status_rows, prediction_status),
    specification_id = ANALYSIS_SPECIFICATION_ID,
    source_data_mtime = OOS_SOURCE_DATA_MTIME,
    source_data_size = OOS_SOURCE_DATA_SIZE
  )
  saveRDS_atomic(result, cache_file)
  result
}

# ---- 5.5 Build person-level folds and validation splits ----
# Assign one fold per individual, stratified by the individual's first observed
# country. Every observation for that person then follows the same fold, avoiding
# the respondent leakage that would occur if repeated rows were split separately.
make_person_fold_map <- function(data, n_folds, seed) {
  people <- data %>%
    dplyr::filter(!is.na(country_factor)) %>%
    dplyr::arrange(mergeid, wave) %>%
    dplyr::group_by(mergeid) %>%
    dplyr::summarise(country_factor = dplyr::first(country_factor), .groups = "drop")
  set_project_seed(seed)
  people %>%
    dplyr::group_by(country_factor) %>%
    dplyr::mutate(Fold = sample(rep(seq_len(n_folds), length.out = dplyr::n()))) %>%
    dplyr::ungroup() %>%
    dplyr::select(mergeid, Fold)
}

# Build train/test rows for the selected design. CV uses the persisted person map;
# temporal splits train on earlier target waves and test on waves 8–9; country
# splits hold out one country and remove those same people from every training row.
build_validation_splits <- function(data, validation, spec, lag, fold_map) {
  zero_var <- paste0(spec$Zero_Source[[1]], "_Fwd", lag)
  positive_var <- paste0(spec$Positive_Source[[1]], "_Fwd", lag)
  d <- data %>%
    dplyr::filter(wave != 7) %>%
    dplyr::left_join(fold_map, by = "mergeid")
  if (validation == "10FoldCV") {
    return(lapply(seq_len(N_CV_FOLDS), function(fold_value) {
      list(
        train = d %>% dplyr::filter(Fold != fold_value),
        test = d %>% dplyr::filter(Fold == fold_value),
        split = paste0("Fold", sprintf("%02d", fold_value)),
        fold = fold_value, heldout_country = NA_character_
      )
    }))
  }

  if (validation == "Temporal") {
    # Doctor/nurse and home-support outcomes were introduced in later SHARE waves.
    # For those outcomes, choose the earliest available target waves before 8 for
    # training; hospital/prescription use the planned target-wave range 2–7.
    d <- d %>% dplyr::mutate(Target_Wave = wave + lag) %>%
      dplyr::filter(Target_Wave %in% 2:9)
    available <- sort(unique(d$Target_Wave))
    test_waves <- intersect(c(8, 9), available)
    if (spec$Outcome[[1]] %in% c("Hospital", "Prescription")) {
      train_waves <- intersect(2:7, available)
    } else {
      early <- available[available < 8]
      train_waves <- if (length(early)) intersect(seq(min(early), min(7, max(early))), available) else integer()
    }
    train <- d %>% dplyr::filter(Target_Wave %in% train_waves)
    test <- d %>% dplyr::filter(Target_Wave %in% test_waves)
    common_countries <- intersect(
      unique(as.character(train$country_factor)),
      unique(as.character(test$country_factor))
    )
    train <- train %>% dplyr::filter(as.character(country_factor) %in% common_countries)
    test <- test %>% dplyr::filter(as.character(country_factor) %in% common_countries)
    return(list(list(
      train = train, test = test, split = "Waves8-9",
      fold = NA_integer_, heldout_country = NA_character_
    )))
  }

  if (validation == "Country") {
    # A respondent can appear in more than one country only in unusual records;
    # explicitly remove all held-out-person rows from training to prevent leakage.
    return(lapply(sort(unique(as.character(d$country_factor))), function(country_value) {
      test_data <- d %>%
        dplyr::filter(as.character(country_factor) == country_value)
      heldout_ids <- unique(test_data$mergeid)
      train_data <- d %>%
        dplyr::filter(
          as.character(country_factor) != country_value,
          !(mergeid %in% heldout_ids)
        )
      list(
        train = train_data,
        test = test_data,
        split = paste0("Country_", safe_file_label(country_value)),
        fold = NA_integer_, heldout_country = country_value
      )
    }))
  }
  stop("Unknown validation design: ", validation)
}

# ---- 5.6 Run tasks and save consolidated predictions ----
# Stable row identifiers let caches and prediction outputs refer to the same
# eligible predictor rows even after filters are applied to individual splits.
OOS_DATA <- OOS_DATA %>%
  dplyr::select(dplyr::any_of(OOS_OUTPUT_VARIABLES)) %>%
  dplyr::arrange(mergeid, wave) %>%
  dplyr::mutate(Prediction_Row_ID = dplyr::row_number())
# Reuse a fold map only if it covers the current people exactly once and the
# specification matches. If the eligible person set changes, rebuild and save it.
Fold_Map_File <- file.path(INTERMEDIATE_DIR, "05_individual_cv_fold_map.rds")
Fold_Map <- if (file.exists(Fold_Map_File)) {
  saved_map <- tryCatch(readRDS(Fold_Map_File), error = function(e) NULL)
  if (!is.null(saved_map) && identical(saved_map$specification_id, ANALYSIS_SPECIFICATION_ID)) {
    saved_map$fold_map
  } else {
    NULL
  }
} else {
  NULL
}
current_people <- sort(unique(as.character(OOS_DATA$mergeid)))
valid_fold_map <- !is.null(Fold_Map) &&
  !anyDuplicated(Fold_Map$mergeid) &&
  !anyNA(Fold_Map$Fold) &&
  all(Fold_Map$Fold %in% seq_len(N_CV_FOLDS)) &&
  setequal(current_people, as.character(Fold_Map$mergeid))
if (!valid_fold_map) {
  Fold_Map <- NULL
}
if (is.null(Fold_Map)) {
  Fold_Map <- make_person_fold_map(OOS_DATA, N_CV_FOLDS, RANDOM_SEED)
  saveRDS_atomic(
    list(fold_map = Fold_Map, specification_id = ANALYSIS_SPECIFICATION_ID),
    Fold_Map_File
  )
}

# Run all requested tasks. Each task is saved inside `run_oos_task()` before the
# next split begins, so stopping this outer loop still leaves completed work safe.
OOS_Prediction_Lists <- list()
OOS_Status_Lists <- list()
task_index <- 0L
for (validation in OOS_VALIDATIONS) {
  message("Starting validation design: ", validation)
  for (outcome_index in seq_len(nrow(OUTCOME_SPECS))) {
    spec <- OUTCOME_SPECS[outcome_index, , drop = FALSE]
    for (lag_value in PREDICTION_LAGS) {
      splits <- build_validation_splits(OOS_DATA, validation, spec, lag_value, Fold_Map)
      for (split_data in splits) {
        if (nrow(split_data$train) == 0L || nrow(split_data$test) == 0L) next
        task_index <- task_index + 1L
        task_id <- list(
          validation = validation,
          split = split_data$split,
          fold = split_data$fold,
          heldout_country = split_data$heldout_country
        )
        result <- run_oos_task(
          split_data$train, split_data$test, spec, lag_value, task_id
        )

        OOS_Prediction_Lists[[task_index]] <- result$predictions
        OOS_Status_Lists[[task_index]] <- result$status
        message(
          "  ", spec$Outcome[[1]], " lag ", lag_value, " / ",
          split_data$split, " — ", nrow(result$predictions), " prediction rows"
        )
      }
    }
  }
}

# Assemble the task caches into convenient consolidated outputs. The individual
# task/component files remain the restart checkpoints; these combined files are
# the handoffs to segment 6 and the human-readable prediction export.
All_OOS_Predictions <- dplyr::bind_rows(OOS_Prediction_Lists)

OOS_Model_Status <- dplyr::bind_rows(OOS_Status_Lists)
saveRDS_atomic(
  list(
    predictions = All_OOS_Predictions,
    model_status = OOS_Model_Status,
    fold_map = Fold_Map,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "05_oos_predictions_and_status.rds")
)

saveRDS_atomic(
  All_OOS_Predictions,
  file.path(INTERMEDIATE_DIR, "05_all_oos_predictions.rds"),
  skip_if_unchanged = TRUE
)

saveRDS_atomic(Fold_Map, file.path(INTERMEDIATE_DIR, "05_individual_cv_fold_map_only.rds"))

write.csv(OOS_Model_Status, file.path(OUTPUT_DIR, "05_oos_model_status.csv"), row.names = FALSE)
prediction_csv_connection <- gzfile(
  file.path(INTERMEDIATE_DIR, "05_oos_predictions.csv.gz"),
  open = "wt"
)
utils::write.csv(All_OOS_Predictions, prediction_csv_connection, row.names = FALSE)
close(prediction_csv_connection)
message(
  "Saved ", nrow(All_OOS_Predictions), " OOS prediction rows; folds are assigned per person."
)
