# 4. Fit weighted non-predictive hurdle models. All competing models share the
# common predictor/weight dataset created in segment 3. Outcome completeness is
# handled separately for the extensive and intensive components.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

MODEL_DATA_FILE <- file.path(INTERMEDIATE_DIR, "03_model_comparison_data.rds")

if (!file.exists(MODEL_DATA_FILE)) {
  stop("Run 03_Summaries_and_Model_Data.R first. Missing: ", MODEL_DATA_FILE)
}

Model_Comparison_Data <- readRDS(MODEL_DATA_FILE)
MODEL_DATA_MTIME <- as.numeric(file.info(MODEL_DATA_FILE)$mtime)
MODEL_DATA_SIZE <- as.numeric(file.info(MODEL_DATA_FILE)$size)
NON_OOS_MODEL_DIR <- file.path(MODEL_DIR, "non_oos")
dir.create(NON_OOS_MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 4.1 Model settings and shared helpers ----
# Use the same three spline quantiles and health-measure definitions for every
# outcome. The baseline model has no health score; each comparison model adds
# one age-adjusted health measure while retaining the same demographic terms.
SPLINE_PROBS <- c(0.25, 0.50, 0.75)
PREDICTOR_BY_MODEL <- list(
  Baseline = character(),
  IC = "IC_AgeResidual",
  Frailty = "Frailty_AgeResidual",
  Multimorbidity = "Multimorbidity_AgeResidual"
)
HEALTH_MEASURES <- c("IC", "SHAREFIx37", "Multimorbidity_Count")

# Build a natural-spline term from fixed boundary and internal knots. The knots
# are estimated once from the common sample and passed into all model formulas.
make_rcs_term <- function(variable, knots) {
  if (length(unique(knots)) < 3L) stop("Non-unique spline knots for ", variable)
  internal <- paste(format(knots[2], digits = 15, scientific = FALSE), collapse = "")
  lower <- format(knots[1], digits = 15, scientific = FALSE)
  upper <- format(knots[3], digits = 15, scientific = FALSE)
  paste0(
    "splines::ns(", variable,
    ", knots = c(", internal,
    "), Boundary.knots = c(", lower, ", ", upper, "))"
  )
}

# SHARE calibration weights can have very different totals across waves. Scaling
# each wave to mean one keeps wave contributions on a comparable scale without
# changing an individual's relative weight within that wave.
scale_weights_within_wave <- function(data) {
  if (anyNA(data$WgtCalibrIndividual) || any(data$WgtCalibrIndividual <= 0)) {
    stop("Model weights must be non-missing and positive before scaling.")
  }
  data %>%
    dplyr::group_by(wave) %>%
    dplyr::mutate(
      WgtCalibrIndividual_Scaled = WgtCalibrIndividual / mean(WgtCalibrIndividual)
    ) %>%
    dplyr::ungroup()
}

# Create the hurdle's any-use outcome from the outcome-specific source fields.
# For explicit yes/no indicators, a positive count can establish use if the
# indicator is missing; an absent count does not turn a missing indicator into 0.
derive_observed_use <- function(data, zero_var, positive_var, zero_is_indicator) {
  if (isTRUE(zero_is_indicator)) {
    indicator <- dplyr::case_when(
      is.na(data[[zero_var]]) ~ NA_real_,
      as.numeric(data[[zero_var]]) == 1 ~ 1,
      as.numeric(data[[zero_var]]) %in% c(0, 5) ~ 0,
      TRUE ~ NA_real_
    )
    count_use <- dplyr::if_else(
      is.na(data[[positive_var]]),
      NA_real_,
      as.numeric(data[[positive_var]] > 0)
    )
    dplyr::coalesce(indicator, count_use)
  } else {
    dplyr::if_else(
      is.na(data[[zero_var]]),
      NA_real_,
      as.numeric(data[[zero_var]] > 0)
    )
  }
}

# ---- 4.2 Age-reference curves and residualized measures ----
# Fit age-only reference curves for IC, frailty and multimorbidity. The health
# scores are then represented as residuals from their expected values at age;
# when respondents contribute multiple waves, a respondent random intercept
# accounts for repeated measurements in this reference fit.
fit_age_models <- function(data, age_knots) {
  age_term <- make_rcs_term("AgeAtInterview", age_knots)
  repeated <- dplyr::n_distinct(data$mergeid) < nrow(data)
  formula_terms <- if (repeated) c(age_term, "(1 | mergeid)") else age_term

  fit_one <- function(response) {
    formula <- stats::reformulate(formula_terms, response = response)
    model_path <- file.path(NON_OOS_MODEL_DIR, paste0("age_reference_", response, ".rds"))
    cache_signature <- list(
      specification_id = ANALYSIS_SPECIFICATION_ID,
      source_data_mtime = MODEL_DATA_MTIME,
      source_data_size = MODEL_DATA_SIZE,
      response = response,
      formula = paste(deparse(formula), collapse = ""),
      rows = nrow(data),
      individuals = dplyr::n_distinct(data$mergeid)
    )
    # Reuse an age-reference fit only when its input signature and formula match.
    cached <- if (file.exists(model_path)) {
      tryCatch(readRDS(model_path), error = function(e) NULL)
    } else {
      NULL
    }
    if (!is.null(cached) && identical(cached$signature, cache_signature)) {
      return(cached$model)
    }

    set_project_seed(stable_seed("non_oos_age_reference", response))
    if (repeated) {
      fit <- lme4::lmer(
        formula,
        data = data,
        weights = WgtCalibrIndividual_Scaled,
        REML = FALSE
      )
    } else {
      fit <- stats::lm(
        formula,
        data = data,
        weights = WgtCalibrIndividual_Scaled
      )
    }
    saveRDS_atomic(
      list(model = fit, signature = cache_signature),
      model_path
    )
    fit
  }

  stats::setNames(lapply(HEALTH_MEASURES, fit_one), HEALTH_MEASURES)
}

# Predict the population-level age curve, excluding respondent-specific random
# intercepts so residualized health scores are not person-specific predictions.
predict_age_population_mean <- function(model, newdata) {
  if (inherits(model, "merMod")) {
    return(as.numeric(stats::predict(
      model,
      newdata = newdata,
      re.form = NA,
      allow.new.levels = TRUE
    )))
  }
  as.numeric(stats::predict(model, newdata = newdata))
}

# Add expected health values and observed-minus-expected residuals to a data set.
apply_age_residuals <- function(data, age_models) {
  data$IC_AgeExpected <- predict_age_population_mean(age_models$IC, data)
  data$Frailty_AgeExpected <- predict_age_population_mean(age_models$SHAREFIx37, data)
  data$Multimorbidity_AgeExpected <- predict_age_population_mean(
    age_models$Multimorbidity_Count,
    data
  )
  data %>%
    dplyr::mutate(
      IC_AgeResidual = IC - IC_AgeExpected,
      Frailty_AgeResidual = SHAREFIx37 - Frailty_AgeExpected,
      Multimorbidity_AgeResidual = Multimorbidity_Count - Multimorbidity_AgeExpected
    )
}

# ---- 4.3 Prepare hurdle components and model terms ----
# Prepare the data separately for the extensive (any use) and intensive
# (positive count) parts of the hurdle. This preserves outcome information when
# the other component's source is missing and reports unusable components cleanly.
prepare_non_oos_component <- function(data, spec, lag, component) {
  zero_var <- paste0(spec$Zero_Source[[1]], "_Fwd", lag)
  positive_var <- paste0(spec$Positive_Source[[1]], "_Fwd", lag)
  
  if (component == "Zero") {
    data$Use <- derive_observed_use(
      data,
      zero_var,
      positive_var,
      spec$Zero_Is_Indicator[[1]]
    )
    component_data <- data %>% dplyr::filter(!is.na(Use))
    response <- "Use"
    family <- stats::binomial(link = "logit")
  } else {
    component_data <- data %>%
      dplyr::filter(!is.na(.data[[positive_var]]), .data[[positive_var]] > 0) %>%
      dplyr::mutate(Positive_Count = as.numeric(.data[[positive_var]]))
    response <- "Positive_Count"
    family <- glmmTMB::truncated_poisson(link = "log")
  }
  
  if (nrow(component_data) == 0L) {
    return(list(data = component_data, response = response, family = family, error = "No usable outcomes"))
  }
  if (component == "Zero" && dplyr::n_distinct(component_data$Use) < 2L) {
    return(list(data = component_data, response = response, family = family, error = "No outcome variation"))
  }
  
  component_data <- scale_weights_within_wave(component_data) %>% droplevels()
  
  list(
    data = component_data,
    response = response,
    family = family,
    age_knots = AGE_REFERENCE_KNOTS,
    residual_knots = HEALTH_RESIDUAL_KNOTS,
    error = NULL
  )
}

# Every specification adjusts for age, country, gender and education. Health
# models add one spline of the age-residualized measure; baseline adds none.
make_model_terms <- function(model_type, age_knots, residual_knots) {
  terms <- c(
    make_rcs_term("AgeAtInterview", age_knots),
    "country_factor", "gender_factor", "Education_Group"
  )
  predictor <- PREDICTOR_BY_MODEL[[model_type]]
  if (length(predictor) > 0L) {
    terms <- c(terms, make_rcs_term(predictor, residual_knots[[predictor]]))
  }
  terms
}

# ---- 4.4 Fit, cache and summarize all non-OOS models ----
# Fit or reuse one model component. Component-specific model files allow a long
# run to resume after any completed fit. The cache signature records the source
# sample and formula so stale results are not accepted silently.
fit_one_non_oos_model <- function(prepared, model_type, model_name, component) {
  data <- prepared$data
  if (!is.null(prepared$error)) {
    return(list(status = "Skipped", error = prepared$error, model = NULL))
  }
  
  terms <- make_model_terms(model_type, prepared$age_knots, prepared$residual_knots)
  simple_terms <- intersect(terms, names(data))
  no_variation <- simple_terms[vapply(
    data[simple_terms],
    function(x) dplyr::n_distinct(x, na.rm = TRUE) <= 1L,
    logical(1)
  )]
  terms <- setdiff(terms, no_variation)
  formula <- stats::reformulate(c(terms, "(1 | mergeid)"), response = prepared$response)
  formula_signature <- paste(deparse(formula), collapse = "")
  
  model_path <- file.path(NON_OOS_MODEL_DIR, paste0(model_name, "_", component, ".rds"))
  data_signature <- paste(
    nrow(data), dplyr::n_distinct(data$mergeid),
    min(data$Prediction_Row_ID), max(data$Prediction_Row_ID), sep = "::"
  )
  
  if (file.exists(model_path)) {
    saved <- tryCatch(readRDS(model_path), error = function(e) NULL)
    saved_formula_signature <- if (!is.null(saved$formula_signature)) {
      saved$formula_signature
    } else if (!is.null(saved$formula)) {
      paste(deparse(saved$formula), collapse = "")
    } else {
      NULL
    }
    if (!is.null(saved) &&
        identical(saved$specification_id, ANALYSIS_SPECIFICATION_ID) &&
        identical(saved$data_signature, data_signature) &&
        identical(saved$source_data_mtime, MODEL_DATA_MTIME) &&
        identical(saved$source_data_size, MODEL_DATA_SIZE) &&
        identical(saved_formula_signature, formula_signature)) {
      return(list(status = "Reused", error = NA_character_, model = saved$model, path = model_path))
    }
  }

  set_project_seed(stable_seed("non_oos_model", model_name, component))
  
  fit <- tryCatch(
    glmmTMB::glmmTMB(
      formula = formula,
      family = prepared$family,
      data = data,
      weights = WgtCalibrIndividual_Scaled,
      REML = FALSE,
      se = TRUE,
      control = glmmTMB::glmmTMBControl(
        profile = TRUE,
        parallel = N_THREADS,
        rank_check = "adjust"
      )
    ),
    error = function(e) e
  )
  
  if (inherits(fit, "error")) {
    return(list(status = "Failed", error = conditionMessage(fit), model = NULL))
  }
  
  attr(fit, "Reference_Spline_Knots") <- list(
    AgeAtInterview = prepared$age_knots,
    Health_Measure = prepared$residual_knots
  )
  saved <- list(
    model = fit,
    formula = formula,
    model_type = model_type,
    component = component,
    sample_n = nrow(data),
    sample_individuals = dplyr::n_distinct(data$mergeid),
    specification_id = ANALYSIS_SPECIFICATION_ID,
    data_signature = data_signature,
    source_data_mtime = MODEL_DATA_MTIME,
    source_data_size = MODEL_DATA_SIZE,
    formula_signature = formula_signature
  )
  saveRDS_atomic(saved, model_path)
  list(status = "Fitted", error = NA_character_, model = fit, path = model_path)
}

# Fit age-reference curves and derive residual spline knots once on the common
# model sample. Reusing this saved object avoids refitting the same curves for
# every outcome/lag/model and keeps all non-OOS comparisons on one reference.
AGE_REFERENCE_FILE <- file.path(INTERMEDIATE_DIR, "04_age_residualisation.rds")
AGE_REFERENCE_CACHE <- if (file.exists(AGE_REFERENCE_FILE)) {
  tryCatch(readRDS(AGE_REFERENCE_FILE), error = function(e) NULL)
} else {
  NULL
}

Model_Comparison_Data <- scale_weights_within_wave(Model_Comparison_Data)
if (!is.null(AGE_REFERENCE_CACHE) &&
    identical(AGE_REFERENCE_CACHE$specification_id, ANALYSIS_SPECIFICATION_ID) &&
    identical(AGE_REFERENCE_CACHE$source_data_mtime, MODEL_DATA_MTIME) &&
    identical(AGE_REFERENCE_CACHE$source_data_size, MODEL_DATA_SIZE)) {
  AGE_REFERENCE_MODELS <- AGE_REFERENCE_CACHE$models
  AGE_REFERENCE_KNOTS <- AGE_REFERENCE_CACHE$age_knots
  HEALTH_RESIDUAL_KNOTS <- AGE_REFERENCE_CACHE$residual_knots
  Model_Comparison_Data <- apply_age_residuals(Model_Comparison_Data, AGE_REFERENCE_MODELS)
} else {
  AGE_REFERENCE_KNOTS <- as.numeric(stats::quantile(
    Model_Comparison_Data$AgeAtInterview,
    probs = SPLINE_PROBS,
    na.rm = TRUE,
    names = FALSE
  ))
  if (length(unique(AGE_REFERENCE_KNOTS)) < 3L) {
    stop("Non-unique age knots in the common model-comparison sample.")
  }
  AGE_REFERENCE_MODELS <- fit_age_models(Model_Comparison_Data, AGE_REFERENCE_KNOTS)
  Model_Comparison_Data <- apply_age_residuals(Model_Comparison_Data, AGE_REFERENCE_MODELS)
  HEALTH_RESIDUAL_KNOTS <- list(
    IC_AgeResidual = as.numeric(stats::quantile(Model_Comparison_Data$IC_AgeResidual, SPLINE_PROBS, na.rm = TRUE, names = FALSE)),
    Frailty_AgeResidual = as.numeric(stats::quantile(Model_Comparison_Data$Frailty_AgeResidual, SPLINE_PROBS, na.rm = TRUE, names = FALSE)),
    Multimorbidity_AgeResidual = as.numeric(stats::quantile(Model_Comparison_Data$Multimorbidity_AgeResidual, SPLINE_PROBS, na.rm = TRUE, names = FALSE))
  )
  if (any(vapply(HEALTH_RESIDUAL_KNOTS, function(x) length(unique(x)) < 3L, logical(1)))) {
    stop("Non-unique health-residual knots in the common model-comparison sample.")
  }
  saveRDS_atomic(
    list(
      models = AGE_REFERENCE_MODELS,
      age_knots = AGE_REFERENCE_KNOTS,
      residual_knots = HEALTH_RESIDUAL_KNOTS,
      specification_id = ANALYSIS_SPECIFICATION_ID,
      source_data_mtime = MODEL_DATA_MTIME,
      source_data_size = MODEL_DATA_SIZE
    ),
    AGE_REFERENCE_FILE
  )
}

# Fit both hurdle components for every outcome, lag and model type. Each result
# is stored immediately as a component cache; the summary tables below collect
# status, convergence diagnostics and conditional coefficients for reporting.
Model_Status_List <- list()
Model_Coefficients_List <- list()
status_index <- 0L
coefficient_index <- 0L

for (outcome_index in seq_len(nrow(OUTCOME_SPECS))) {
  spec <- OUTCOME_SPECS[outcome_index, ]
  for (lag_value in PREDICTION_LAGS) {
    for (component in c("Zero", "Positive")) {
      prepared <- prepare_non_oos_component(
        Model_Comparison_Data,
        spec,
        lag_value,
        component
      )
      model_names <- paste(spec$Outcome[[1]], MODEL_TYPES, paste0("Lag", lag_value), sep = "_")
      
      for (model_index in seq_along(MODEL_TYPES)) {
        model_type <- MODEL_TYPES[[model_index]]
        model_name <- model_names[[model_index]]
        fit_result <- fit_one_non_oos_model(prepared, model_type, model_name, component)
        status_index <- status_index + 1L
        fit <- fit_result$model
        
        Model_Status_List[[status_index]] <- tibble::tibble(
          Model = model_name,
          Outcome = spec$Outcome[[1]],
          Lag = lag_value,
          Model_Type = model_type,
          Component = component,
          Status = fit_result$status,
          Error = fit_result$error,
          N = nrow(prepared$data),
          N_Individuals = if (nrow(prepared$data) > 0L) dplyr::n_distinct(prepared$data$mergeid) else 0L,
          LogLik = if (is.null(fit)) NA_real_ else as.numeric(stats::logLik(fit)),
          AIC = if (is.null(fit)) NA_real_ else stats::AIC(fit),
          Convergence = if (is.null(fit)) NA_integer_ else fit$fit$convergence,
          Positive_Hessian = if (is.null(fit)) NA else fit$sdr$pdHess,
          File = if (is.null(fit_result$path)) NA_character_ else fit_result$path
        )
        
        if (!is.null(fit)) {
          coefficient_matrix <- summary(fit)$coefficients$cond
          coefficient_index <- coefficient_index + 1L
          Model_Coefficients_List[[coefficient_index]] <- tibble::as_tibble(
            tibble::rownames_to_column(as.data.frame(coefficient_matrix), var = "Term")
          ) %>%
            dplyr::mutate(
              Outcome = spec$Outcome[[1]],
              Lag = lag_value,
              Model = model_type,
              Component = component,
              .before = 1
            )
        }
      }
      
    }
  }
}

Healthcare_Model_Status <- dplyr::bind_rows(Model_Status_List)

Healthcare_Model_Coefficients <- dplyr::bind_rows(Model_Coefficients_List)

# Preserve status and coefficient tables as R objects and CSVs for review.
saveRDS_atomic(
  list(
    status = Healthcare_Model_Status,
    coefficients = Healthcare_Model_Coefficients,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "04_non_oos_model_outputs.rds")
)

write.csv(Healthcare_Model_Status, file.path(OUTPUT_DIR, "04_model_fit_status.csv"), row.names = FALSE)

write.csv(Healthcare_Model_Coefficients, file.path(OUTPUT_DIR, "04_model_coefficients.csv"), row.names = FALSE)

message("Non-OOS healthcare model fits and status table saved.")
