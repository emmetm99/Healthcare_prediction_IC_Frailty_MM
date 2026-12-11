# 3. Describe missingness and the full analytic panel, then create the one
# predictor/weight-complete model-comparison object used by segments 4 and 5.
# The full panel is never overwritten or filtered for predictor availability.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

# ---- 3.1 Load the panel and define summary/model fields ----
PANEL_FILE <- file.path(INTERMEDIATE_DIR, "02_measures_panel.rds")

if (!file.exists(PANEL_FILE)) {
  stop("Run 02_Health_Measures.R first. Missing: ", PANEL_FILE)
}

Full_Analysis_Panel <- readRDS(PANEL_FILE)

# Keep the full panel intact for descriptive/missingness reporting. These are the
# fields needed to make all four model specifications comparable, including the
# analysis weight; healthcare outcomes are intentionally not in this list.
MODEL_COMMON_VARS <- c(
  "AgeAtInterview", "IC", "SHAREFIx37", "Multimorbidity_Count",
  "country_factor", "gender_factor", "Education_Group", "WgtCalibrIndividual"
)
HEALTHCARE_OUTCOME_VARS <- unique(c(
  OUTCOME_SPECS$Zero_Source,
  OUTCOME_SPECS$Positive_Source,
  "Hosp1Planned", "HospMultPlanned"
))
SUMMARY_VARS <- unique(c(
  "AgeAtInterview", "Education_Group", "WgtCalibrIndividual", "IC",
  "SHAREFIx37", "Multimorbidity_Count", HEALTHCARE_OUTCOME_VARS
))

required_summary_vars <- c("mergeid", "wave", "country_factor", "gender", SUMMARY_VARS)
missing_summary_vars <- setdiff(required_summary_vars, names(Full_Analysis_Panel))
if (length(missing_summary_vars) > 0L) {
  stop("The analytic panel is missing summary fields: ", paste(missing_summary_vars, collapse = ", "))
}

# ---- 3.2 Summarise missingness and the full analytic panel ----
# Report missingness before applying any modeling restriction. Overall and
# wave-specific summaries make it possible to distinguish a genuinely missing
# response from a field that was not collected in a particular wave.
Missingness_Summary <- purrr::map_dfr(SUMMARY_VARS, function(variable) {
  tibble::tibble(
    Variable = variable,
    N = nrow(Full_Analysis_Panel),
    Missing = sum(is.na(Full_Analysis_Panel[[variable]])),
    Missing_Proportion = mean(is.na(Full_Analysis_Panel[[variable]]))
  )
})

Missingness_By_Wave <- Full_Analysis_Panel %>%
  dplyr::group_by(wave) %>%
  dplyr::summarise(
    N = dplyr::n(),
    dplyr::across(
      dplyr::all_of(SUMMARY_VARS),
      list(
        Missing = ~ sum(is.na(.x)),
        Missing_Proportion = ~ mean(is.na(.x))
      ),
      .names = "{.col}__{.fn}"
    ),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = -c(wave, N),
    names_to = c("Variable", "Metric"),
    names_sep = "__",
    values_to = "Value"
  ) %>%
  tidyr::pivot_wider(names_from = Metric, values_from = Value) %>%
  dplyr::select(wave, Variable, N, Missing, Missing_Proportion)

# Avoid `NaN` for a summary cell with no observed values; keep such cells as NA.
mean_available <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

Panel_Descriptives <- Full_Analysis_Panel %>%
  dplyr::group_by(wave, country_factor) %>%
  dplyr::summarise(
    Observations = dplyr::n(),
    Individuals = dplyr::n_distinct(mergeid),
    Mean_Age = mean_available(AgeAtInterview),
    Mean_IC = mean_available(IC),
    Mean_Frailty = mean_available(SHAREFIx37),
    Mean_Multimorbidity = mean_available(Multimorbidity_Count),
    Hospitalisation_Observed = sum(!is.na(HospInd)),
    Hospitalisation_Proportion = mean_available(HospInd),
    Hospital_Nights_Observed = sum(!is.na(HospNights)),
    Prescription_Count_Observed = sum(!is.na(PrescDrugCount)),
    Prescription_Count_Mean = mean_available(PrescDrugCount),
    .groups = "drop"
  )

# Describe each healthcare outcome using its correct any-use source. For an
# explicit indicator, use the count only to recover a missing use status when
# count > 0; for prescription count, positive count directly defines any use.
OUTCOME_DESCRIPTIVES <- purrr::map_dfr(seq_len(nrow(OUTCOME_SPECS)), function(i) {
  spec <- OUTCOME_SPECS[i, ]
  zero_source <- spec$Zero_Source[[1]]
  positive_source <- spec$Positive_Source[[1]]
  
  if (isTRUE(spec$Zero_Is_Indicator[[1]])) {
    use <- dplyr::case_when(
      !is.na(Full_Analysis_Panel[[zero_source]]) ~ as.numeric(Full_Analysis_Panel[[zero_source]]),
      !is.na(Full_Analysis_Panel[[positive_source]]) ~ as.numeric(Full_Analysis_Panel[[positive_source]] > 0),
      TRUE ~ NA_real_
    )
  } else {
    use <- dplyr::if_else(
      is.na(Full_Analysis_Panel[[zero_source]]),
      NA_real_,
      as.numeric(Full_Analysis_Panel[[zero_source]] > 0)
    )
  }
  
  tibble::tibble(
    Outcome = spec$Outcome[[1]],
    Use_Observed = sum(!is.na(use)),
    Use_Proportion = mean_available(use),
    Positive_Count_Observed = sum(!is.na(Full_Analysis_Panel[[positive_source]])),
    Positive_Count_Mean = mean_available(Full_Analysis_Panel[[positive_source]]),
    Positive_Count_Median = if (all(is.na(Full_Analysis_Panel[[positive_source]]))) {
      NA_real_
    } else {
      stats::median(Full_Analysis_Panel[[positive_source]], na.rm = TRUE)
    }
  )
})

if (any(!MODEL_COMMON_VARS %in% names(Full_Analysis_Panel))) {
  stop("One or more common model predictors or the survey weight are missing.")
}

# ---- 3.3 Build the common predictor sample and attach future outcomes ----
# This is the one shared complete-case restriction for predictor health metrics,
# demographics and weight. It happens before either model segment, so each
# health metric comparison uses the same respondent-wave rows. Outcome columns
# are deliberately allowed to remain missing: an observed outcome can still be
# used in that component even if another predictor or a different outcome is absent.
Model_Comparison_Data <- Full_Analysis_Panel %>%
  dplyr::filter(
    wave != 7,
    dplyr::if_all(dplyr::all_of(MODEL_COMMON_VARS), ~ !is.na(.x)),
    WgtCalibrIndividual > 0
  ) %>%
  dplyr::arrange(mergeid, wave) %>%
  dplyr::mutate(Prediction_Row_ID = dplyr::row_number()) %>%
  dplyr::select(Prediction_Row_ID, dplyr::everything()) %>%
  droplevels()

missing_outcome_sources <- setdiff(HEALTHCARE_OUTCOME_VARS, names(Full_Analysis_Panel))
if (length(missing_outcome_sources) > 0L) {
  stop("Healthcare outcome source variables are missing: ", paste(missing_outcome_sources, collapse = ", "))
}

# Attach future outcomes by respondent and wave. Shifting the source wave back
# by the lag aligns a later interview's outcome with the earlier predictor row.
# Missing future values stay missing and are filtered separately by each model
# component; the join does not remove otherwise eligible predictor rows.
Outcome_Source_Vars <- HEALTHCARE_OUTCOME_VARS
for (lag_value in PREDICTION_LAGS) {
  Future_Outcome_Data <- Full_Analysis_Panel %>%
    dplyr::select(mergeid, wave, dplyr::all_of(Outcome_Source_Vars)) %>%
    dplyr::mutate(wave = wave - lag_value) %>%
    dplyr::rename_with(
      ~ paste0(.x, "_Fwd", lag_value),
      dplyr::all_of(Outcome_Source_Vars)
    )
  
  Model_Comparison_Data <- dplyr::left_join(
    Model_Comparison_Data,
    Future_Outcome_Data,
    by = c("mergeid", "wave")
  )
}

# ---- 3.4 Save the model input and descriptive outputs ----
# Record the size of the full descriptive panel and the common predictor sample
# so the effect of the shared restriction is visible in the saved outputs.
Model_Eligibility <- tibble::tibble(
  Sample = c("Full analytic panel", "Common model-comparison sample"),
  Observations = c(nrow(Full_Analysis_Panel), nrow(Model_Comparison_Data)),
  Individuals = c(
    dplyr::n_distinct(Full_Analysis_Panel$mergeid),
    dplyr::n_distinct(Model_Comparison_Data$mergeid)
  )
)

# Save both the reusable model input and the summary tables. CSV copies are
# provided for quick inspection without loading the R objects.
saveRDS_atomic(
  Model_Comparison_Data,
  file.path(INTERMEDIATE_DIR, "03_model_comparison_data.rds"),
  skip_if_unchanged = TRUE
)

saveRDS_atomic(
  list(
    missingness = Missingness_Summary,
    missingness_by_wave = Missingness_By_Wave,
    panel_descriptives = Panel_Descriptives,
    outcome_descriptives = OUTCOME_DESCRIPTIVES,
    model_eligibility = Model_Eligibility
  ),
  file.path(INTERMEDIATE_DIR, "03_dataset_summaries.rds")
)

write.csv(Missingness_Summary, file.path(OUTPUT_DIR, "03_missingness_overall.csv"), row.names = FALSE)

write.csv(Missingness_By_Wave, file.path(OUTPUT_DIR, "03_missingness_by_wave.csv"), row.names = FALSE)

write.csv(Panel_Descriptives, file.path(OUTPUT_DIR, "03_descriptives_by_wave_country.csv"), row.names = FALSE)

write.csv(OUTCOME_DESCRIPTIVES, file.path(OUTPUT_DIR, "03_healthcare_outcome_descriptives.csv"), row.names = FALSE)

write.csv(Model_Eligibility, file.path(OUTPUT_DIR, "03_model_eligibility.csv"), row.names = FALSE)

message(
  "Full panel retained: ", nrow(Full_Analysis_Panel), " observations. Common model object: ",
  nrow(Model_Comparison_Data), " observations from ",
  dplyr::n_distinct(Model_Comparison_Data$mergeid), " individuals."
)
