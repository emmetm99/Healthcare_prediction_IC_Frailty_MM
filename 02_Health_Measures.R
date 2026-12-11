# 2. Calculate the active health measures and estimate the wave-invariant
# bifactor IC score. The correlated-factor models, legacy SHARE-FI phenotype,
# simple IC score, CCI, and unused latent subdomain scores are omitted.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

# ---- 2.1 Load and validate the edited panel ----
set_project_seed(RANDOM_SEED)

PANEL_FILE <- file.path(INTERMEDIATE_DIR, "01_edited_panel.rds")
if (!file.exists(PANEL_FILE)) {
  stop("Run 01_Data_Ingestion_Editing.R first. Missing: ", PANEL_FILE)
}

Health_Measures_Panel <- readRDS(PANEL_FILE)

PANEL_FILE_INFO <- file.info(PANEL_FILE)

# ---- 2.2 Construct multimorbidity and frailty measures ----
# Declare the components once so the count and its downstream label use the
# same 12 chronic conditions. Arthritis has already been harmonised across waves
# in segment 1, where the source questionnaire changed.
MM_COMPONENTS <- c(
  "MM_HeartAtt", "MM_Stroke", "MM_Lung", "MM_Arthritis",
  "MM_StomachUlcer", "MM_Diabetes", "MM_Cancer", "MM_HBPressure",
  "MM_HBCholesterol", "MM_Parkinson", "MM_Cataracts",
  "MM_HipFemoralFracture"
)

required_measure_vars <- c(
  MM_COMPONENTS,
  "FI_BMI", "FI_PhysicalActivity", "FI_LongTermIllness", "FI_Dressing",
  "FI_WalkRoom", "FI_Bathing", "FI_Eating", "FI_Bed", "FI_Toilet",
  "FI_HotMeal", "FI_Shopping", "FI_Medications", "FI_HouseGarden",
  "FI_ManagingMoney", "FI_FallingEarly", "FI_FearFallingEarly",
  "FI_DizzinessEarly", "FI_FallingLate", "FI_FearFallingLate",
  "FI_DizzinessLate", "HealthSR", "Mob_Chair", "Mob_ArmsHigh",
  "Mob_StairOne", "Mob_LiftCarryWgt", "Mob_Walk100m", "FatigueMental",
  "Depression", "Enjoyment", "Pessimism", "Appetite", "RecallDelay", "wave"
)
missing_measure_vars <- setdiff(required_measure_vars, names(Health_Measures_Panel))
if (length(missing_measure_vars) > 0L) {
  stop("Missing health-measure source fields: ", paste(missing_measure_vars, collapse = ", "))
}

# Calculate the two non-latent metrics. The multimorbidity total uses the full
# 12-condition vector; `rowSums()` leaves a total missing when any component is
# missing. The FI's individual deficits are oriented so 0 means no deficit and
# 1 means a full deficit (with intermediate values for selected items).
Health_Measures_Panel <- Health_Measures_Panel %>%
  dplyr::mutate(
    MM_Arthritis = as.numeric(MM_Arthritis),
    Multimorbidity_Count = rowSums(dplyr::across(dplyr::all_of(MM_COMPONENTS))),
    FI_HealthSR = dplyr::case_when(
      is.na(HealthSR) ~ NA_real_,
      HealthSR %in% 0:4 ~ 1 - HealthSR / 4,
      TRUE ~ NA_real_
    ),
    FI_Recall = dplyr::case_when(
      is.na(RecallDelay) ~ NA_real_,
      RecallDelay < 4 ~ 1,
      RecallDelay >= 4 ~ 0,
      TRUE ~ NA_real_
    ),
    FI_BMIDeficit = dplyr::case_when(
      is.na(FI_BMI) ~ NA_real_,
      FI_BMI < 18.5 ~ 1,
      FI_BMI < 25 ~ 0,
      FI_BMI < 30 ~ 0.5,
      FI_BMI >= 30 ~ 1,
      TRUE ~ NA_real_
    ),
    FI_Falling = dplyr::case_when(
      wave <= 4 ~ FI_FallingEarly,
      wave >= 5 ~ FI_FallingLate,
      TRUE ~ NA_real_
    ),
    FI_FearFalling = dplyr::case_when(
      wave <= 4 ~ FI_FearFallingEarly,
      wave >= 5 ~ FI_FearFallingLate,
      TRUE ~ NA_real_
    ),
    FI_Dizziness = dplyr::case_when(
      wave <= 4 ~ FI_DizzinessEarly,
      wave >= 5 ~ FI_DizzinessLate,
      TRUE ~ NA_real_
    )
  )

# Flip function items where a larger source value indicates better function.
# Converting them to deficit direction makes the FI average interpretable as a
# proportion of observed deficits rather than a mixture of opposite scales.
Health_Measures_Panel <- Health_Measures_Panel %>%
  dplyr::mutate(
    Mob_Chair_Deficit = 1 - Mob_Chair,
    Mob_ArmsHigh_Deficit = 1 - Mob_ArmsHigh,
    Mob_StairOne_Deficit = 1 - Mob_StairOne,
    Mob_LiftCarryWgt_Deficit = 1 - Mob_LiftCarryWgt,
    Mob_Walk100m_Deficit = 1 - Mob_Walk100m,
    Appetite_Deficit = 1 - Appetite,
    FatigueMental_Deficit = 1 - FatigueMental,
    Depression_Deficit = 1 - Depression,
    Enjoyment_Deficit = 1 - Enjoyment,
    Pessimism_Deficit = 1 - Pessimism
  )

# Assemble the 37 selected deficits in a fixed order. The minimum of 30 observed
# items follows the study's completeness rule: respondents with fewer observed
# deficits receive no FI score rather than an average based on too little data.
FI_MATRIX <- with(
  Health_Measures_Panel,
  cbind(
    FI_Bathing, FI_Dressing, Mob_Chair_Deficit, FI_WalkRoom, FI_Eating,
    Mob_ArmsHigh_Deficit, FI_Toilet, Mob_StairOne_Deficit,
    Mob_LiftCarryWgt_Deficit, FI_Shopping, FI_HouseGarden, FI_HotMeal,
    FI_Medications, FI_ManagingMoney, Mob_Walk100m_Deficit, FI_Bed,
    FI_PhysicalActivity, Appetite_Deficit, FI_HealthSR, FI_LongTermIllness,
    FatigueMental_Deficit, Depression_Deficit, Enjoyment_Deficit,
    Pessimism_Deficit, MM_HBPressure, MM_HeartAtt, MM_Stroke, MM_Cancer,
    MM_Diabetes, MM_Arthritis, MM_Lung, MM_HipFemoralFracture, FI_Recall,
    FI_BMIDeficit, FI_Falling, FI_FearFalling, FI_Dizziness
  )
)

if (ncol(FI_MATRIX) != 37L) {
  stop("The frailty index component matrix must contain 37 deficits.")
}

FI_N_OBSERVED <- rowSums(!is.na(FI_MATRIX))
Health_Measures_Panel$SHAREFIx37 <- ifelse(
  FI_N_OBSERVED >= 30L,
  rowMeans(FI_MATRIX, na.rm = TRUE),
  NA_real_
)
Health_Measures_Panel$FI_N_Observed <- FI_N_OBSERVED

# ---- 2.3 Specify the wave-invariant bifactor model ----
# The bifactor model uses a general IC factor plus four domain factors. The
# ordinal indicators are declared separately because lavaan needs their ordered
# status for WLSMV estimation; continuous test scores are left numeric.
CFA_INDICATORS <- c(
  "AffectSuffering", "Motivation", "Suicidality", "VerbFluency",
  "RecallDelay", "RecallShort", "orienti", "SightDistant", "SightNear",
  "Hearing", "Mobility", "LowerExtremity", "UpperExtremity",
  "GripStr", "FatigueMental"
)

CFA_ORDERED_VARS <- c(
  "AffectSuffering", "Motivation", "Suicidality", "orienti",
  "SightDistant", "SightNear", "Hearing", "Mobility",
  "LowerExtremity", "UpperExtremity", "FatigueMental"
)

# This model structure retains the general IC construct while accounting for
# covariance within psychological, cognitive, sensory and locomotor domains.
# The correlated-factor alternatives in the old monolithic script are no longer
# part of the active analysis.
CFA_MODEL <- '
  IC =~ AffectSuffering + Motivation + Suicidality +
    VerbFluency + RecallDelay + RecallShort + orienti +
    SightDistant + SightNear + Hearing +
    Mobility + LowerExtremity + UpperExtremity + GripStr + FatigueMental

  Psychological =~ AffectSuffering + Motivation + Suicidality
  Cognitive =~ VerbFluency + RecallDelay + RecallShort + orienti
  Sensory =~ SightDistant + SightNear + Hearing
  Locomotor =~ Mobility + LowerExtremity + UpperExtremity
'

# Exclude wave 7 from CFA estimation because its predictor modules are absent.
# It remains in the analytic panel for future healthcare outcomes in segment 3.
CFA_DATA <- Health_Measures_Panel %>%
  dplyr::filter(wave != 7) %>%
  dplyr::select(mergeid, wave, dplyr::all_of(CFA_INDICATORS))

if (any(vapply(CFA_ORDERED_VARS, function(x) !x %in% names(CFA_DATA), logical(1)))) {
  stop("One or more ordered CFA indicators are missing from the panel.")
}

# ---- 2.4 Fit invariance models and calculate IC scores ----
# Cache the three invariance fits separately. Each saved object includes its
# input/model signature and the RNG state before/after fitting, so a restarted
# session can reuse a completed CFA and continue with reproducible randomness.
CFA_CACHE_DIR <- file.path(INTERMEDIATE_DIR, "02_cfa_models")
dir.create(CFA_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
CFA_CACHE_SIGNATURE <- list(
  specification_id = ANALYSIS_SPECIFICATION_ID,
  panel_mtime = as.numeric(PANEL_FILE_INFO$mtime),
  panel_size = as.numeric(PANEL_FILE_INFO$size),
  rows = nrow(CFA_DATA),
  model = CFA_MODEL,
  ordered = CFA_ORDERED_VARS
)

# Fit one configural/metric/scalar model or load its matching cache. `group_equal`
# adds the equality constraints used to assess whether the measurement structure
# is sufficiently stable across waves to support a shared IC scale.
fit_cfa_cached <- function(label, group_equal = NULL) {
  cache_file <- file.path(CFA_CACHE_DIR, paste0(tolower(label), ".rds"))
  rng_before <- .Random.seed
  cached <- if (file.exists(cache_file)) {
    tryCatch(readRDS(cache_file), error = function(e) NULL)
  } else {
    NULL
  }
  if (!is.null(cached) &&
      identical(cached$signature, CFA_CACHE_SIGNATURE) &&
      identical(cached$rng_kind, RNGkind()) &&
      identical(cached$rng_before, rng_before)) {
    restore_project_rng(cached$rng_kind, cached$rng_after)
    message("Reusing cached ", label, " CFA fit")
    return(cached$fit)
  }

  cfa_args <- list(
    model = CFA_MODEL,
    data = CFA_DATA,
    missing = "pairwise",
    estimator = "wlsmv",
    group = "wave",
    orthogonal = TRUE,
    std.lv = TRUE,
    ordered = CFA_ORDERED_VARS
  )
  if (!is.null(group_equal)) cfa_args$group.equal <- group_equal
  fit <- do.call(lavaan::cfa, cfa_args)
  saveRDS_atomic(
    list(
      fit = fit,
      signature = CFA_CACHE_SIGNATURE,
      rng_kind = RNGkind(),
      rng_before = rng_before,
      rng_after = .Random.seed
    ),
    cache_file
  )
  fit
}

# Configural establishes the same factor pattern across waves; metric constrains
# loadings; scalar adds thresholds and intercepts. Factor scores come from the
# scalar fit so the reported IC score uses the most constrained retained model.
CFA_WAVE_CONFIGURAL <- fit_cfa_cached("Configural")
CFA_WAVE_METRIC <- fit_cfa_cached("Metric", "loadings")
CFA_WAVE_SCALAR <- fit_cfa_cached(
  "Scalar", c("loadings", "thresholds", "intercepts")
)

CFA_FITS <- list(
  Configural = CFA_WAVE_CONFIGURAL,
  Metric = CFA_WAVE_METRIC,
  Scalar = CFA_WAVE_SCALAR
)

# Keep standard fit indices and sequential changes together as a compact check
# of the wave-invariance assumptions, and save them for reporting.
CFA_INVARIANCE_SUMMARY <- purrr::imap_dfr(CFA_FITS, function(fit, label) {
  values <- lavaan::fitMeasures(
    fit,
    c("cfi.scaled", "tli.scaled", "rmsea.scaled", "srmr")
  )
  tibble::tibble(
    Model = label,
    CFI = unname(values[["cfi.scaled"]]),
    TLI = unname(values[["tli.scaled"]]),
    RMSEA = unname(values[["rmsea.scaled"]]),
    SRMR = unname(values[["srmr"]])
  )
}) %>%
  dplyr::mutate(
    dCFI = CFI - dplyr::lag(CFI),
    dTLI = TLI - dplyr::lag(TLI),
    dRMSEA = RMSEA - dplyr::lag(RMSEA),
    dSRMR = SRMR - dplyr::lag(SRMR)
  )

# EBM factor scores are estimated from the scalar model. Align them back to the
# exact estimation rows before joining to the full panel; the row-count guard
# prevents silently attaching scores to the wrong respondents or waves.
IC_SCORE_MATRIX <- as.data.frame(
  lavaan::lavPredict(
    CFA_WAVE_SCALAR,
    type = "lv",
    method = "EBM",
    assemble = TRUE
  )
)

if (nrow(IC_SCORE_MATRIX) != nrow(CFA_DATA) || !"IC" %in% names(IC_SCORE_MATRIX)) {
  stop("The IC factor scores could not be aligned with the CFA estimation rows.")
}

CFA_DATA$IC_Raw <- as.numeric(IC_SCORE_MATRIX$IC)
IC_RANGE <- range(CFA_DATA$IC_Raw, na.rm = TRUE)
if (!all(is.finite(IC_RANGE)) || diff(IC_RANGE) == 0) {
  stop("IC scores cannot be min-max scaled because their range is zero or missing.")
}
# Put the fitted general-factor scores on a convenient 0–100 range for tables
# and plots. This is a linear rescaling of the sample scores, not a clinical
# threshold or an externally normed scale.
CFA_DATA$IC <- 100 * (CFA_DATA$IC_Raw - IC_RANGE[[1]]) / diff(IC_RANGE)

IC_SCORE_DATA <- CFA_DATA %>%
  dplyr::select(mergeid, wave, IC_Raw, IC)

Health_Measures_Panel <- Health_Measures_Panel %>%
  dplyr::left_join(IC_SCORE_DATA, by = c("mergeid", "wave"))

# ---- 2.5 Prepare the analysis panel and save outputs ----
# Preserve only the completed measures and variables needed by summaries,
# outcome modeling, validation and subgroup fairness calculations.
ANALYSIS_OUTPUT_VARS <- unique(c(
  "mergeid", "wave", "country", "country_factor", "gender", "gender_factor",
  "AgeAtInterview", "Education_Group", "WgtCalibrIndividual", "HealthInsuranceSup",
  "HospInd", "HospNights", "Hosp1Planned", "HospMultPlanned",
  "PrescDrugCount", "DoctorNurseContacts", "HomePersonalCareInd",
  "HomePersonalCareWeeks", "HomeDomesticCareInd", "HomeDomesticCareWeeks",
  "MealsOnWheelsInd", "MealsOnWheelsWeeks", "IC_Raw", "IC", "SHAREFIx37",
  "FI_N_Observed", "Multimorbidity_Count", MM_COMPONENTS
))

Health_Measures_Panel <- Health_Measures_Panel %>%
  dplyr::select(dplyr::any_of(ANALYSIS_OUTPUT_VARS))

MEASURE_SUMMARY <- Health_Measures_Panel %>%
  dplyr::summarise(
    Observations = dplyr::n(),
    Individuals = dplyr::n_distinct(mergeid),
    IC_Observed = sum(!is.na(IC)),
    Frailty_Observed = sum(!is.na(SHAREFIx37)),
    Multimorbidity_Observed = sum(!is.na(Multimorbidity_Count)),
    IC_Missing = sum(is.na(IC)),
    Frailty_Missing = sum(is.na(SHAREFIx37)),
    Multimorbidity_Missing = sum(is.na(Multimorbidity_Count))
  )

# These files are the handoff for segment 3: one analysis panel, fitted CFA and
# invariance outputs, plus a compact count of observed/missing health measures.
saveRDS_atomic(
  Health_Measures_Panel,
  file.path(INTERMEDIATE_DIR, "02_measures_panel.rds"),
  skip_if_unchanged = TRUE
)

saveRDS_atomic(
  list(
    configural = CFA_WAVE_CONFIGURAL,
    metric = CFA_WAVE_METRIC,
    scalar = CFA_WAVE_SCALAR,
    invariance_summary = CFA_INVARIANCE_SUMMARY,
    ic_score_data = IC_SCORE_DATA,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "02_ic_model_outputs.rds")
)

saveRDS_atomic(MEASURE_SUMMARY, file.path(INTERMEDIATE_DIR, "02_measure_summary.rds"))

write.csv(CFA_INVARIANCE_SUMMARY, file.path(OUTPUT_DIR, "02_ic_invariance.csv"), row.names = FALSE)

write.csv(MEASURE_SUMMARY, file.path(OUTPUT_DIR, "02_measure_summary.csv"), row.names = FALSE)

message("IC, 37-item frailty, and multimorbidity measures saved.")
