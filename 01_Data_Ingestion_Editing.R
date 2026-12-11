# 1. Import SHARE modules, apply the age/country restrictions, and harmonise
# fields used by the active IC, frailty, multimorbidity, healthcare, and fairness
# analyses. No mortality or unused health-module variables are imported.

if (!exists("PROJECT_DIR", inherits = TRUE)) source("00_Setup.R")

# ---- 1.1 SHARE source fields and module lists ----
# Request only fields used by the active analyses. The previous monolithic
# script also imported mortality and other exploratory fields; those are not
# needed for the current IC, frailty, multimorbidity, healthcare or fairness work.
# Module-specific lists are kept separate because SHARE stores these fields in
# different files and the available variables vary somewhat by wave.
VARS_CV <- c("country", "age_int", "gender")
VARS_ISCED <- "isced1997_r"

VARS_HC <- c(
  "hc012_", "hc014_", "hc113_", "hc602_",
  "hc127d1", "hc033_", "hc127d2", "hc035_",
  "hc127d3", "hc037_", "hc888_", "hc890_"
)

VARS_PH <- c(
  "ph003_", "ph043_", "ph044_", "ph046_", "ph004_",
  paste0("ph048d", 1:10),
  paste0("ph049d", c(1:6, 8, 9, 11:13)),
  paste0("ph006d", c(1:6, 8:14, 19:20)),
  paste0("ph010d", 7:9), paste0("ph089d", 1:3),
  paste0("ph011d", c(1:4, 6:14)), "ph011dot"
)

VARS_CF <- c("cf010_")
VARS_MH <- c(
  "mh002_", "mh003_", "mh004_", "mh005_", "mh006_", "mh007_",
  "mh008_", "mh009_", "mh010_", "mh011_", "mh012_", "mh013_",
  "mh014_", "mh015_", "mh016_", "mh017_"
)
VARS_GV_HEALTH <- c("bmi", "maxgrip", "phactiv", "orienti")
VARS_RECALL <- c("cf008tot", "cf016tot")
WAVE_CACHE_DIR <- file.path(INTERMEDIATE_DIR, "01_wave_cache")
dir.create(WAVE_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 1.2 Import and cache helpers ----
# Map one SHARE module and wave to exactly the columns needed from that file.
# Recall tests are in CF in waves 1–2 and in GV health from wave 4 onward; the
# wave 3 omission means no special case is required for that wave here.
get_module_vars <- function(module, wave) {
  switch(
    module,
    cv_r = VARS_CV,
    gv_weights = if (wave == 8L) "cciw_w8_main" else paste0("cciw_w", wave),
    gv_isced = VARS_ISCED,
    hc = VARS_HC,
    ph = VARS_PH,
    cf = if (wave %in% c(1L, 2L)) c(VARS_CF, VARS_RECALL) else VARS_CF,
    mh = VARS_MH,
    gv_health = c(
      VARS_GV_HEALTH,
      if (wave >= 4L) VARS_RECALL else character()
    ),
    stop("No variable list defined for module: ", module)
  )
}

# SHARE Release 9 stores each wave in its own folder and gives the module files
# a consistent release-specific filename.
share_module_path <- function(wave, module) {
  file.path(
    SHARE_DATA_DIR,
    paste0("w", wave),
    paste0("sharew", wave, "_rel9-0-0_", module, ".dta")
  )
}

# Wave 7 is imported only for healthcare outcomes. Other waves bring in the
# predictor, demographic, weight and healthcare modules used by the project.
wave_module_names <- function(wave) {
  if (wave == 7L) "hc" else {
    c("gv_weights", "gv_isced", "hc", "ph", "cf", "mh", "gv_health")
  }
}

# Cache validity depends on the input files themselves. A changed file size or
# modification time forces that wave to be reread on the next run.
wave_source_signature <- function(wave) {
  modules <- c("cv_r", wave_module_names(wave))
  paths <- vapply(modules, function(module) share_module_path(wave, module), character(1))
  info <- file.info(paths)
  data.frame(
    module = modules,
    path = unname(paths),
    exists = file.exists(paths),
    size = as.numeric(info$size),
    mtime = as.numeric(info$mtime),
    stringsAsFactors = FALSE
  )
}

# Import a single module with column selection to reduce memory use. The optional
# ID semi-join limits module rows to respondents already retained from coverscreen.
read_share_module <- function(wave, module, eligible_ids = NULL) {
  file_path <- share_module_path(wave, module)

  if (!file.exists(file_path)) {
    warning("Missing SHARE file: ", file_path, call. = FALSE)
    return(NULL)
  }

  requested_vars <- unique(c("mergeid", get_module_vars(module, wave)))
  data <- haven::read_dta(
    file_path,
    col_select = tidyselect::any_of(requested_vars)
  )

  if (!"mergeid" %in% names(data)) {
    stop("mergeid is missing from wave ", wave, ", module ", module)
  }

  missing_vars <- setdiff(requested_vars, names(data))
  if (length(missing_vars) > 0L) {
    warning(
      "Wave ", wave, ", module ", module, " is missing: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  if (anyDuplicated(data$mergeid)) {
    stop("Duplicate mergeid values in wave ", wave, ", module ", module)
  }

  if (module == "gv_weights") {
    names(data) <- sub("_w[0-9]+(_main)?$", "", names(data))
  }

  if (!is.null(eligible_ids)) {
    data <- dplyr::semi_join(data, eligible_ids, by = "mergeid")
  }

  data
}

# Add a module without allowing duplicate column names to overwrite fields from
# an earlier source; `mergeid` is the respondent-wave join key throughout.
merge_share_module <- function(x, y) {
  if (is.null(y)) return(x)

  duplicate_vars <- intersect(setdiff(names(y), "mergeid"), names(x))
  if (length(duplicate_vars) > 0L) {
    y <- dplyr::select(y, -dplyr::all_of(duplicate_vars))
  }

  dplyr::left_join(x, y, by = "mergeid")
}

# Apply the country and age eligibility rules once using coverscreen, then read
# only eligible respondents from each module. Keeping this step wave-local means
# the large source files are filtered before they are combined across waves.
read_share_wave <- function(wave) {
  message("Reading SHARE wave ", wave)

  wave_data <- read_share_module(wave, "cv_r")
  if (is.null(wave_data)) {
    stop("The coverscreen file is required for wave ", wave)
  }

  wave_data <- wave_data %>%
    dplyr::filter(
      as.numeric(country) %in% SHARE_COUNTRY_CODES,
      !is.na(age_int),
      as.numeric(age_int) >= MINIMUM_AGE
    )

  eligible_ids <- dplyr::distinct(wave_data, mergeid)

  # Wave 7 is retained as a source of future healthcare outcomes. It has no
  # usable IC predictor information in this project.
  for (module in wave_module_names(wave)) {
    module_data <- read_share_module(wave, module, eligible_ids)
    wave_data <- merge_share_module(wave_data, module_data)
  }

  wave_data$wave <- as.integer(wave)
  wave_data
}

# Reuse a completed, edited wave only when all source-module signatures and the
# analysis specification still match. A stopped import can therefore resume at
# the first wave that has not been cached successfully.
load_or_read_share_wave <- function(wave) {
  cache_file <- file.path(WAVE_CACHE_DIR, paste0("wave_", wave, ".rds"))
  source_signature <- wave_source_signature(wave)
  cached <- if (file.exists(cache_file)) {
    tryCatch(readRDS(cache_file), error = function(e) NULL)
  } else {
    NULL
  }
  if (!is.null(cached) &&
      identical(cached$specification_id, ANALYSIS_SPECIFICATION_ID) &&
      identical(cached$wave, as.integer(wave)) &&
      identical(cached$source_signature, source_signature)) {
    message("Reusing edited source wave ", wave)
    return(cached$data)
  }

  wave_data <- read_share_wave(wave)
  saveRDS_atomic(
    list(
      wave = as.integer(wave),
      data = wave_data,
      source_signature = source_signature,
      specification_id = ANALYSIS_SPECIFICATION_ID
    ),
    cache_file
  )
  wave_data
}

# ---- 1.3 Read and combine the selected waves ----
# Combine the waves and convert labelled values to plain numeric values. SHARE
# uses negative numeric codes for refusals, don't know and other non-response;
# convert those codes to NA before any measure or outcome is constructed.
SHARE_Raw_Data <- purrr::map_dfr(SHARE_WAVES, load_or_read_share_wave) %>%
  dplyr::arrange(mergeid, wave) %>%
  dplyr::mutate(
    dplyr::across(
      where(haven::is.labelled),
      haven::zap_labels
    ),
    dplyr::across(
      where(is.numeric),
      ~ dplyr::if_else(.x < 0, NA_real_, as.numeric(.x))
    )
  )

# ---- 1.4 Rename fields and define shared recodes ----
# Give source variables stable, descriptive names before recoding. Keeping this
# map explicit makes the later measure definitions readable and limits the
# analysis panel to the variables that actually flow into later segments.
rename_map <- c(
  age_int = "AgeAtInterview",
  cciw = "WgtCalibrIndividual",
  isced1997_r = "EducationCode",
  hc012_ = "HospInd",
  hc014_ = "HospNights",
  hc113_ = "HealthInsuranceSup",
  hc602_ = "DoctorNurseContacts",
  hc127d1 = "HomePersonalCareInd",
  hc033_ = "HomePersonalCareWeeks",
  hc127d2 = "HomeDomesticCareInd",
  hc035_ = "HomeDomesticCareWeeks",
  hc127d3 = "MealsOnWheelsInd",
  hc037_ = "MealsOnWheelsWeeks",
  hc888_ = "Hosp1Planned",
  hc890_ = "HospMultPlanned",
  ph003_ = "HealthSR",
  ph043_ = "SightDistant",
  ph044_ = "SightNear",
  ph046_ = "Hearing",
  ph004_ = "FI_LongTermIllness",
  ph048d1 = "Mob_Walk100m",
  ph048d2 = "Mob_Sit2hr",
  ph048d3 = "Mob_Chair",
  ph048d4 = "Mob_StairSvrl",
  ph048d5 = "Mob_StairOne",
  ph048d6 = "Mob_StpKnlCrch",
  ph048d7 = "Mob_ArmsHigh",
  ph048d8 = "Mob_PullPushLarge",
  ph048d9 = "Mob_LiftCarryWgt",
  ph048d10 = "Mob_CoinTable",
  ph049d1 = "FI_Dressing",
  ph049d2 = "FI_WalkRoom",
  ph049d3 = "FI_Bathing",
  ph049d4 = "FI_Eating",
  ph049d5 = "FI_Bed",
  ph049d6 = "FI_Toilet",
  ph049d8 = "FI_HotMeal",
  ph049d9 = "FI_Shopping",
  ph049d11 = "FI_Medications",
  ph049d12 = "FI_HouseGarden",
  ph049d13 = "FI_ManagingMoney",
  ph006d1 = "MM_HeartAtt",
  ph006d2 = "MM_HBPressure",
  ph006d3 = "MM_HBCholesterol",
  ph006d4 = "MM_Stroke",
  ph006d5 = "MM_Diabetes",
  ph006d6 = "MM_Lung",
  ph006d8 = "MM_ArthritisEarly",
  ph006d10 = "MM_Cancer",
  ph006d11 = "MM_StomachUlcer",
  ph006d12 = "MM_Parkinson",
  ph006d13 = "MM_Cataracts",
  ph006d14 = "MM_HipFemoralFracture",
  ph006d19 = "MM_ArthritisRh",
  ph006d20 = "MM_ArthritisOst",
  ph010d7 = "FI_FallingEarly",
  ph010d8 = "FI_FearFallingEarly",
  ph010d9 = "FI_DizzinessEarly",
  ph089d1 = "FI_FallingLate",
  ph089d2 = "FI_FearFallingLate",
  ph089d3 = "FI_DizzinessLate",
  ph011d1 = "Drug_Cholesterol",
  ph011d2 = "Drug_BldPress",
  ph011d3 = "Drug_Coronary",
  ph011d4 = "Drug_HeartOth",
  ph011d6 = "Drug_Diabetes",
  ph011d7 = "Drug_JointPain",
  ph011d8 = "Drug_OthPain",
  ph011d9 = "Drug_Sleep",
  ph011d10 = "Drug_DepAnxiety",
  ph011d11 = "Drug_Osteoporosis_D11",
  ph011d12 = "Drug_Osteoporosis_D12",
  ph011d13 = "Drug_Stomach",
  ph011d14 = "Drug_Bronchitis",
  ph011dot = "Drug_Other",
  bmi = "FI_BMI",
  maxgrip = "GripStr",
  phactiv = "FI_PhysicalActivity",
  cf008tot = "RecallShort",
  cf016tot = "RecallDelay",
  cf010_ = "VerbFluency",
  mh002_ = "Depression",
  mh003_ = "Pessimism",
  mh004_ = "Suicidality",
  mh005_ = "Guilt",
  mh006_ = "Guilt2",
  mh007_ = "Sleep",
  mh008_ = "Interest",
  mh009_ = "Interest2",
  mh010_ = "Irritability",
  mh011_ = "Appetite",
  mh012_ = "Appetite2",
  mh013_ = "FatigueMental",
  mh014_ = "CncntrtnEntertain",
  mh015_ = "CncntrtnRead",
  mh016_ = "Enjoyment",
  mh017_ = "Tearfulness"
)

present_map <- intersect(names(rename_map), names(SHARE_Raw_Data))
SHARE_Raw_Data <- dplyr::rename_with(
  SHARE_Raw_Data,
  ~ unname(rename_map[.x]),
  dplyr::all_of(present_map)
)

# SHARE yes/no fields use 1 for yes and either 0 or 5 for no in the retained
# modules. Other codes, including unresolved responses, remain missing.
recode_yes_no <- function(x) {
  x <- as.numeric(x)
  dplyr::case_when(
    x == 1 ~ 1,
    x == 0 | x == 5 ~ 0,
    TRUE ~ NA_real_
  )
}

# Reverse binary symptom items so that 1 consistently means the favourable
# response before subdomains are combined for the IC indicators.
recode_problem_to_good <- function(x) {
  x <- as.numeric(x)
  dplyr::case_when(
    x == 1 ~ 0,
    x == 0 | x == 5 ~ 1,
    TRUE ~ NA_real_
  )
}

# Several EURO-D items use different no/yes codes in wave 5 than in other waves.
# Harmonise them to a binary favourable-response scale, preserving unknown codes.
recode_eurod_12_15 <- function(x, wave) {
  x <- as.numeric(x)
  dplyr::case_when(
    x == 1 ~ 0,
    wave == 5 & x == 5 ~ 1,
    wave != 5 & x == 2 ~ 1,
    TRUE ~ NA_real_
  )
}

# ---- 1.5 Harmonise health and healthcare items ----
# Keep the 12-condition set used for the multimorbidity count and the medication
# list used for the prescription count. These names are reused in segment 2.
MM_COMPONENTS <- c(
  "MM_HeartAtt", "MM_Stroke", "MM_Lung", "MM_Arthritis",
  "MM_StomachUlcer", "MM_Diabetes", "MM_Cancer", "MM_HBPressure",
  "MM_HBCholesterol", "MM_Parkinson", "MM_Cataracts",
  "MM_HipFemoralFracture"
)

DRUG_COMPONENTS <- c(
  "Drug_Cholesterol", "Drug_BldPress", "Drug_Coronary", "Drug_HeartOth",
  "Drug_Diabetes", "Drug_JointPain", "Drug_OthPain", "Drug_Sleep",
  "Drug_DepAnxiety", "Drug_Osteoporosis", "Drug_Stomach",
  "Drug_Bronchitis", "Drug_Other"
)

# Harmonise each source field to analysis coding. In particular, an explicit
# healthcare non-use response implies a zero count, whereas an unobserved
# healthcare field before that service was introduced remains unavailable.
# Wave 6 is the first wave with doctor/nurse contacts; wave 7 is the first with
# the home-care and meals outcomes, so earlier waves are set to NA for those.
SHARE_Raw_Data <- SHARE_Raw_Data %>%
  dplyr::mutate(
    country = as.integer(country),
    AgeAtInterview = as.numeric(AgeAtInterview),
    WgtCalibrIndividual = as.numeric(WgtCalibrIndividual),
    EducationCode = as.numeric(EducationCode),
    Education_Group = dplyr::case_when(
      EducationCode %in% 0:2 ~ "Low",
      EducationCode %in% 3:4 ~ "Medium",
      EducationCode %in% 5:6 ~ "High",
      TRUE ~ NA_character_
    ),
    Education_Group = factor(Education_Group, levels = c("Low", "Medium", "High")),
    gender = as.numeric(gender),
    gender_factor = factor(gender, levels = c(1, 2), labels = c("Male", "Female")),
    country_factor = factor(
      country,
      levels = SHARE_COUNTRY_CODES,
      labels = c(
        "Austria", "Germany", "Sweden", "Spain", "Italy", "France",
        "Denmark", "Switzerland", "Belgium", "Czech Republic"
      )
    ),
    HospInd = recode_yes_no(HospInd),
    HealthInsuranceSup = recode_yes_no(HealthInsuranceSup),
    HospNights = dplyr::case_when(
      HospInd == 0 ~ 0,
      TRUE ~ as.numeric(HospNights)
    ),
    DoctorNurseContacts = dplyr::case_when(
      wave < 6 ~ NA_real_,
      wave >= 6 & is.na(DoctorNurseContacts) ~ 0,
      TRUE ~ as.numeric(DoctorNurseContacts)
    ),
    HomePersonalCareInd = dplyr::case_when(
      wave < 7 ~ NA_real_,
      wave >= 7 & is.na(HomePersonalCareInd) ~ 0,
      TRUE ~ recode_yes_no(HomePersonalCareInd)
    ),
    HomeDomesticCareInd = dplyr::case_when(
      wave < 7 ~ NA_real_,
      wave >= 7 & is.na(HomeDomesticCareInd) ~ 0,
      TRUE ~ recode_yes_no(HomeDomesticCareInd)
    ),
    MealsOnWheelsInd = dplyr::case_when(
      wave < 7 ~ NA_real_,
      wave >= 7 & is.na(MealsOnWheelsInd) ~ 0,
      TRUE ~ recode_yes_no(MealsOnWheelsInd)
    ),
    HomePersonalCareWeeks = dplyr::case_when(
      wave < 7 ~ NA_real_, HomePersonalCareInd == 0 ~ 0,
      TRUE ~ as.numeric(HomePersonalCareWeeks)
    ),
    HomeDomesticCareWeeks = dplyr::case_when(
      wave < 7 ~ NA_real_, HomeDomesticCareInd == 0 ~ 0,
      TRUE ~ as.numeric(HomeDomesticCareWeeks)
    ),
    MealsOnWheelsWeeks = dplyr::case_when(
      wave < 7 ~ NA_real_, MealsOnWheelsInd == 0 ~ 0,
      TRUE ~ as.numeric(MealsOnWheelsWeeks)
    ),
    dplyr::across(
      dplyr::all_of(c(
        "MM_HeartAtt", "MM_HBPressure", "MM_HBCholesterol", "MM_Stroke",
        "MM_Diabetes", "MM_Lung", "MM_Cancer", "MM_StomachUlcer",
        "MM_Parkinson", "MM_Cataracts", "MM_HipFemoralFracture",
        "MM_ArthritisEarly", "MM_ArthritisRh", "MM_ArthritisOst"
      )),
      recode_yes_no
    ),
    # Arthritis is a single condition in earlier waves and split into rheumatoid
    # and osteoarthritis later; collapse the later fields to the same indicator.
    MM_Arthritis = dplyr::case_when(
      wave <= 4 ~ MM_ArthritisEarly,
      wave >= 5 ~ pmin(MM_ArthritisRh + MM_ArthritisOst, 1),
      TRUE ~ NA_real_
    ),
    dplyr::across(
      dplyr::all_of(c(
        "Drug_Cholesterol", "Drug_BldPress", "Drug_Coronary", "Drug_HeartOth",
        "Drug_Diabetes", "Drug_JointPain", "Drug_OthPain", "Drug_Sleep",
        "Drug_DepAnxiety", "Drug_Osteoporosis_D11", "Drug_Osteoporosis_D12",
        "Drug_Stomach", "Drug_Bronchitis", "Drug_Other"
      )),
      recode_yes_no
    ),
    Drug_Osteoporosis = dplyr::case_when(
      wave %in% c(1, 2, 4) &
        (Drug_Osteoporosis_D11 == 1 | Drug_Osteoporosis_D12 == 1) ~ 1,
      wave %in% c(1, 2, 4) &
        Drug_Osteoporosis_D11 == 0 & Drug_Osteoporosis_D12 == 0 ~ 0,
      wave >= 5 ~ Drug_Osteoporosis_D11,
      TRUE ~ NA_real_
    ),
    # Require all listed drug categories before summing. A partially observed
    # medication list cannot be interpreted as a complete count.
    PrescDrugCount = dplyr::if_else(
      dplyr::if_any(dplyr::all_of(DRUG_COMPONENTS), is.na),
      NA_real_,
      rowSums(dplyr::across(dplyr::all_of(DRUG_COMPONENTS)))
    ),
    dplyr::across(
      dplyr::all_of(c(
        "Mob_Walk100m", "Mob_Sit2hr", "Mob_Chair", "Mob_StairSvrl",
        "Mob_StairOne", "Mob_StpKnlCrch", "Mob_ArmsHigh",
        "Mob_PullPushLarge", "Mob_LiftCarryWgt", "Mob_CoinTable"
      )),
      ~ dplyr::case_when(.x == 0 ~ 1, .x == 1 ~ 0, TRUE ~ NA_real_)
    ),
    dplyr::across(
      dplyr::all_of(c(
        "FI_Dressing", "FI_WalkRoom", "FI_Bathing", "FI_Eating", "FI_Bed",
        "FI_Toilet", "FI_HotMeal", "FI_Shopping", "FI_Medications",
        "FI_HouseGarden", "FI_ManagingMoney", "FI_LongTermIllness",
        "FI_FallingEarly", "FI_FearFallingEarly", "FI_DizzinessEarly",
        "FI_FallingLate", "FI_FearFallingLate", "FI_DizzinessLate"
      )),
      recode_yes_no
    ),
    # Orient health, sensory and mental-health responses so that larger values
    # represent better function for IC indicators and/or lower deficit burden.
    HealthSR = dplyr::if_else(
      HealthSR %in% 1:5, 5 - as.numeric(HealthSR), NA_real_
    ),
    Hearing = dplyr::if_else(
      Hearing %in% 1:5, 5 - as.numeric(Hearing), NA_real_
    ),
    SightDistant = dplyr::case_when(
      SightDistant == 1 ~ 4, SightDistant == 2 ~ 3,
      SightDistant == 3 ~ 2, SightDistant == 4 ~ 1,
      SightDistant %in% c(5, 6) ~ 0, TRUE ~ NA_real_
    ),
    SightNear = dplyr::case_when(
      SightNear == 1 ~ 4, SightNear == 2 ~ 3,
      SightNear == 3 ~ 2, SightNear == 4 ~ 1,
      SightNear %in% c(5, 6) ~ 0, TRUE ~ NA_real_
    ),
    Depression = recode_problem_to_good(Depression),
    Irritability = recode_problem_to_good(Irritability),
    FatigueMental = recode_problem_to_good(FatigueMental),
    Tearfulness = recode_problem_to_good(Tearfulness),
    Suicidality = recode_eurod_12_15(Suicidality, wave),
    Sleep = recode_eurod_12_15(Sleep, wave),
    CncntrtnEntertain = recode_eurod_12_15(CncntrtnEntertain, wave),
    CncntrtnRead = recode_eurod_12_15(CncntrtnRead, wave),
    Enjoyment = recode_eurod_12_15(Enjoyment, wave),
    Pessimism = dplyr::case_when(
      Pessimism == 1 ~ 1,
      wave == 5 & Pessimism == 5 ~ 0,
      wave != 5 & Pessimism == 2 ~ 0,
      TRUE ~ NA_real_
    ),
    # Some multi-part EURO-D questions use follow-up items to distinguish the
    # severity category. Wave 5 uses different response codes, handled explicitly.
    Interest = dplyr::case_when(
      Interest == 1 ~ 0,
      wave != 5 & Interest == 2 ~ 1,
      wave != 5 & Interest == 3 & Interest2 == 1 ~ 1,
      wave != 5 & Interest == 3 & Interest2 == 5 ~ 0,
      wave == 5 & Interest == 5 ~ 1,
      wave == 5 & Interest == 9 & Interest2 == 1 ~ 1,
      wave == 5 & Interest == 9 & Interest2 == 5 ~ 0,
      TRUE ~ NA_real_
    ),
    Guilt = dplyr::case_when(
      Guilt == 1 ~ 0,
      wave != 5 & Guilt == 2 ~ 1,
      wave != 5 & Guilt == 3 & Guilt2 == 1 ~ 0,
      wave != 5 & Guilt == 3 & Guilt2 == 2 ~ 1,
      wave == 5 & Guilt == 5 ~ 1,
      wave == 5 & Guilt == 9 & Guilt2 == 1 ~ 0,
      wave == 5 & Guilt == 9 & Guilt2 == 5 ~ 1,
      TRUE ~ NA_real_
    ),
    Appetite = dplyr::case_when(
      Appetite == 1 ~ 0,
      wave != 5 & Appetite == 2 ~ 1,
      wave != 5 & Appetite == 3 & Appetite2 == 1 ~ 0,
      wave != 5 & Appetite == 3 & Appetite2 %in% c(2, 3) ~ 1,
      wave == 5 & Appetite == 5 ~ 1,
      wave == 5 & Appetite == 9 & Appetite2 == 1 ~ 0,
      wave == 5 & Appetite == 9 & Appetite2 %in% c(2, 3) ~ 1,
      TRUE ~ NA_real_
    ),
    Concentration = dplyr::case_when(
      CncntrtnEntertain == 1 | CncntrtnRead == 1 ~ 1,
      CncntrtnEntertain == 0 & CncntrtnRead == 0 ~ 0,
      is.na(CncntrtnEntertain) & is.na(CncntrtnRead) ~ NA_real_,
      TRUE ~ 0
    ),
    BMI = as.numeric(FI_BMI),
    GripStr = as.numeric(GripStr),
    FI_PhysicalActivity = as.numeric(FI_PhysicalActivity),
    orienti = as.numeric(orienti),
    RecallShort = as.numeric(RecallShort),
    RecallDelay = as.numeric(RecallDelay),
    VerbFluency = as.numeric(VerbFluency)
  )

# ---- 1.6 Build IC indicators and select retained fields ----
# These 15 indicators are the inputs to the bifactor CFA in segment 2. Their
# component scores are assembled below using the selected SHARE item definitions.
IC_INDICATOR_VARS <- c(
  "AffectSuffering", "Motivation", "Suicidality", "VerbFluency",
  "RecallDelay", "RecallShort", "orienti", "SightDistant", "SightNear",
  "Hearing", "Mobility", "LowerExtremity", "UpperExtremity",
  "GripStr", "FatigueMental"
)

# Form the four summed subdomain indicators required by the IC model: mobility,
# lower and upper extremity function, affect/suffering, and motivation.
SHARE_Raw_Data <- SHARE_Raw_Data %>%
  dplyr::mutate(
    Mobility = rowSums(dplyr::across(c(Mob_Walk100m, Mob_StairOne, Mob_StairSvrl))),
    LowerExtremity = rowSums(dplyr::across(c(Mob_Sit2hr, Mob_Chair, Mob_StpKnlCrch))),
    UpperExtremity = rowSums(
      dplyr::across(c(Mob_ArmsHigh, Mob_PullPushLarge, Mob_LiftCarryWgt, Mob_CoinTable))
    ),
    AffectSuffering = rowSums(
      dplyr::across(c(Depression, Guilt, Sleep, Irritability, Tearfulness))
    ),
    Motivation = rowSums(
      dplyr::across(c(Pessimism, Interest, Concentration, Enjoyment, Appetite))
    )
  )

# Drop raw columns that are no longer used. Keep source items needed to construct
# the 37-item FI, as well as outcomes and covariates needed in later segments.
RETAIN_VARS <- unique(c(
  "mergeid", "wave", "country", "country_factor", "gender", "gender_factor",
  "AgeAtInterview", "Education_Group", "WgtCalibrIndividual",
  "HealthInsuranceSup", "HospInd", "HospNights", "Hosp1Planned", "HospMultPlanned",
  "DoctorNurseContacts", "HomePersonalCareInd", "HomePersonalCareWeeks",
  "HomeDomesticCareInd", "HomeDomesticCareWeeks", "MealsOnWheelsInd",
  "MealsOnWheelsWeeks", "PrescDrugCount", IC_INDICATOR_VARS, MM_COMPONENTS,
  "FI_BMI", "FI_PhysicalActivity", "FI_LongTermIllness", "FI_Dressing",
  "FI_WalkRoom", "FI_Bathing", "FI_Eating", "FI_Bed", "FI_Toilet",
  "FI_HotMeal", "FI_Shopping", "FI_Medications", "FI_HouseGarden",
  "FI_ManagingMoney", "FI_FallingEarly", "FI_FearFallingEarly",
  "FI_DizzinessEarly", "FI_FallingLate", "FI_FearFallingLate",
  "FI_DizzinessLate", "HealthSR", "FatigueMental", "Depression",
  "Pessimism", "Enjoyment", "Appetite",
  "RecallShort", "RecallDelay", "orienti", "SightDistant", "SightNear",
  "Hearing", "Mobility", "LowerExtremity", "UpperExtremity",
  "Mob_Walk100m", "Mob_Sit2hr", "Mob_Chair", "Mob_StairSvrl",
  "Mob_StairOne", "Mob_StpKnlCrch", "Mob_ArmsHigh", "Mob_PullPushLarge",
  "Mob_LiftCarryWgt", "Mob_CoinTable"
))

# ---- 1.7 Save the edited panel and import summaries ----
# Segment 2 creates IC, frailty and multimorbidity measures. This saved panel is
# the handoff between ingestion and analysis; healthcare outcomes and demographic
# fields remain here so missing predictors do not erase usable outcome records.
SHARE_Analysis_Panel <- SHARE_Raw_Data %>%
  dplyr::select(dplyr::any_of(RETAIN_VARS))

# Save the panel and an import coverage table so segment 1 can be rerun alone and
# later segments can load its completed output without repeating the SHARE import.
saveRDS_atomic(
  SHARE_Analysis_Panel,
  file.path(INTERMEDIATE_DIR, "01_edited_panel.rds"),
  skip_if_unchanged = TRUE
)

Ingestion_Counts <- SHARE_Analysis_Panel %>%
  dplyr::group_by(wave, country_factor) %>%
  dplyr::summarise(
    Observations = dplyr::n(),
    Individuals = dplyr::n_distinct(mergeid),
    .groups = "drop"
  )

saveRDS_atomic(Ingestion_Counts, file.path(INTERMEDIATE_DIR, "01_ingestion_counts.rds"))

write.csv(
  Ingestion_Counts,
  file.path(OUTPUT_DIR, "01_ingestion_counts.csv"),
  row.names = FALSE
)

message(
  "Edited panel saved: ", nrow(SHARE_Analysis_Panel),
  " observations from ", dplyr::n_distinct(SHARE_Analysis_Panel$mergeid),
  " individuals."
)
