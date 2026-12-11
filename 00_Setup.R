# 0. Shared setup for every segment.
# Set the R working directory to the folder containing these scripts before
# sourcing any segment. `getwd()` is then the project folder used for final
# tables and graphs.

# ---- 0.1 Project and data paths ----
PROJECT_DIR <- getwd()

OUTPUT_DIR <- file.path(PROJECT_DIR, "Outputs")

# This is the only machine-specific path in the setup. Edit this one value if
# the SHARE extraction is moved to another computer or folder.
SHARE_DATA_DIR <- "C:/Users/z5650036/Documents/Data & Outputs/SHARE Release 9.0.0/Extracted data"

# Derived panels, caches, model fits, fold maps and bootstrap checkpoints can
# contain row-level health/outcome information or fitted respondent effects.
# Keep these files under the SHARE data location so they can be managed under
# the same data-storage and privacy arrangements as the source data. Final
# report tables and graphs are written to the project's separate `Outputs` folder.
INTERMEDIATE_DIR <- file.path(SHARE_DATA_DIR, "Project_1_Intermediate")
MODEL_DIR <- file.path(INTERMEDIATE_DIR, "models")
PLOT_DIR <- file.path(OUTPUT_DIR, "graphs")

# ---- 0.2 Output folders ----
if (!dir.exists(SHARE_DATA_DIR)) {
  stop("SHARE_DATA_DIR does not exist; check the single manual path in 00_Setup.R: ", SHARE_DATA_DIR)
}

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INTERMEDIATE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 0.3 Package checks ----
# Check for all packages used anywhere in the numbered scripts before a long
# import or model run begins. Namespaces are used below to make dependencies
# visible at the point of use; only the dplyr pipe and `where()` are attached.
REQUIRED_PACKAGES <- c(
  "haven", "dplyr", "tidyr", "purrr", "tibble", "tidyselect",
  "lavaan", "lme4", "glmmTMB", "ggplot2"
)

MISSING_PACKAGES <- REQUIRED_PACKAGES[
  !vapply(
    REQUIRED_PACKAGES,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(MISSING_PACKAGES) > 0) {
  stop(
    "Install these packages before running the project: ",
    paste(MISSING_PACKAGES, collapse = ", ")
  )
}

# The scripts use explicit namespaces except for dplyr's pipe and `where()`.
suppressPackageStartupMessages(library(dplyr))

# ---- 0.4 Shared analysis settings ----
# Shared analysis settings. Wave 3 is omitted because the variables needed for
# the health measures are not available; wave 7 is kept for future outcomes,
# but segment 3 removes it from predictor rows because IC predictors are absent.
# All six outcomes and the three lag lengths are retained across model segments.
SHARE_WAVES <- c(1L, 2L, 4L, 5L, 6L, 7L, 8L, 9L)
SHARE_COUNTRY_CODES <- c(11L, 12L, 13L, 15L, 16L, 17L, 18L, 20L, 23L, 28L)
MINIMUM_AGE <- 50
PREDICTION_LAGS <- c(1L, 3L, 5L)
N_CV_FOLDS <- 10L
BOOTSTRAP_REPLICATES <- 2000L
N_THREADS <- 8L
RANDOM_SEED <- 123L
RNG_KIND <- c("Mersenne-Twister", "Inversion", "Rejection")
BOOTSTRAP_CHECKPOINT_INTERVAL <- 50L

# ---- 0.5 Reproducibility and checkpoint helpers ----
# Reset both the RNG algorithm and seed, so a fit gives the same stochastic
# starting point when resumed after an R session has ended.
set_project_seed <- function(seed) {
  RNGkind(
    kind = RNG_KIND[[1]],
    normal.kind = RNG_KIND[[2]],
    sample.kind = RNG_KIND[[3]]
  )
  set.seed(seed)
  invisible(.Random.seed)
}

# Derive a deterministic seed from a task key (for example, validation, fold,
# outcome and component). Separate tasks therefore do not depend on loop order.
stable_seed <- function(...) {
  key_values <- utf8ToInt(paste(..., collapse = "::"))
  as.integer(
    (sum(as.double(key_values) * seq_along(key_values)) + as.double(RANDOM_SEED)) %%
      (.Machine$integer.max - 1)
  ) + 1L
}

# Restore the exact RNG state saved with an interrupted/resumable operation.
restore_project_rng <- function(rng_kind, rng_state) {
  do.call(RNGkind, as.list(unname(rng_kind)))
  assign(".Random.seed", rng_state, envir = .GlobalEnv)
  invisible(rng_state)
}

# Write RDS outputs through a temporary file in the destination directory.
# This avoids leaving a half-written cache if R stops during a save; the optional
# hash check also avoids rewriting an unchanged, potentially large object.
saveRDS_atomic <- function(object, file, compress = TRUE, skip_if_unchanged = FALSE) {
  directory <- dirname(file)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  temporary_file <- tempfile(
    pattern = paste0(".", basename(file), ".tmp-"),
    tmpdir = directory
  )
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(object, temporary_file, compress = compress)

  if (isTRUE(skip_if_unchanged) && file.exists(file)) {
    hashes <- unname(tools::md5sum(c(temporary_file, file)))
    if (identical(hashes[[1]], hashes[[2]])) return(invisible(file))
  }

  if (!file.rename(temporary_file, file)) {
    backup_file <- tempfile(
      pattern = paste0(".", basename(file), ".backup-"),
      tmpdir = directory
    )
    had_existing_file <- file.exists(file)
    if (had_existing_file && !file.rename(file, backup_file)) {
      stop("Could not replace saved RDS file: ", file, call. = FALSE)
    }
    if (!file.rename(temporary_file, file)) {
      if (had_existing_file) file.rename(backup_file, file)
      stop("Could not finish writing saved RDS file: ", file, call. = FALSE)
    }
    if (had_existing_file) unlink(backup_file)
  }
  invisible(file)
}

# Increment this whenever a substantive analysis decision changes. Cached models
# and predictions include the identifier and are reused only for this specification.
ANALYSIS_SPECIFICATION_ID <- "project1_refactor_v2"
OOS_RUN_MODE <- "auto" # auto, reuse, or fit

# ---- 0.6 Outcome and model definitions ----
# Each outcome has a source for the any-use component and a source for the
# positive-count component. Some use indicators are explicit yes/no fields;
# for those outcomes, the corresponding count can fill an indicator missing at
# the same record. Prescription count itself defines use as count > 0.
OUTCOME_SPECS <- tibble::tibble(
  Outcome = c(
    "Hospital", "Prescription", "DoctorNurse", "HomePersonalCare",
    "HomeDomesticCare", "MealsOnWheels"
  ),
  Zero_Source = c(
    "HospInd", "PrescDrugCount", "DoctorNurseContacts",
    "HomePersonalCareInd", "HomeDomesticCareInd", "MealsOnWheelsInd"
  ),
  Positive_Source = c(
    "HospNights", "PrescDrugCount", "DoctorNurseContacts",
    "HomePersonalCareWeeks", "HomeDomesticCareWeeks", "MealsOnWheelsWeeks"
  ),
  Zero_Is_Indicator = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE)
)

MODEL_TYPES <- c("Baseline", "IC", "Frailty", "Multimorbidity")

# ---- 0.7 Save the run configuration ----
# Save the settings used for this run beside all downstream outputs. This file
# documents the configuration and makes it easy to confirm the project paths,
# validation settings, RNG setup and outcome definitions later.
saveRDS_atomic(
  list(
    project_dir = PROJECT_DIR,
    share_data_dir = SHARE_DATA_DIR,
    output_dir = OUTPUT_DIR,
    waves = SHARE_WAVES,
    country_codes = SHARE_COUNTRY_CODES,
    minimum_age = MINIMUM_AGE,
    prediction_lags = PREDICTION_LAGS,
    cv_folds = N_CV_FOLDS,
    bootstrap_replicates = BOOTSTRAP_REPLICATES,
    threads = N_THREADS,
    random_seed = RANDOM_SEED,
    rng_kind = RNG_KIND,
    bootstrap_checkpoint_interval = BOOTSTRAP_CHECKPOINT_INTERVAL,
    oos_run_mode = OOS_RUN_MODE,
    outcomes = OUTCOME_SPECS,
    model_types = MODEL_TYPES,
    specification_id = ANALYSIS_SPECIFICATION_ID
  ),
  file.path(INTERMEDIATE_DIR, "00_setup_config.rds")
)

message("Project paths and shared settings are ready.")
