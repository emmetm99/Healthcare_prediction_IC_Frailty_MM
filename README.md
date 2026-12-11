# Project 1 analysis scripts

The analysis is divided into eight numbered R scripts. Each analysis segment
defines its own settings and functions, loads the saved input it needs, runs that
segment, and saves final tables and graphs under `Outputs/`. Intermediate panels,
row-level predictions, model fits and restart caches are saved under
`SHARE_DATA_DIR/Project_1_Intermediate/`. You can run the pipeline once, then
restart R and run `00_Setup.R` followed by any segment whose saved inputs exist.

## Run the scripts

Set the R working directory to this folder, then run:

```r
source("00_Setup.R")
source("01_Data_Ingestion_Editing.R")
source("02_Health_Measures.R")
source("03_Summaries_and_Model_Data.R")
source("04_Healthcare_Models.R")
source("05_Out_of_Sample_Validation.R")
source("06_Accuracy_Fairness_Bootstrap.R")
source("07_Graphs.R")
```

After the first complete run, a segment can be run on its own after setup, for
example:

```r
source("00_Setup.R")
source("06_Accuracy_Fairness_Bootstrap.R")
```

Segment 0 sets `PROJECT_DIR` to `getwd()` and writes final tables and graphs to
the `Outputs/` folder inside that project directory. `SHARE_DATA_DIR` is the
single manually entered path to the SHARE extraction:
`C:/Users/z5650036/Documents/Data & Outputs/SHARE Release 9.0.0/Extracted data`.
If the data move, edit that one assignment in `00_Setup.R`.

Intermediate files can contain person-level health and outcome information or
fitted respondent effects. They are kept in a `Project_1_Intermediate/` folder
inside `SHARE_DATA_DIR` so they can be managed under the same storage and privacy
arrangements as the source data. Final summary tables and graphs are kept in the
project's `Outputs/` folder.

## Segment map

| Script | Purpose | Saved handoff |
|---|---|---|
| `00_Setup.R` | Project paths, packages, shared settings, and six outcome definitions | `SHARE_DATA_DIR/Project_1_Intermediate/00_setup_config.rds` |
| `01_Data_Ingestion_Editing.R` | Read selected SHARE modules, apply wave/country/age restrictions, recode active variables | `SHARE_DATA_DIR/Project_1_Intermediate/01_wave_cache/` and `01_edited_panel.rds` |
| `02_Health_Measures.R` | Estimate wave-invariant bifactor IC scores; calculate the 37-item frailty index and 12-condition multimorbidity count | `SHARE_DATA_DIR/Project_1_Intermediate/02_cfa_models/` and `02_measures_panel.rds` |
| `03_Summaries_and_Model_Data.R` | Save missingness and descriptive summaries, then create the shared model dataset | `SHARE_DATA_DIR/Project_1_Intermediate/03_model_comparison_data.rds` |
| `04_Healthcare_Models.R` | Fit in-sample two-part healthcare models for all outcomes, lags, and health measures | `SHARE_DATA_DIR/Project_1_Intermediate/models/non_oos/` and `04_non_oos_model_outputs.rds` |
| `05_Out_of_Sample_Validation.R` | Fit 10-fold CV, temporal, and leave-one-country-out models and save predictions | `SHARE_DATA_DIR/Project_1_Intermediate/models/out_of_sample/`, `05_all_oos_predictions.rds`, and row-level `05_oos_predictions.csv.gz` |
| `06_Accuracy_Fairness_Bootstrap.R` | Calculate predictive and subgroup metrics, disparity ranges, and respondent-cluster bootstrap intervals | `SHARE_DATA_DIR/Project_1_Intermediate/06_accuracy_fairness_outputs.rds` |
| `07_Graphs.R` | Save discrimination, error, calibration, and subgroup-gap plots | `Outputs/graphs/out_of_sample/` |

The dependencies are `00 → 01 → 02 → 03`, then `03 → 04` and `03 → 05`,
followed by `05 → 06 → 07`. Segment 4 is not required to run segments 5–7.
Segment 4 fits age-reference models once on the common sample. Segment 5 fits
them once per distinct training split and reuses them across outcomes and lags
where the split is identical.

## Outcomes and model samples

All six healthcare outcomes are retained:

- Hospitalisation
- Prescription drug count
- Doctor/nurse contacts
- Home personal care
- Home domestic care
- Meals on Wheels

Models use lags of 1, 3, and 5 SHARE waves. The common model object is created
once in segment 3 from non-wave-7 predictor rows with complete values for IC,
frailty, multimorbidity, age, country, gender, education, and a positive survey
weight. Future outcome columns are joined after this restriction and are not
used to form complete cases. Segment 4 and segment 5 then use each outcome's
observed rows separately for the use and positive-count components.

The full analytic panel remains available for missingness and outcome summaries,
including observations with missing predictors. Wave 7 is retained as a source
of future healthcare outcomes but is not used as a current predictor wave because
the project health predictors are unavailable there.

The CV fold map is assigned once per person, stratified by that person's first
observed country, and saved as
`SHARE_DATA_DIR/Project_1_Intermediate/05_individual_cv_fold_map.rds`. Every
observation from the same person therefore stays in the same fold.

The row-level OOS prediction export is also kept in `Project_1_Intermediate/`
because it contains respondent-level information. Aggregate model status,
summary tables, and graphs are written under the project's `Outputs/` folder.

Segment 6 reports survey-weighted AUC as classification discrimination, total
and positive-count errors, hurdle and positive-count log-likelihood, and use and
count calibration bias. Both calibration biases are calculated as predicted
minus observed, so a negative value indicates underprediction. Fairness outputs
report subgroup performance and the highest-minus-lowest subgroup range. The
bootstrap resamples people within country-by-fold for CV, within country for
temporal validation, and within each held-out country for country validation.

## Saved-fit behavior

Run the same segment again after an interruption. Completed SHARE waves are
cached individually; each CFA fit, non-OOS model fit, OOS age-reference fit,
OOS hurdle component model, and complete OOS prediction task is saved as soon as
it finishes. A fit interrupted before its save completes is retried, while the
other completed fits are reused. Writes use a temporary file and then replace
the saved RDS, so an interrupted write does not leave a partial cache.

Bootstrap progress is saved every 50 respondent-cluster replicates for each
validation/outcome/lag cell. If the R process stops inside a chunk, at most that
unfinished chunk is repeated. Completed chunks store the random-number state,
and model fits receive stable seeds from their task keys. Bootstrap cells use a
fixed seed in a stable cell order. The script sets a fixed `RNGkind()` and
`set.seed()` before random work, so resumed results match a continuous run with
the same data, R version, and package versions.

Segment 5 defaults to `OOS_RUN_MODE <- "auto"`: it reuses a saved prediction
task when the task and its component model files are present, reuses completed
component models when a task is incomplete, and fits only missing components.
Set it to `"fit"` to force refitting. Set it to `"reuse"` to require a saved
prediction task for every split. Bootstrap intervals are cached by prediction
content, analysis specification, R version, and replicate count. Increase
`ANALYSIS_SPECIFICATION_ID` whenever an analysis decision changes so outputs
from an earlier specification are not reused. The setup defaults to 2,000
bootstrap replicates and eight threads for `glmmTMB`.
