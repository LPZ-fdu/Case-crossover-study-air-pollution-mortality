# Joint Air-Pollution Mortality Burden in China

Analysis code for the Science Bulletin Short Communication:

**Shifting composition of air pollution short-term mortality burden in China following Clean Air Policy: a doubly robust multipollutant case-crossover analysis**

This repository contains the current analysis workflow. The 11 R scripts correspond to the code supplied with the 2 December 2026 submission materials. Individual-level mortality records are restricted and are not included.

The scripts are organized at the repository root. Place them in `<PROJECT_ROOT>/code/` when using the project structure and run commands below.

## Empirical analysis pipeline

This repository implements the empirical analysis for a national time-stratified case-crossover study of short-term exposure to six ambient air pollutants and cause-specific mortality in China during 2013–2019.

The workflow jointly estimates pollutant-specific mortality-rate parameters using a generalized augmented inverse probability weighting (AIPW) estimator, quantifies the joint multipollutant attributable mortality burden under a common low-exposure reference, allocates the joint burden using exact Shapley decomposition, and estimates mortality changes associated with city-specific exposure differences relative to 2013.

The empirical pipeline was developed for R 3.6.3 and large Linux-based computing environments. The simulation study is maintained as an independent workflow and evaluates estimator performance and double-robustness properties under known data-generating mechanisms.

## 1. Mortality outcomes and exposures

Three mutually exclusive mortality outcomes are analyzed separately:

- Respiratory mortality (`J00_J99`)
- Cardiovascular mortality (`I00_I52`)
- Cerebrovascular mortality (`I60_I69`)

Respiratory mortality is defined using ICD-10 codes J00–J99. Cardiovascular mortality includes I00–I02, I05–I09, I10–I15, I20–I25, I26–I28, and I30–I52. Cerebrovascular mortality includes I60–I69. The cardiovascular definition excludes cerebrovascular diseases, allowing the three outcome categories to be combined without overlapping death records.

Six pollutants are modeled jointly:

- PM2.5
- PM2.5–10
- maximum daily 8-hour average ozone (MDA8 O3)
- NO2
- SO2
- CO

The primary pollutant exposure metric is the moving average of lag 0 through lag 2 (`lag02`). Temperature and relative humidity are represented by moving averages of lag 0 through lag 3 (`lag03`) and modeled using natural cubic splines with 6 and 3 degrees of freedom, respectively. Holiday status is additionally included as a measured time-varying covariate.

PM2.5–10 is calculated from daily PM10 minus PM2.5 before lag averaging. Negative daily differences are truncated at zero in the primary analysis.

## 2. Generalized AIPW estimation

The generalized AIPW estimator is implemented using ordered case–referent comparisons generated from the original time-stratified matched risk sets.

Each case–referent comparison is represented in both orientations. The prospective nuisance component is estimated using a six-pollutant conditional logistic regression model including natural cubic splines for lag03 mean temperature and lag03 relative humidity together with holiday status.

The retrospective nuisance component consists of six separate XGBoost conditional-mean regressions fitted among control-first ordered comparisons. Predictors include ordered meteorological variables, holiday status, calendar information, city, and available spatial information.

Three-fold outer cross-fitting is performed at the original matched-set level. All sampled days and ordered comparisons derived from the same decedent remain in the same fold. Nuisance models used to evaluate a held-out matched set are trained only on matched sets outside that fold.

Pollutants are internally scaled using outcome-specific weighted interquartile ranges. Final coefficients are transformed back to the original concentration scale and reported as relative risks and percentage changes per pollutant IQR.

The generalized AIPW estimating equation is solved jointly for the six pollutant coefficients using a damped Newton algorithm with trust-region safeguards. Three prespecified starting values are evaluated:

- the six-pollutant conditional-logistic coefficient vector;
- the zero vector; and
- one-half of the conditional-logistic coefficient vector.

Material disagreement among admissible converged roots is treated as a numerical failure rather than selecting one solution arbitrarily.

## 3. Model diagnostics

The empirical diagnostic framework evaluates coefficient identification, numerical stability, and out-of-fold nuisance-model performance.

Identification and numerical-stability diagnostics include:

- pollutant-specific residualized conditional-exposure variances;
- minimum eigenvalue and condition number of the empirical conditional-information matrix;
- minimum singular value and condition number of the empirical AIPW Jacobian;
- number of converged starting values;
- solver iterations;
- maximum absolute final estimating-equation score; and
- maximum coefficient disagreement among converged solutions.

Held-out retrospective nuisance-model performance is evaluated using:

- weighted RMSE;
- weighted MAE;
- weighted R2;
- fold-specific R2 range; and
- maximum absolute weighted mean residual.

The prospective nuisance model is evaluated in the held-out folds using the weighted Brier score for fitted case-position probabilities.

These diagnostics provide the manuscript-facing supplementary model-diagnostic results.

## 4. Joint P5 attributable mortality burden

The primary low-exposure reference is the pooled pollutant-specific fifth percentile (P5) estimated from eligible sampled case and referent days across all three mortality outcomes and all study years.

Each original matched set contributes equal total weight to the pooled exposure distribution, with sampled days weighted equally within each matched set. The resulting six P5 concentrations are common to all three mortality outcomes and fixed across calendar years.

For each observed death, pollutant concentrations above the corresponding P5 are shifted to P5, while concentrations at or below P5 retain their observed values. All six pollutants are transformed simultaneously.

The workflow calculates:

- annual joint attributable numbers;
- annual joint attributable fractions;
- pooled 2013–2019 joint attributable numbers; and
- pooled 2013–2019 joint attributable fractions.

Exact Shapley decomposition allocates the joint attributable burden among the six pollutants. All 64 pollutant subsets are enumerated exactly.

The analysis retains pollutant-specific Shapley attributable numbers, attributable fractions, and contribution shares. Signed Shapley contributions are retained, and exact additivity is checked numerically.

## 5. Mortality changes relative to city-specific 2013 exposure levels

A separate analysis evaluates mortality changes associated with city-specific exposure differences relative to 2013.

City-year lag02 pollutant concentrations are constructed from all eligible sampled case and referent days in the matched risk sets. Within each matched set, sampled days are weighted equally and every matched set contributes equal total weight.

Respiratory, cardiovascular, and cerebrovascular matched sets are pooled within each city-year to define a common six-pollutant city-year exposure vector.

For each city and target year during 2014–2019, the target-year exposure vector is contrasted with the corresponding city-specific 2013 exposure vector. Because both the fitted mortality coefficients and the city-year exposure summaries are defined on the lag02 scale, the contrast is applied directly as a common city-year exposure shift.

The generalized AIPW coefficient vector is then used to calculate:

- annual model-based mortality changes;
- cumulative 2014–2019 mortality changes; and
- pollutant-specific contributions obtained through exact Shapley decomposition.

These estimates represent model-based short-term mortality contrasts under the specified sampled-risk-set-based city-year lag02 exposure shift.

Combined results are formed by summing attributable numbers or signed mortality changes across the three mutually exclusive mortality outcomes. Combined attributable fractions are calculated using the corresponding summed mortality count as the denominator.

The combined category represents only the sum of respiratory, cardiovascular, and cerebrovascular mortality and should not be interpreted as all-cause or non-accidental mortality.

## 6. Statistical inference

Primary empirical uncertainty is quantified using 1,000 nonparametric matched-set complete-refit bootstrap replicates.

Within each mortality outcome, original matched sets are sampled with replacement within city-year strata. Every bootstrap copy inherits the outer-fold assignment of its source matched set.

In every bootstrap replicate:

- both nuisance components are refitted;
- the generalized AIPW estimating equation is re-solved;
- the pooled P5 reference is reconstructed;
- city-year exposure summaries are reconstructed;
- city-specific 2013 exposure contrasts are reconstructed; and
- all primary burden and Shapley quantities are recalculated.

The XGBoost hyperparameter configurations selected in the primary analysis are retained during bootstrap resampling, while the XGBoost learners themselves are refitted.

Bootstrap replicate identifiers and random seeds are deterministic.

Percentile confidence intervals are reported when at least 95% of the prespecified bootstrap replicates successfully produce the required results.

Replicate-level checkpoints allow interrupted bootstrap calculations to be continued when the same analysis code and configuration are retained.

## 7. Sensitivity analyses

Six prespecified sensitivity analyses are implemented.

1. **P1 reference:** the pooled first percentile replaces P5 in the low-exposure burden calculation while the primary generalized AIPW coefficient estimates are retained.

2. **Pollutant lag03:** pollutant exposure is represented by the lag 0–3 moving average, meteorological adjustment remains lag03, and the generalized AIPW analysis is fully refitted. A lag03-specific pooled exposure reference is constructed.

3. **Meteorology lag07:** pollutant lag02 is retained while temperature and relative humidity are represented by lag 0–7 moving averages, and the generalized AIPW analysis is fully refitted.

4. **Alternative PM2.5–10 handling:** negative untruncated daily PM2.5–10 differences are treated as invalid observations, complete lag histories are rebuilt, the generalized AIPW analysis is refitted, and a scenario-specific pooled exposure reference is constructed.

5. **XGBoost tuning fraction:** the XGBoost tuning subsample is increased from 10% to 20% of matched sets within each outer training sample, with the remaining primary specifications unchanged.

6. **Flexible structural model:** all six pollutants are represented simultaneously using three fixed natural cubic spline basis functions per pollutant within the generalized AIPW framework. The 18 basis coefficients are estimated jointly, and the six pollutants remain the components of the Shapley decomposition. The P5 joint burden, exact Shapley decomposition, and city-specific 2013 mortality-change calculations are then repeated under the flexible exposure-response model.

Sensitivity point estimates are produced by `07_sensitivity_analysis.R`. Scenario-specific matched-set inference is implemented in `06_bootstrap_inference.R`, as described in Supplementary Note, section G.

## 8. Simulation analysis

The simulation study is maintained as an independent workflow in `08_simulation_analysis.R`.

It compares:

1. conventional six-pollutant conditional logistic regression;
2. an outcome-model-only estimating-equation estimator;
3. an exposure-model-only estimating-equation estimator; and
4. the proposed generalized AIPW estimator.

Four nuisance-model scenarios are considered:

- both nuisance functions correctly specified;
- the prospective nuisance function correctly specified and the retrospective nuisance function misspecified;
- the prospective nuisance function misspecified and the retrospective nuisance function correctly specified; and
- both nuisance functions misspecified.

Additional experiments vary:

- residual multipollutant correlation;
- the number of matched sets; and
- nuisance-function complexity.

The formal design contains 19 unique scenario configurations.

Performance is evaluated for recovery of:

- the six pollutant coefficients;
- the joint P5 attributable fraction;
- six pollutant-specific Shapley burden contributions; and
- numerical convergence.

Each scenario is evaluated using 1,000 independently generated simulated datasets according to the simulation configuration.

Simulation outputs are stored separately from the empirical analysis outputs.

## 9. Code structure

| File | Role |
|---|---|
| `00_config.R` | Central analysis configuration, pollutant definitions, model parameters, bootstrap settings, paths, and reproducibility seeds |
| `01_common_functions.R` | Shared data preparation, weighting, cross-fitting, nuisance-model, AIPW, solver, and quality-control utilities |
| `02_risk_analysis.R` | Outcome-specific generalized AIPW risk estimation and formal model diagnostics |
| `03_shared_reference.R` | Pooled P5/P1 references and pooled city-year sampled-day exposure summaries |
| `04_burden_analysis.R` | Joint P5 burden, exact Shapley decomposition, and mortality changes relative to 2013 |
| `05_combine_burden_results.R` | Combination of the three mutually exclusive outcome-specific burden results |
| `06_bootstrap_inference.R` | Primary matched-set complete-refit bootstrap and percentile confidence intervals |
| `07_sensitivity_analysis.R` | Six prespecified point-estimate sensitivity analyses |
| `08_simulation_analysis.R` | Independent simulation study for estimator-performance evaluation |
| `09_export_paper_results.R` | Manuscript and Supplement result collection and Excel/RDS export |
| `10_empirical_pipeline_formal_run.R` | One-command empirical pipeline runner |

## 10. Required input files and project structure

The source code does not require a user-specific absolute project path to be stored in the public repository.

The project root is supplied using the environment variable:

```text
AIR_POLLUTION_PROJECT_ROOT
```

A typical directory structure is:

```text
<PROJECT_ROOT>/
├── code/
│   ├── 00_config.R
│   ├── 01_common_functions.R
│   ├── 02_risk_analysis.R
│   ├── 03_shared_reference.R
│   ├── 04_burden_analysis.R
│   ├── 05_combine_burden_results.R
│   ├── 06_bootstrap_inference.R
│   ├── 07_sensitivity_analysis.R
│   ├── 08_simulation_analysis.R
│   ├── 09_export_paper_results.R
│   └── 10_empirical_pipeline_formal_run.R
├── data/
│   └── data_clean/
└── result/
```

The empirical analysis expects the following outcome-specific case-crossover datasets:

```text
<PROJECT_ROOT>/data/data_clean/J00_J99.rds
<PROJECT_ROOT>/data/data_clean/I00_I52.rds
<PROJECT_ROOT>/data/data_clean/I60_I69.rds
```

Each input dataset must contain the variables required by the shared data-preparation functions, including:

- matched-set identifier;
- underlying cause-of-death code;
- sampled date;
- case indicator;
- calendar year;
- city;
- residential longitude and latitude;
- holiday indicator;
- pollutant lag histories;
- temperature lag histories; and
- relative-humidity lag histories.

The formal preparation functions verify required fields, outcome definitions, duplicate identifier-date records, complete modeled exposure and covariate values, and matched-set eligibility before model fitting.

The mortality and environmental datasets used in the study are not included in this repository.

## 11. Software requirements

The empirical analysis was developed for R 3.6.3.

Core R packages include:

```text
data.table
survival
splines
xgboost
openxlsx
```

The scripts check required packages before model execution.

Formal result objects retain `sessionInfo()` for computational provenance where implemented.

## 12. Running the empirical pipeline

First define the project root.

For example:

```bash
export AIR_POLLUTION_PROJECT_ROOT="/path/to/project"
```

The default command starts from Stage 1 and executes the complete empirical workflow through Stage 7:

```bash
nohup Rscript "${AIR_POLLUTION_PROJECT_ROOT}/code/10_empirical_pipeline_formal_run.R" \
  > "${AIR_POLLUTION_PROJECT_ROOT}/result/formal_empirical_pipeline.nohup.log" 2>&1 &
```

The pipeline additionally writes:

```text
<PROJECT_ROOT>/result/formal_empirical_pipeline.log
```

Progress can be followed using:

```bash
tail -f "${AIR_POLLUTION_PROJECT_ROOT}/result/formal_empirical_pipeline.nohup.log"
```

The formal empirical workflow contains seven stages:

```text
Stage 1  Generalized AIPW risk analyses and model diagnostics
Stage 2  Shared pooled P5/P1 and city-year exposure reference
Stage 3  Outcome-specific P5 burden, Shapley allocation, and 2013 contrasts
Stage 4  Combined burden across the three mutually exclusive outcomes
Stage 5  1,000-replicate matched-set complete-refit bootstrap
Stage 6  Six prespecified point-estimate sensitivity analyses
Stage 7  Manuscript/Supplement result export and validation
```

## 13. Restarting after interruption

The pipeline can reuse completed outputs and bootstrap replicate checkpoints when an interrupted run is continued using the same analysis code and configuration.

Submitting the same command again allows completed stages and available bootstrap checkpoints to be reused where supported by the pipeline.

An explicit starting stage can be supplied through `START_STAGE`.

For example, Stage 5 begins the primary bootstrap workflow:

```bash
START_STAGE=5 nohup Rscript \
  "${AIR_POLLUTION_PROJECT_ROOT}/code/10_empirical_pipeline_formal_run.R" \
  > "${AIR_POLLUTION_PROJECT_ROOT}/result/formal_empirical_pipeline.nohup.log" 2>&1 &
```

A selected endpoint can be supplied through `STOP_AFTER_STAGE`.

For example:

```bash
STOP_AFTER_STAGE=4 \
Rscript "${AIR_POLLUTION_PROJECT_ROOT}/code/10_empirical_pipeline_formal_run.R"
```

If model specifications, source code, or configuration settings are changed after intermediate outputs have been created, the affected results should be regenerated using the corresponding force option or a clean result directory.

For a completely new formal analysis, an empty result directory ensures that all outputs are generated using the current analysis version.

## 14. Execution controls

The formal runner accepts the following environment variables:

| Variable | Default | Function |
|---|---:|---|
| `START_STAGE` | `1` | First pipeline stage to evaluate |
| `STOP_AFTER_STAGE` | `7` | Last pipeline stage to evaluate |
| `FORCE_MAIN` | `0` | Rebuild primary risk, shared-reference, and burden outputs |
| `FORCE_BOOTSTRAP` | `0` | Recreate matched-set bootstrap replicate checkpoints |
| `FORCE_SENSITIVITY` | `0` | Refit sensitivity analyses |
| `FORCE_EXPORT` | `1` | Rebuild the final Excel and RDS paper-result exports |

The default configuration supports both a complete first run and continuation of an interrupted run under the same code and analysis configuration.

## 15. Main output structure

Principal empirical output locations are:

```text
<RESULT_DIR>/<OUTCOME>/risk_result.rds

<RESULT_DIR>/shared/shared_reference.rds

<RESULT_DIR>/<OUTCOME>/burden_result.rds

<RESULT_DIR>/combined/combined_burden_result.rds

<RESULT_DIR>/bootstrap/matched_set/shared/shared_reference_####.rds

<RESULT_DIR>/bootstrap/matched_set/<OUTCOME>/replicate_####.rds

<RESULT_DIR>/bootstrap/matched_set/<OUTCOME>/bootstrap_inference.rds

<RESULT_DIR>/bootstrap/matched_set/combined/bootstrap_inference.rds

<RESULT_DIR>/sensitivity/<SCENARIO>/<OUTCOME>/sensitivity_result.rds

<RESULT_DIR>/paper_results/paper_results.xlsx

<RESULT_DIR>/paper_results/paper_results.rds
```

Successful completion of the empirical workflow creates:

```text
<RESULT_DIR>/EMPIRICAL_PIPELINE_SUCCESS.txt
```

## 16. Paper-results export and reproducibility

`09_export_paper_results.R` collects completed empirical outputs into manuscript- and Supplement-facing result objects.

The exported workbook includes result domains covering:

- generalized AIPW risk estimates with matched-set bootstrap confidence intervals;
- shared P1 and P5 reference concentrations;
- city-year sampled-day exposure summaries and 2013 contrasts;
- annual and pooled joint P5 attributable numbers and fractions;
- pollutant-specific Shapley attributable numbers;
- pollutant-specific Shapley attributable fractions;
- pollutant contribution shares;
- annual and cumulative mortality changes relative to city-specific 2013 exposure levels;
- pollutant-specific Shapley contributions to the 2013-reference mortality changes;
- combined estimates across the three mutually exclusive mortality outcomes;
- identification and numerical-stability diagnostics;
- held-out nuisance-model performance diagnostics;
- bootstrap completion summaries;
- sensitivity-analysis result tables;
- environmental descriptive statistics;
- annual pollutant concentrations;
- annual mortality counts;
- demographic summaries; and
- descriptive Spearman correlation coefficients.

All stochastic components use deterministic seeds defined in `00_config.R`, including outer cross-fitting, XGBoost tuning and fitting, matched-set bootstrap resampling, and simulation experiments.

Outer-fold assignments are generated at the original matched-set level and retained during the primary bootstrap. Bootstrap replicate identifiers are deterministic. Mortality outcomes are processed sequentially where appropriate to limit peak memory use.

The manuscript Methods and Supplementary Methods define the scientific estimands, identification assumptions, and statistical procedures. This README documents the corresponding computational implementation and execution workflow.
