# OutcomeWAS Pipeline: Code Walkthrough

<style>
table {
  border-collapse: collapse;
  width: 100%;
  margin: 1em 0 1.5em 0;
}

th,
td {
  border: 1px solid #d0d7de;
  padding: 0.45em 0.65em;
  vertical-align: top;
}

th {
  background: #f6f8fa;
  font-weight: 600;
}

pre {
  margin: 1em 0 1.5em 0;
}

.note {
  border-left: 4px solid #6f42c1;
  background: #f6f3fb;
  padding: 0.75em 1em;
  margin: 1em 0 1.5em 0;
}
</style>

This walkthrough documents the current behavior of the OutcomeWAS pipeline in
`outcomewas/main.R` and its pipeline-local helper files. The pipeline estimates `analyte -> outcome`
associations inside randomized trial datasets while retaining
`TREATMENT_GROUP` as an adjustment covariate.

OutcomeWAS exposes two core public functions:

- `FAST_outcome_WAS()`: runs the statistical analyses with parallelization and
  optional checkpointing.
- `FAST_outcome_WAS_reports()`: generates QC and data summary reports without
  fitting models.

For optional proteomics post-processing, the same entry point also exposes
`get_annotated_results()`.

<div class="note">
Unlike TreatmentWAS, OutcomeWAS does not use mixed models. Multi-follow-up data
are handled as separate baseline-to-follow-up analyses for each nonzero `FU`.
</div>

## Table of Contents

1. [File Structure](#file-structure)
2. [Main Functions](#main-functions)
3. [Accepted Inputs](#accepted-inputs)
4. [Validation Flow](#validation-flow)
5. [High-Level Pipeline Flow](#high-level-pipeline-flow)
6. [Analysis Design](#analysis-design)
7. [Model Formulas](#model-formulas)
8. [Parallelization and Checkpointing](#parallelization-and-checkpointing)
9. [Multiple Testing Correction](#multiple-testing-correction)
10. [DNAm Probe Sets](#dnam-probe-sets)
11. [Reporting Pipeline](#reporting-pipeline)
12. [Results Output](#results-output)
13. [Optional Proteomics Annotation](#optional-proteomics-annotation)

---

## File Structure

```text
outcomewas/
  main.R                     Entry point for core and optional public functions
  R/
    treatment_helpers.R      Categorical arm validation and model metadata
    validation_helpers.R     Input validation and phenotype/omics harmonization
    analysis_helpers.R       Model fitting, FU looping, BH correction, checkpointing
    reporting_helpers.R      QC summaries and outcome reports
    plotting_helpers.R       QQ and volcano plots from outcome_effects
    proteomics_translation_helpers.R  Optional nested-result annotation
  Data/                      OutcomeWAS DNAm probe lists
  Examples/                  Pipeline-specific example inputs, outputs, and scripts
tests/outcomewas/
  test_comprehensive.R       Main regression suite
  test_parallel_checkpoint.R Parallelization and checkpointing tests
  test_protein_annotation.R  Proteomics annotation contract
  test_multiarm.R            Synthetic multi-arm, availability, and resume tests
  test_multiarm_reports.R    Labeled arm reports and unavailable plot cells
```

Function locations:

| File | Key functions |
|:---|:---|
| `outcomewas/main.R` | `FAST_outcome_WAS()`, `FAST_outcome_WAS_reports()` |
| `outcomewas/R/treatment_helpers.R` | `.prepare_treatments()`, `.outcome_metadata()` |
| `outcomewas/R/validation_helpers.R` | `.detect_outcome_type()`, `.validate_omics_type()`, `.validate_pheno()`, `.validate_omics()`, `.validate_dnam_probe_coverage()`, `.subset_omics_list()` |
| `outcomewas/R/analysis_helpers.R` | `.perform_continuous_analysis()`, `.perform_tte_analysis()`, `.perform_analysis()`, `.run_stratified_analysis()`, `.apply_multiple_testing_correction()`, `.add_filtered_bh_correction()` |
| `outcomewas/R/reporting_helpers.R` | `.generate_reports()`, `.create_pheno_data_report()`, `.create_omics_data_report()`, `.create_addx_covariate_report()`, `.create_analysis_sample_summary()`, `.create_continuous_outcome_report()`, `.create_tte_outcome_report()` |
| `outcomewas/R/plotting_helpers.R` | `plot_qq()`, `plot_volcano()`, `generate_all_plots()` |
| `outcomewas/R/proteomics_translation_helpers.R` | `get_annotated_results()`, internal `.annotate_result_table()` |

---

## Main Functions

### `FAST_outcome_WAS()`

File: `outcomewas/main.R`

```r
FAST_outcome_WAS <- function(pheno,
                             omics,
                             omics_type = "Proteomics",
                             additional_covariates = NULL,
                             n_cores = NULL,
                             checkpoint_dir = NULL,
                             checkpoint_batch_size = 2000L,
                             verbose = FALSE,
                             treatment_labels = NULL)
```

What it does:

1. Resolves `n_cores`; defaults to `max(1, parallel::detectCores() - 1)`.
2. Sets a `future` plan for analyte-level parallelization and restores the
   previous plan on exit.
3. Validates `omics_type`.
4. Validates treatment codes/labels and `pheno`, detects outcome type, and
   creates sex-specific subsets.
5. Validates and aligns `omics` to the retained phenotype samples.
6. For DNAm, loads probe lists, checks coverage, and subsets to the full probe
   list.
7. Runs stratified `change` analysis.
8. Runs stratified `level` analysis.
9. Returns both result trees and treatment/model metadata.

Return shape:

```r
list(
  analysis_change = list(all = ..., male = ..., female = ...),
  analysis_level  = list(all = ..., male = ..., female = ...),
  metadata = list(...)
)
```

### `FAST_outcome_WAS_reports()`

File: `outcomewas/main.R`

```r
FAST_outcome_WAS_reports <- function(pheno,
                                     omics,
                                     omics_type = "Proteomics",
                                     additional_covariates = NULL,
                                     verbose = FALSE,
                                     treatment_labels = NULL)
```

What it does:

1. Runs the same validation and harmonization stack as `FAST_outcome_WAS()`.
2. Applies the same DNAm probe-list handling when `omics_type == "DNAm"`.
3. Calls `.generate_reports()`.
4. Returns QC summaries and outcome summaries.

Reports and analysis are intentionally separate. Reports calculate descriptive
statistics serially, using bounded numeric-matrix chunks and preallocated vectors
for omics summaries. Model fitting can be parallelized and checkpointed.

---

## Accepted Inputs

The full user-facing input/output contract is in `INPUTS_OUTPUTS.md`. This
section records the implementation contract.

### Phenotype Data

`pheno` must be a `data.frame` or matrix with one row per sample.

Required columns:

| Column | Requirement |
|:---|:---|
| `SAMPLE_ID` | Globally unique sample ID |
| `SUBJECT_ID` | Subject ID repeated across visits |
| `FU` | Integer-valued visit index; consecutive from `0` (gaps allowed with `fu_labels`); must include `0` and `1` |
| `TREATMENT_GROUP` | Categorical nonnegative integer codes; control `0` and at least one positive-code arm required |
| `FEMALE` | Binary `0/1` |

Treatment codes are preserved, need not be consecutive, and are never modeled
as a continuous dose. `treatment_labels` is optional with one active arm
(defaults: `Control`, `Treatment`) and required with multiple active arms. It
must be a named character vector covering exactly every observed code,
including `0`, with unique, nonmissing, nonblank labels. This is the Track 1.1.1
treatment contract.

Exactly one outcome schema must be present:

| Outcome type | Required columns |
|:---|:---|
| Continuous | `OUTCOME` |
| Time-to-event | `OUTCOME_TIME`, `OUTCOME_STATUS`; `OUTCOME_TIME` is assumed to be measured in years |

Additional covariates are optional. If supplied, each named column must exist
and be numeric, factor, or logical.

### Omics Data

`omics` must be a data frame with:

| Column | Requirement |
|:---|:---|
| `ANALYTE_NAME` | One feature identifier per row |
| Sample columns | Numeric columns named by `pheno$SAMPLE_ID` |

Extra omics samples and extra phenotype samples are allowed. The validator
intersects them and reports sample counts.

### Omics Type

Accepted values:

- `Proteomics`
- `Metabolomics`
- `DNAm`
- `other`

DNAm triggers probe-list loading, probe coverage checks, full-probe-list
subsetting, and filtered-probe BH correction.

---

## Validation Flow

`FAST_outcome_WAS()` and `FAST_outcome_WAS_reports()` call the same validation
stack.

### Outcome Type Detection

Function: `.detect_outcome_type()`

| Columns present | Result |
|:---|:---|
| `OUTCOME` only | continuous |
| `OUTCOME_TIME` and `OUTCOME_STATUS` only | time-to-event |
| both schemas | error |
| incomplete time-to-event schema | error |
| no outcome schema | error |

There is no public `outcome_type` argument. The schema determines the model
family.

### Omics Type Validation

Function: `.validate_omics_type()`

- Enforces the accepted `omics_type` values.
- States that DNAm beta values or M-values are used on the supplied scale,
  with no transformation, and reminds users to log2-transform
  Proteomics/Metabolomics inputs.
- Accepts `"other"` for non-omics analytes without printing a preprocessing
  reminder.

### Phenotype Validation

Function: `.validate_pheno()`

Core checks:

- Confirms `pheno` is a `data.frame` or matrix.
- Checks all required columns.
- Checks `additional_covariates` is `NULL` or character.
- Converts `FU` and `FEMALE` to factors when needed.
- `.prepare_treatments()` validates treatment codes, subject-level constancy,
  and labels before duplicate-visit or incomplete-covariate filtering, then
  creates a categorical `TREATMENT_GROUP` with numerically sorted code levels.

Follow-up checks:

- `FU` must be integer-valued after coercion.
- `FU` must be non-negative.
- `FU == 0` must exist.
- `FU == 1` must exist.
- FU levels must be consecutive integers from `0` through `max(FU)`, unless
  `fu_labels` names every observed code.

Sex and treatment checks:

- `FEMALE` must contain only `0/1`.
- `TREATMENT_GROUP` must contain control `0` and at least one active arm.
- Missing, negative, or noninteger treatment codes are invalid.
- Multiple active arms require a complete `treatment_labels` mapping.

Duplicate handling:

- `SAMPLE_ID` must be unique globally.
- Duplicate `SUBJECT_ID/FU` pairs are not fatal.
- If duplicates exist, only the first row is kept and a warning is emitted.

Outcome checks:

| Outcome type | Checks |
|:---|:---|
| Continuous | `OUTCOME` must be numeric |
| Time-to-event | `OUTCOME_TIME` must be numeric and non-negative; validation warns that it is assumed to be measured in years; `OUTCOME_STATUS` must be binary `0/1` and is coerced to integer |

Missing-data behavior:

- Samples missing any requested additional covariate are dropped.
- Samples missing required outcome data are dropped.
- Dropped sample counts are reported by messages.

Subject-level constancy:

- `TREATMENT_GROUP` must be constant within `SUBJECT_ID`.
- `FEMALE` must be constant within `SUBJECT_ID`.
- Outcome values must be constant within `SUBJECT_ID`.

Subject retention:

- A subject must have at least one baseline row (`FU == 0`).
- A subject must have at least one nonzero follow-up row.
- This is a dataset-level screen; FU-specific inclusion happens later.

Sex strata:

- The validator returns `all`, `male`, and `female`.
- If the dataset is single-sex, both sex-specific subsets are set to `NULL`.

### Omics Validation

Function: `.validate_omics()`

- Requires `ANALYTE_NAME`.
- Requires all measurement columns to be numeric.
- Intersects omics sample columns with retained phenotype sample IDs.
- Reports shared, omics-only, and pheno-only sample counts.
- Warns on analytes with missing values.
- Warns on analytes with near-zero variance.
- Does not drop analytes for missingness or low variance at validation time.
- Returns aligned omics tables for `all`, `male`, and `female`.

### DNAm Validation

Functions: `.validate_dnam_probe_coverage()`, `.subset_omics_list()`

For DNAm:

1. `outcomewas/Data/FAST_epicv1_epicv2_probe_list.rds` is loaded as the full probe list.
2. `outcomewas/Data/FAST_epicv1_epicv2_sugden_TruD_probe_list.rds` is loaded as the
   filtered probe list.
3. Coverage against both lists is checked and reported.
4. Omics tables are subset to probes in the full probe list.
5. The filtered probe list is retained for `BH_P_VALUE_FILTERED` and explicit
   `IN_FILTERED_SET` membership on the compact outcome table.

---

## High-Level Pipeline Flow

```text
FAST_outcome_WAS()
|
|-- resolve n_cores
|-- set future::plan()
|-- .validate_omics_type()
|-- .validate_pheno()       -> pheno_list
|-- .validate_omics()       -> omics_list
|
|-- [DNAm] load probe lists, validate coverage, subset omics_list
|
|-- .run_stratified_analysis(response_type = "change")
|     |-- all
|     |-- male
|     `-- female
|
`-- .run_stratified_analysis(response_type = "level")
      |-- all
      |-- male
      `-- female

FAST_outcome_WAS_reports()
|
|-- same validation and DNAm setup
`-- .generate_reports()
```

---

## Analysis Design

OutcomeWAS runs a separate model set for every nonzero follow-up. If a dataset
contains `FU = 0, 1, 2`, there is one model set for baseline-to-FU1 and another
for baseline-to-FU2.

The analysis dimensions are:

| Dimension | Values |
|:---|:---|
| response type | `change`, `level` |
| stratum | `all`, `male`, `female` |
| follow-up | every nonzero `FU` |
| analyte | every retained row of `omics` |

### FU-Specific Subject Inclusion

For a given follow-up `FU = k`, a subject is included only if they have:

- one retained baseline row at `FU == 0`
- one retained follow-up row at `FU == k`

The subject does not need all intermediate visits. A subject with FU0 and FU2
but no FU1 is eligible for the FU2 model.

### Analysis Dataset Construction

For each stratum and follow-up:

1. `pheno_baseline_all` is all baseline rows in the stratum.
2. `pheno_analysis` is all rows for the target follow-up.
3. Subjects present in both are intersected.
4. Baseline omics values are matched by `SUBJECT_ID`.
5. A model frame is built with the outcome, analyte values, treatment, sex, and
   requested covariates.

The implementation takes `TREATMENT_GROUP`, `FEMALE`, and additional covariates
from the follow-up analysis row. The intended use is that these are effectively
subject-level covariates, but they are not explicitly frozen at baseline.

### Change Versus Level

For each analyte and FU-specific subject:

| Analysis | `analyte` term |
|:---|:---|
| `analysis_change` | `FU_value - baseline_value` |
| `analysis_level` | `FU_value` |

Both include `analyte_baseline = baseline_value` as an adjustment covariate.

---

## Model Formulas

The model builder starts with:

- analyte term of interest: `analyte`
- baseline analyte adjustment: `analyte_baseline`
- trial adjustment: `TREATMENT_GROUP`
- sex adjustment: `FEMALE`
- optional user-provided covariates

Before fitting, `.drop_uninformative_covariates()` removes adjustment terms with
only one observed value in the current stratum/FU model frame. This usually
drops `FEMALE` in sex-stratified analyses.

Treatment is categorical. One model is fitted jointly to all usable arms
within each analyte/FU/analysis/stratum, with one common analyte coefficient.
Treatment-adjustment coefficients describe arm differences and are not beta
paths. The formulas and inference are the same as for binary studies; no
treatment interactions are introduced.

### Continuous Outcome

Function: `.perform_continuous_analysis()`

Model:

```r
OUTCOME ~ analyte + analyte_baseline + TREATMENT_GROUP + FEMALE + [additional covariates]
```

Fit method:

```r
lm(...)
```

Output:

- `coefficients`: all rows from `summary(fit)$coefficients`
- `outcome_effects`: the common `analyte` coefficient

### Time-to-Event Outcome

Function: `.perform_tte_analysis()`

Model:

```r
survival::Surv(OUTCOME_TIME, OUTCOME_STATUS) ~
  analyte + analyte_baseline + TREATMENT_GROUP + FEMALE + [additional covariates]
```

Fit method:

```r
survival::coxph(..., ties = "efron")
```

Output:

- `coefficients`: all rows from `summary(fit)$coefficients`
- `outcome_effects`: the common `analyte` coefficient
- `HAZARD_RATIO`: `exp(EFFECT_SIZE)`
- `N_EVENTS`: number of events in the fitted model

### Availability

Availability behavior for both model families:

- Every requested analyte/FU keeps one `outcome_effects` row. `STATUS` is `ok`
  when the common slope, SE, and p-value are available.
- Non-estimable inference, including a zero-event survival cell, retains
  `STATUS = "not_estimable"` and `NA` inference.
- In rank-deficient models, an analyte coefficient is unavailable if its column
  is explained by the remaining model terms. Redundant nuisance terms alone
  do not invalidate an otherwise estimable beta.
- A model fitting error retains `STATUS = "fit_error"` and `NA` inference,
  with a warning and an empty coefficient table with defined columns.
- A fully unavailable FU/stratum is retained rather than lost during binding.

The continuous beta is a linear slope; the survival beta is a log-hazard
slope with proportional-hazards assumptions. Each is common across arms. These fitted
associations do not by themselves identify causal mediated effects. The study
must justify timing, compatible alpha/beta populations and scales, and
mediator–outcome confounding assumptions. No post-mediator risk window or
landmark analysis is constructed here. The model and inference remain
unchanged from the binary workflow.

---

## Parallelization and Checkpointing

Parallelization is configured in `FAST_outcome_WAS()`:

| `n_cores` | future plan |
|:---|:---|
| `1` | `future::sequential` |
| `> 1` | `future::multicore` |

Within each response type, stratum, and follow-up:

1. Analytes are split into batches of `checkpoint_batch_size`.
2. Each batch is processed with `furrr::future_map()`.
3. If checkpointing is enabled, each completed batch is saved as an `.rds`.
4. After all batches finish, coefficient and outcome tables are independently
   row-bound, preserving unavailable outcome rows even when coefficients are
   empty.

Checkpoint path:

```text
{checkpoint_dir}/{response_type}/{stratum}/FU{k}/batch_{b}.rds
```

Example:

```text
checkpoints/change/all/FU1/batch_1.rds
checkpoints/change/all/FU2/batch_1.rds
checkpoints/level/female/FU1/batch_3.rds
```

Checkpoint reuse is FU-specific. A rerun with the same checkpoint directory
loads completed batch files and skips recomputation.

Important assumption:

- Resume assumes unchanged phenotype/omics data, outcome, covariates, treatment
  labels, visit coding, analyte ordering, and
  `checkpoint_batch_size`.
- Cached batches are loaded by file existence, without a settings fingerprint.
- Use a fresh checkpoint directory when any of those settings changes or when
  updating across this result-schema change. Batch save/resume is unchanged.

---

## Multiple Testing Correction

Function: `.apply_multiple_testing_correction()`

Benjamini-Hochberg correction is applied after all batches for a stratum and
response type are assembled.

| Output table | BH grouping |
|:---|:---|
| `coefficients` | within each `FU x COEFFICIENT` |
| `outcome_effects` | within each `FU` |

This means, for example, that analyte effects at FU1 are corrected separately
from analyte effects at FU2, and separately from baseline or treatment
adjustment terms in the full coefficient table. Only available p-values enter
BH correction. There is one common beta family per FU, regardless of the
number of treatment arms.

---

## DNAm Probe Sets

DNAm-specific behavior is split across `outcomewas/main.R` and
`outcomewas/R/analysis_helpers.R`.

In `outcomewas/main.R`:

1. Load full and filtered probe lists from `outcomewas/Data/`.
2. Validate overlap between incoming omics probes and both reference lists.
3. Subset the omics tables to the full probe list.

In `outcomewas/R/analysis_helpers.R`:

1. Fit models on the full retained probe set.
2. After batch assembly, add logical `IN_FILTERED_SET` to `outcome_effects`
   by matching `ANALYTE_NAME` to the filtered list. Coefficients do not receive
   this field.
3. Add `BH_P_VALUE_FILTERED` using available p-values from filtered members.
4. Leave `BH_P_VALUE_FILTERED` as `NA` outside the set or when inference is
   unavailable. Membership remains explicit even for failed probe estimates.

Filtered BH grouping:

| Output table | Filtered BH grouping |
|:---|:---|
| `coefficients` | within each `FU x COEFFICIENT` |
| `outcome_effects` | within each `FU` |

This allows full-set and filtered-set significance thresholds to be compared
without refitting models.

---

## Reporting Pipeline

Function: `.generate_reports()`

`FAST_outcome_WAS_reports()` returns:

```r
list(
  pheno_summary = ...,
  variable_summaries = ...,
  outcome_reports = ...,
  arm_counts = ...,
  metadata = ...
)
```

Reports are descriptive and independent of response type.

### `pheno_summary`

Function: `.create_pheno_data_report()`

One row per `FU x FEMALE` cell:

| Column | Meaning |
|:---|:---|
| `FU` | Follow-up level |
| `FEMALE` | Sex indicator |
| `N_SUBJECTS` | Unique subjects in the cell |
| `N_CONTROL` | Unique control subjects in the cell |
| `N_TREATMENT` | Unique subjects across all active arms in the cell |
| `N_SAMPLES` | Raw sample-row count |

### `arm_counts`

One row per follow-up, sex, and requested treatment arm, with columns `FU`,
`FEMALE`, `ARM`, `TREATMENT`, `IS_CONTROL`, `N_SUBJECTS`, and `N_SAMPLES`.
Codes and labels remain separate, and arms absent from a cell retain zero
counts. `metadata$treatment_labels` carries the same mapping.

### `variable_summaries`

Built separately for `all`, `male`, and `female`.

Within each stratum, summaries are keyed by observed `FU x TREATMENT_GROUP`
cells, with dynamic `Tx<code>` suffixes for every arm:

```r
reports$variable_summaries$all$omics_FU0_Tx0
reports$variable_summaries$all$omics_FU1_Tx1
reports$variable_summaries$all$covariates_FU0_Tx0
```

Omics summaries contain:

- `ANALYTE_NAME`
- `N_NONMISSING`
- `MEAN`
- `MEDIAN`
- `SD`
- `MIN`
- `MAX`

Covariate summaries contain:

- `COVARIATE_NAME`
- `TYPE`
- `N_NA`
- `SUMMARY`

### `outcome_reports`

Contains:

- `outcome_type`
- `analysis_sample_summary`
- `outcome_summary`

`analysis_sample_summary` has one row per nonzero FU:

| Column | Meaning |
|:---|:---|
| `FU` | Follow-up level |
| `N_SUBJECTS` | Subjects with both baseline and this FU |
| `N_BASELINE_SAMPLES` | Baseline samples contributing to this FU-specific model set |
| `N_FOLLOWUP_SAMPLES` | Follow-up samples contributing to this FU-specific model set |

`outcome_summary` is built from a deduplicated one-row-per-subject frame so
repeated follow-up rows do not double-count subject-level outcomes.

With one active arm, `GROUP` remains `all`, `control`, and `treatment`.
With multiple active arms, `GROUP` is `all`, `arm_0`, and `arm_<code>`;
`ARM` and `TREATMENT` columns supply codes and labels (`NA` for the `all` row).

For time-to-event outcomes, the summary includes subject counts, event counts,
censoring counts, event rate, and follow-up-time summaries.

---

## Results Output

### Analysis Results

`FAST_outcome_WAS()` returns:

```r
results$analysis_change$all
results$analysis_change$male
results$analysis_change$female

results$analysis_level$all
results$analysis_level$male
results$analysis_level$female
```

Each non-`NULL` stratum contains:

```r
list(
  coefficients = data.frame(...),
  outcome_effects = data.frame(...)
)
```

`coefficients` columns:

- `ANALYTE_NAME`
- `FU`
- `COEFFICIENT`
- `N_OBS`
- `EFFECT_SIZE`
- `SE`
- `P_VALUE`
- `BH_P_VALUE`
- `N_EVENTS` for time-to-event outcomes
- `HAZARD_RATIO` for time-to-event outcomes
- `BH_P_VALUE_FILTERED` for DNAm

`outcome_effects` columns (unique key `ANALYTE_NAME × FU`):

- `ANALYTE_NAME`
- `FU`
- `EFFECT_SIZE`
- `SE`
- `P_VALUE`
- `STATUS`
- `BH_P_VALUE`
- `HAZARD_RATIO` for time-to-event outcomes
- `BH_P_VALUE_FILTERED` for DNAm
- `IN_FILTERED_SET` for DNAm

Available `outcome_effects` match the `COEFFICIENT == "analyte"` rows from
`coefficients`. Unavailable rows preserve identity with `NA` inference,
including when no coefficient rows exist. Beta rows have no `ARM`, `CONTRAST`,
`TREATMENT`, or `REFERENCE` fields.

Top-level `metadata` contains `schema_version = "2.0"`, `treatment_labels`,
`treatments` (the `ARM`, `TREATMENT`, `REFERENCE`, `CONTRAST` mapping),
`outcome_type`, `additional_covariates`,
`analyte_slope = "common_across_treatment_arms"`, `model_formula`, `inference`,
`variance_assumption`, and `p_adjust = "BH within analysis, stratum and FU"`.
Reports preserve this same contract; the treatment mapping describes the study,
not separate beta paths.

### Report Results

`FAST_outcome_WAS_reports()` returns:

```r
reports$pheno_summary
reports$arm_counts
reports$variable_summaries
reports$outcome_reports
reports$metadata
```

The report object is intended to describe input data and outcome availability;
it does not contain model results.

---

## Optional Proteomics Annotation

File: `outcomewas/R/proteomics_translation_helpers.R`

The optional annotation layer is deliberately downstream of model fitting. It
accepts an existing OutcomeWAS result object and returns a complete annotated
copy. It annotates both `coefficients` and `outcome_effects`, but never mutates
the input result object. OutcomeWAS report objects are separate and untouched.

### Annotate the complete result object

```r
get_annotated_results(
  results,
  protein_annotation,
  fu_labels = NULL
)
```

The function:

1. Copies the full result object, preserving all fields and nested topology.
2. Traverses `analysis_change` and `analysis_level` and their `all`, `male`, and
   `female` strata; `NULL` strata remain `NULL`.
3. Uses the internal `.annotate_result_table()` helper on both `coefficients`
   and `outcome_effects` in each non-`NULL` stratum. All FUs remain together in
   each table.
4. Requires `protein_annotation` to contain `AptName` plus `SomaId`,
   `TargetFullName`, `Target`, `UniProt`, `EntrezGeneID`, `EntrezGeneSymbol`,
   `Uniprot_Unique`, and `Symbol_Unique`.
5. Requires `AptName` to be non-missing, nonblank, and unique.
6. Rejects duplicate source column names and source columns that reuse an
   output annotation field or `FU_LABEL`.
7. Matches each result table's `ANALYTE_NAME` to
   `protein_annotation$AptName` with `match()`, which preserves row order and
   cannot multiply rows.
8. Replaces only the two result tables in the returned copy; other stratum and
   top-level fields are unchanged.

Partial annotation coverage retains unmatched result rows with `NA` metadata
and emits a warning. Zero matched analytes within any FU is an error.
Translation-table rows not used by a result table are allowed.

When `fu_labels` is provided, it must be a named character vector with unique,
nonblank positive-integer FU names and nonblank label values. Label values may
repeat. It must cover every FU in each result table. The function then inserts
`FU_LABEL` immediately after `FU`. With the CALERIE mapping
`c("1" = "12mo", "2" = "24mo", "3" = "3mo", "4" = "6mo")`, a continuous
`outcome_effects` table retains this order:

```text
ANALYTE_NAME, SomaId, TargetFullName, Target, UniProt, EntrezGeneID,
EntrezGeneSymbol, Uniprot_Unique, Symbol_Unique, FU, FU_LABEL,
EFFECT_SIZE, SE, P_VALUE, STATUS, BH_P_VALUE
```

If `fu_labels = NULL`, `FU_LABEL` is omitted. Time-to-event output preserves
`HAZARD_RATIO` in source-column order; other source columns retain their
original relative order.

For `coefficients`, annotation has this placement:

```text
ANALYTE_NAME, SomaId, TargetFullName, Target, UniProt, EntrezGeneID,
EntrezGeneSymbol, Uniprot_Unique, Symbol_Unique, FU, FU_LABEL,
COEFFICIENT, N_OBS, EFFECT_SIZE, SE, P_VALUE, BH_P_VALUE
```

The annotation describes the fitted analyte on every coefficient row, including
rows for baseline, treatment, sex, and additional-covariate terms. Time-to-event
and any future source columns retain their original relative order after the
inserted annotation fields.

### Save the returned result object

```r
annotated_results <- get_annotated_results(
  results,
  protein_annotation,
  fu_labels = fu_labels
)
saveRDS(annotated_results, "Proteomics_3.3OWAS_INF_results_annotated.rds")
```

Annotation and file I/O are separate responsibilities.
`get_annotated_results()` returns the complete nested copy and never writes a
file; the caller chooses whether and where to persist it. The CALERIE INF and
MetS runners use `Proteomics_3.3OWAS_INF_results_annotated.rds` and
`Proteomics_3.3OWAS_MetS_results_annotated.rds`, respectively, alongside the
unannotated result files.
