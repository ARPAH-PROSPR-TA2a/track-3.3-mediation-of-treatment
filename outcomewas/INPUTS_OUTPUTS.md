# FAST OutcomeWAS: Inputs and Outputs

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
</style>

This document describes exactly what the OutcomeWAS pipeline expects as input
and what it returns as output. For implementation details, see
[CODE_WALKTHROUGH.md](CODE_WALKTHROUGH.md).

---

## Inputs

### `pheno` - Phenotype Data

`pheno` is a data frame with one row per sample. A subject can appear multiple
times, once per follow-up visit.

Required columns for all runs:

| Column | Type | Requirement |
|:---|:---|:---|
| `SAMPLE_ID` | character | Unique sample identifier; no duplicates |
| `SUBJECT_ID` | character | Subject identifier shared across visits |
| `FU` | factor or integer-coded numeric | Visit index; baseline is `0`; values must be consecutive integers (gaps allowed with `fu_labels`) and include `0` and `1` |
| `TREATMENT_GROUP` | factor or integer-coded numeric | Categorical assignment; `0` = control, positive integers = active arms; control and at least one active arm required |
| `FEMALE` | factor or integer-coded numeric | Binary sex indicator; `0` = male, `1` = female |

Outcome columns must follow exactly one of these two schemas:

| Outcome type | Required columns | Requirement |
|:---|:---|:---|
| Continuous | `OUTCOME` | Numeric; constant within each `SUBJECT_ID` |
| Time-to-event | `OUTCOME_TIME`, `OUTCOME_STATUS` | `OUTCOME_TIME` is numeric, non-negative, and measured in years; `OUTCOME_STATUS` is binary `0/1`; both are constant within each `SUBJECT_ID` |

Treatment codes are preserved and need not be consecutive. They must be
nonmissing, nonnegative integer codes and constant within each subject, checked
before dropping duplicate visits or incomplete covariates. All arms enter one
joint model with one common analyte slope. The formula and inference remain
the same as the binary workflow.

`treatment_labels` is an optional argument to both public functions. It
is required when there are multiple active arms. Supply a named character vector
whose names match every observed code exactly, including control, with unique,
nonmissing, nonblank labels:

```r
treatment_labels = c(`0` = "Control", `1` = "Diet", `2` = "Exercise")
```

Binary calls need no changes: the default labels are `Control` and `Treatment`.

`fu_labels` is optional in both public functions:

```r
fu_labels = c(`0` = "Baseline", `1` = "12mo", `2` = "24mo")
```

It must be a named character vector covering exactly the FU codes observed in
the full phenotype input, including `0`, before filtering or stratification.
Keys and labels must be unique, nonmissing, and nonblank. The mapping describes
omics visits; it does not change the baseline, visit order, outcome timing, or
model. Its order has no effect. The default `NULL` preserves existing outputs.
With labels supplied, FU codes may skip visits that have no data (for example
`0, 1, 2, 4`); without labels they must be consecutive.

Optional additional covariates:

- Named through the `additional_covariates` argument.
- Must exist as columns in `pheno`.
- Must be numeric, factor, or logical.
- Missing values are allowed, but samples missing any requested covariate are
  dropped before analysis.

Example continuous-outcome phenotype data:

```text
SAMPLE_ID  SUBJECT_ID  FU  TREATMENT_GROUP  FEMALE  OUTCOME  agebl  mbmi
s001       subj_01     0   1                1       12.4     55     28.1
s002       subj_01     1   1                1       12.4     55     28.3
s003       subj_02     0   0                0       10.1     62     31.0
s004       subj_02     1   0                0       10.1     62     30.7
s005       subj_03     0   1                0       15.0     48     26.2
s006       subj_03     2   1                0       15.0     48     26.4
```

Example time-to-event outcome columns, with time measured in years:

```text
SUBJECT_ID  OUTCOME_TIME  OUTCOME_STATUS
subj_01     4.2           1
subj_02     5.0           0
subj_03     2.8           1
```

Important row-retention behavior:

- Duplicate `SUBJECT_ID/FU` rows are reduced to the first row, with a warning.
- Samples with missing outcome data are dropped.
- Samples with missing requested covariates are dropped.
- Subjects must have baseline and at least one follow-up sample after filtering.
- For a specific follow-up `FU = k`, a subject is analyzed only if they have
  both baseline and `FU = k`.

---

### `omics` - Omics Data

`omics` is a data frame with one row per analyte and one column per sample.

| Column | Type | Requirement |
|:---|:---|:---|
| `ANALYTE_NAME` | character | Feature identifier, such as protein, metabolite, or CpG probe |
| Sample ID columns | numeric | One column per sample, named exactly as in `pheno$SAMPLE_ID` |

Example omics data:

```text
ANALYTE_NAME  s001    s002    s003    s004    s005    s006
protein_A     1.204   1.318   0.987   1.052   1.401   1.289
protein_B     0.523   0.489   0.601   0.578   0.512   0.531
protein_C     2.017   2.103   1.889   1.944   2.201   2.088
```

Sample matching:

- Samples present in `omics` but not in `pheno` are excluded.
- Samples present in `pheno` but not in `omics` are excluded.
- Analytes with missing values or near-zero variance generate warnings but are
  not dropped during validation.

DNAm scale:

- Beta values and M-values are analyzed on the supplied scale. The core does
  not convert, clip, or standardize methylation values.
- The CALERIE beta runners require finite values in `[0, 1]`. Their
  `analysis_change` uses follow-up beta minus baseline beta; `analysis_level`
  uses follow-up beta. Both adjust for baseline beta.
- For a continuous outcome, `EFFECT_SIZE` is in outcome units per one-unit
  increase in beta (or beta change). Multiply the estimate and SE by `0.01`
  to express an effect per one percentage point of methylation.
- Keep the methylation scale and visit coding consistent with the Track 1.1.1
  treatment results when preparing inputs for mediation. OutcomeWAS returns
  `outcome_effects`; Track 1.1.1 returns `treatment_effects`.

---

### Other Input Arguments

- `omics_type`: Character string indicating the data type. Must be one of
  `"Proteomics"`, `"Metabolomics"`, `"DNAm"`, or `"other"`. Use `"other"`
  for non-omics analytes; it does not emit a preprocessing reminder. DNAm runs
  also check probe-list coverage, subset to the full probe list, and add a
  filtered-probe BH correction column and explicit result membership.
- `additional_covariates`: Optional character vector naming extra phenotype
  columns to include as model covariates. These covariates are taken from the
  follow-up row used for each analysis.
- `treatment_labels`: Optional named treatment-code mapping described above.
  Accepted by both public functions; required with multiple active arms.
- `fu_labels`: Optional visit-code mapping described above, accepted by both
  public functions. Labels are attached after inference and all BH correction.
- `n_cores`: `FAST_outcome_WAS()` only. Number of workers for parallel model
  fitting. Defaults to `max(1, parallel::detectCores() - 1)`, with
  `future::availableCores()` as the fallback when detection is unavailable.
  Set to `1` for serial runs.
- `checkpoint_dir`: `FAST_outcome_WAS()` only. Optional directory for resumable
  batch checkpoints. If set, checkpoint files are written under:

```text
checkpoint_dir/
  change/all/FU1/batch_1.rds
  change/male/FU1/batch_1.rds
  level/all/FU2/batch_3.rds
  ...
```

- `checkpoint_batch_size`: `FAST_outcome_WAS()` only. Number of analytes per
  checkpoint batch. Default: `2000`.
- Reuse a checkpoint directory only for the same inputs, outcome, covariates,
  visit coding, analyte order, and batch size. Checkpoints are loaded by file
  existence and do not validate those settings. Beta runs must use separate
  directories from M-value runs. Use a fresh directory after changing treatment
  labels or upgrading across this schema change. Resume assumes unchanged data
  and settings; there is no run fingerprint.
  Changing only `fu_labels` does not require fresh checkpoints: numeric FU paths
  and batch payloads remain unchanged.
- `verbose`: Logical flag accepted by both public functions. Default: `FALSE`.
  When `TRUE`, emits `[3.3]` validation and stage progress. Analysis logs include
  response/stratum/FU labels, checkpoint reuse, worker PIDs, failures, and
  timing/ETA. Set `options(track33.progress_log = "path")` to also append
  timestamped messages to a file.

---

## Models Used

OutcomeWAS runs two analyte definitions for every eligible nonzero follow-up:

- `analysis_change`: analyte value at follow-up minus analyte value at baseline.
- `analysis_level`: analyte value at follow-up.

Both analyses adjust for the baseline analyte value. `TREATMENT_GROUP` is a
factor. The model adjusts jointly for the arms while
estimating one common analyte slope.

For a continuous outcome, the model is:

```r
OUTCOME ~ analyte + analyte_baseline + TREATMENT_GROUP + FEMALE + [additional covariates]
```

For a time-to-event outcome, the model is:

```r
survival::Surv(OUTCOME_TIME, OUTCOME_STATUS) ~
  analyte + analyte_baseline + TREATMENT_GROUP + FEMALE + [additional covariates]
```

Models are fit separately for each:

- analyte
- nonzero follow-up level
- analysis type: `change` and `level`
- stratum: `all`, `male`, and `female` when available

OutcomeWAS does not use mixed models. If a study has `FU = 0, 1, 2`, the
pipeline fits one set of models for baseline-to-FU1 and another set for
baseline-to-FU2.

In sex-stratified analyses, `FEMALE` is usually dropped automatically because it
is constant within the stratum. Other covariates with only one observed value in
a specific model subset are also dropped.

The analyte coefficient is the common beta path across treatment arms. The
separate treatment-adjustment coefficients are not beta paths. No
analyte-by-treatment or baseline-analyte-by-treatment interactions are added.

Beta is a linear slope for continuous outcomes or a log-hazard slope for
survival outcomes, subject to proportional hazards. Each analyte/FU/analysis/
stratum has its own fit. Beta uses the usable observations in that fit;
filtering can reduce which arms are represented.

These are adjusted associations. A causal mediation interpretation additionally
requires temporal ordering, compatible alpha/beta populations and scales, and
appropriate mediator–outcome confounding assumptions. OutcomeWAS does not
perform landmarking or construct a post-mediator survival risk window.

---

## Outputs

### `FAST_outcome_WAS()`

Returns:

```r
list(
  analysis_change = list(all = ..., male = ..., female = ...),
  analysis_level  = list(all = ..., male = ..., female = ...),
  metadata = list(...)
)
```

Each non-`NULL` stratum contains two tables:

- `coefficients`: all model terms.
- `outcome_effects`: the common analyte slope; this is the primary
  result table for downstream review.

Sex-specific strata are `NULL` when the subset is unavailable. Requested
analyte/FU result rows remain visible when a fit is unavailable, including
zero-event survival cells. Their `STATUS` describes availability and inference
is `NA`; failed fits have no coefficient rows.

`metadata` includes:

| Field | Meaning |
|:---|:---|
| `schema_version` | `"2.0"` |
| `treatment_labels` | Named code-to-label vector |
| `fu_labels` | Optional full visit-code-to-label vector, including baseline |
| `treatments` | Active-arm mapping: `ARM`, `TREATMENT`, `REFERENCE`, `CONTRAST` |
| `outcome_type` | `"continuous"` or `"tte"` |
| `additional_covariates` | Requested adjustment columns |
| `analyte_slope` | `"common_across_treatment_arms"` |
| `model_formula` | Requested formula before constant adjustments are dropped |
| `inference` | Model covariance with pooled-residual-df t tests (linear) or Wald z tests and Efron ties (Cox) |
| `variance_assumption` | Common residual variance (linear) or common baseline hazard (Cox) |
| `p_adjust` | BH within analysis, stratum and FU |

The contrast mapping is study metadata. `outcome_effects` contains one common
beta per analyte/FU, with no arm or contrast key.

---

### `$coefficients`

One row per analyte, follow-up, and model term.

Example:

```text
ANALYTE_NAME  FU  COEFFICIENT        N_OBS  EFFECT_SIZE  SE     P_VALUE  BH_P_VALUE
protein_A     1   analyte            178    0.312        0.067  0.000    0.002
protein_A     1   analyte_baseline   178    0.794        0.041  0.000    0.000
protein_A     1   TREATMENT_GROUP1   178    0.105        0.061  0.086    0.210
protein_B     1   analyte            178   -0.028        0.061  0.647    0.712
```

Common columns:

| Column | Meaning |
|:---|:---|
| `ANALYTE_NAME` | Analyte identifier |
| `FU` | Follow-up level for this model |
| `FU_LABEL` | When labels are supplied, the display label beside `FU` |
| `COEFFICIENT` | Model term |
| `N_OBS` | Number of observations used in the fit |
| `EFFECT_SIZE` | Coefficient estimate |
| `SE` | Standard error |
| `P_VALUE` | Raw p-value |
| `BH_P_VALUE` | Benjamini-Hochberg adjusted p-value within each `FU x COEFFICIENT` group |

Additional columns:

| Column | Present when | Meaning |
|:---|:---|:---|
| `N_EVENTS` | Time-to-event outcome | Number of events in the fitted model |
| `HAZARD_RATIO` | Time-to-event outcome | `exp(EFFECT_SIZE)` |
| `BH_P_VALUE_FILTERED` | DNAm | BH correction within the filtered probe set; `NA` for probes outside that set |

`EFFECT_SIZE` is interpreted as:

- Continuous outcome: linear-model coefficient.
- Time-to-event outcome: log hazard ratio.

---

### `$outcome_effects`

When `fu_labels` is supplied, this table also includes `FU_LABEL` immediately
after numeric `FU`. Both result tables use the same mapping. `COEFFICIENT`
names remain unchanged because each follow-up has its own model.

Within each analysis and stratum, the unique key is `ANALYTE_NAME × FU`.
Available rows contain the common analyte slope; unavailable rows preserve the
same key. There are no `ARM`, `CONTRAST`, `TREATMENT`, or `REFERENCE` columns.

Example:

```text
ANALYTE_NAME  FU  EFFECT_SIZE  SE     P_VALUE  STATUS         BH_P_VALUE
protein_A     1   0.312        0.067  0.000    ok             0.002
protein_B     1  -0.028        0.061  0.647    ok             0.712
protein_C     2   NA           NA     NA       not_estimable  NA
```

Common columns:

| Column | Meaning |
|:---|:---|
| `ANALYTE_NAME` | Analyte identifier |
| `FU` | Follow-up level for this model |
| `EFFECT_SIZE` | Analyte coefficient estimate |
| `SE` | Standard error |
| `P_VALUE` | Raw p-value |
| `STATUS` | `ok`, `not_estimable` (no usable/estimable analyte inference), or `fit_error` (model fitting raised an error) |
| `BH_P_VALUE` | BH among available tests within `FU`; analyses and strata remain separate |

Additional columns:

| Column | Present when | Meaning |
|:---|:---|:---|
| `HAZARD_RATIO` | Time-to-event outcome | `exp(EFFECT_SIZE)` |
| `BH_P_VALUE_FILTERED` | DNAm | BH among available tests within the filtered probe set; `NA` outside the set or when unavailable |
| `IN_FILTERED_SET` | DNAm | Logical membership in the filtered probe list, independent of inference |

`IN_FILTERED_SET` is added after batch assembly and is present only on DNAm
`outcome_effects`. It remains `TRUE` for an included probe with unavailable
inference. A missing filtered p-value alone cannot determine membership.

---

### Optional annotated proteomics results

Protein annotation is a separate post-processing step for the object returned
by `FAST_outcome_WAS()`. It returns an annotated copy without changing the input
object and does not apply to the separate object returned by
`FAST_outcome_WAS_reports()`.

```r
get_annotated_results(
  results,
  protein_annotation,
  fu_labels = NULL
)
```

`results` must be an OutcomeWAS result object. The function returns the same
nested result topology: `analysis_change` and `analysis_level`, each containing
`all`, `male`, and `female`, and each non-`NULL` stratum containing its
`coefficients` and `outcome_effects`. `NULL` strata and any other result fields
are preserved. Both result tables are annotated, and their rows for all observed
follow-ups remain together rather than being split into per-FU tables.

`protein_annotation` is a data frame requiring these columns:

| Column | Role |
|:---|:---|
| `AptName` | Unique translation key matched to each result table's `ANALYTE_NAME` |
| `SomaId` | SomaScan identifier |
| `TargetFullName` | Full target name |
| `Target` | Short target name |
| `UniProt` | UniProt identifier supplied by the translation table |
| `EntrezGeneID` | Entrez gene identifier |
| `EntrezGeneSymbol` | Entrez gene symbol |
| `Uniprot_Unique` | Uniqueness-qualified UniProt value |
| `Symbol_Unique` | Uniqueness-qualified gene-symbol value |

Missing required columns are errors. `AptName` must be non-missing, non-empty,
and unique; violations are errors because they would make the annotation join
ambiguous. Source column names must be unique and cannot reuse an output
annotation field. Existing `FU_LABEL` columns are accepted and validated.
The join preserves the OutcomeWAS row order and
row count. Analytes without an `AptName` match remain in the output with `NA`
annotation fields and produce a warning. If either table has no matched analytes
within an FU, the function stops. Translation rows unused by a result table are
allowed.

`fu_labels`, when supplied, is a named character vector whose names are the
character representations of `FU`, for example:

```r
c("1" = "12mo", "2" = "24mo", "3" = "3mo", "4" = "6mo")
```

Its names must be unique nonnegative-integer FU values and its values must be
nonblank labels. Baseline `0` is optional for annotation, allowing reuse of a
full pipeline map. Annotation-only label values may repeat for compatibility.
When labels are available, their resolved mapping must cover every FU in each
table. An explicit map may be completed from existing row labels or metadata,
but overlapping entries must agree. An existing `metadata$fu_labels` field is
completed with the resolved map; other metadata and legacy object structure
are preserved. Without an explicit map, annotation preserves and reconciles
labels already present in tables or metadata; disagreements are errors. This
supports arbitrary follow-up values without imposing CALERIE's four-visit
convention. `FU_LABEL` is omitted only when no labels are available.

For continuous outcomes with `fu_labels` supplied, annotated
`outcome_effects` preserve these columns:

```text
ANALYTE_NAME
SomaId
TargetFullName
Target
UniProt
EntrezGeneID
EntrezGeneSymbol
Uniprot_Unique
Symbol_Unique
FU
FU_LABEL
EFFECT_SIZE
SE
P_VALUE
STATUS
BH_P_VALUE
```

Without any supplied or inherited labels, the continuous table omits `FU_LABEL`.
For time-to-event outcomes, the same contract also preserves `HAZARD_RATIO`
in source-column order. All source columns following `FU` retain their
original relative order, so any additional fields are preserved.

For `coefficients`, annotation is placed before the original coefficient
fields. With labels, the standard continuous order is:

```text
ANALYTE_NAME
SomaId
TargetFullName
Target
UniProt
EntrezGeneID
EntrezGeneSymbol
Uniprot_Unique
Symbol_Unique
FU
FU_LABEL
COEFFICIENT
N_OBS
EFFECT_SIZE
SE
P_VALUE
BH_P_VALUE
```

Time-to-event coefficient tables retain `N_EVENTS` and `HAZARD_RATIO` in their
original relative positions. Any other source columns are also retained in
their original relative order after `FU` or `FU_LABEL`. Every coefficient row,
including adjustment terms, receives the annotation for the analyte whose model
produced that row.

`get_annotated_results()` performs no file I/O. Callers choose whether to save
the returned object:

```r
annotated_results <- get_annotated_results(
  results,
  protein_annotation,
  fu_labels = fu_labels
)
saveRDS(annotated_results, "Proteomics_3.3OWAS_INF_results_annotated.rds")
```

The CALERIE INF and MetS runners save their annotated copies separately as
`Proteomics_3.3OWAS_INF_results_annotated.rds` and
`Proteomics_3.3OWAS_MetS_results_annotated.rds`, leaving the original results
RDS files intact.

---

### `FAST_outcome_WAS_reports()`

When `fu_labels` is supplied, `pheno_summary`, `arm_counts`, and
`outcome_reports$analysis_sample_summary` contain `FU_LABEL` beside `FU`.
The mapping is retained in report metadata. Variable-summary keys stay numeric.

Returns:

```r
list(
  pheno_summary = ...,
  variable_summaries = ...,
  outcome_reports = ...,
  arm_counts = ...,
  metadata = ...
)
```

### `pheno_summary`

Counts by follow-up and sex.

```text
FU  FEMALE  N_SUBJECTS  N_CONTROL  N_TREATMENT  N_SAMPLES
0   0       85          42         43           85
0   1       93          46         47           93
1   0       83          41         42           83
1   1       91          45         46           91
```

Columns:

| Column | Meaning |
|:---|:---|
| `FU` | Follow-up level |
| `FEMALE` | Sex indicator |
| `N_SUBJECTS` | Number of unique subjects |
| `N_CONTROL` | Number of unique control subjects |
| `N_TREATMENT` | Number of unique subjects across all active arms |
| `N_SAMPLES` | Number of sample rows |

### `arm_counts`

Labeled counts by follow-up, sex, and treatment code supplement the familiar
pooled `N_TREATMENT` field. This table retains every arm separately; the label
mapping is also available in `metadata$treatment_labels`. Columns are `FU`,
`FEMALE`, `ARM`, `TREATMENT`, `IS_CONTROL`, `N_SUBJECTS`, and `N_SAMPLES`.
Requested arms absent from a particular FU/sex cell retain zero counts.

### `variable_summaries`

Sex-stratified summaries of omics values and requested covariates, grouped by
follow-up and every observed treatment arm. Codes remain in list names
(e.g., `omics_FU1_Tx2`), with labels supplied by report metadata.

Example entries:

```text
reports$variable_summaries$all$omics_FU0_Tx0
reports$variable_summaries$all$omics_FU1_Tx1
reports$variable_summaries$all$covariates_FU0_Tx0
reports$variable_summaries$female$covariates_FU2_Tx1
```

Each omics entry contains:

- `ANALYTE_NAME`
- `N_NONMISSING`
- `MEAN`
- `MEDIAN`
- `SD`
- `MIN`
- `MAX`

Each covariate entry contains:

- `COVARIATE_NAME`
- `TYPE`
- `N_NA`
- `SUMMARY`

### `outcome_reports`

Contains:

- `outcome_type`: `"continuous"` or `"tte"`.
- `analysis_sample_summary`: sample size available for each FU-specific model
  set.
- `outcome_summary`: subject-level outcome summary.

`analysis_sample_summary` has one row per nonzero follow-up:

| Column | Meaning |
|:---|:---|
| `FU` | Follow-up level |
| `N_SUBJECTS` | Subjects with both baseline and this follow-up |
| `N_BASELINE_SAMPLES` | Baseline samples contributing to this follow-up analysis |
| `N_FOLLOWUP_SAMPLES` | Follow-up samples contributing to this follow-up analysis |

`outcome_summary` is computed after reducing the phenotype data to one row per
subject, so repeated follow-up rows do not double-count the same outcome.

For one active arm, `GROUP` retains `all`, `control`, and `treatment`. With
multiple active arms, it uses `all`, `arm_0`, and `arm_<code>`, with `ARM` and
`TREATMENT` columns carrying codes and labels (`NA` for the `all` row).

Continuous outcome summary columns:

- `GROUP`
- `N_SUBJECTS`
- `MEAN`
- `MEDIAN`
- `SD`
- `MIN`
- `MAX`

Time-to-event outcome summary columns:

- `GROUP`
- `N_SUBJECTS`
- `N_EVENTS`
- `N_CENSORED`
- `EVENT_RATE`
- `TIME_MEAN`
- `TIME_MEDIAN`
- `TIME_MIN`
- `TIME_MAX`

---

## CALERIE DNAm Beta Runs

The INF and MetS runners follow the current Track 1.1.1
`CALERIE/DNAm/EWAS_DNAm/WTM_run_DNAm_betas.R` input layout and use the
repository at `~/FAST/GitHub/track-3.3`.

### Input files

The shared DNAm files are under `~/FAST/Data/CALERIE/Raw/DNAm/`:

| File | Used for |
|:---|:---|
| `GRSet_fully_filtered_bmiq_chunk.rds` | Numeric beta matrix, CpGs in row names and sample barcodes in column names; finite values in `[0, 1]` |
| `CALERIE_CPR_processed_pheno.rds` | Participant/sample/visit crosswalk, treatment, sex, age, site, BMI stratum, and genetic PCs |
| `CALERIE_control_pcs_rgset_goodsamples.csv` | Control-probe PCs matched through `filenames` to phenotype `Barcode` |
| `Cell_PCs.csv` | Cell-composition PCs matched through `SAMPLE_ID` |

The outcome files are under `~/FAST/Data/CALERIE/Raw/`:

| Runner | File | Columns selected |
|:---|:---|:---|
| INF | `INF_CALERIE_24mo_Outcome.csv` | `DEID` becomes `SUBJECT_ID`; `INF_Score` becomes `OUTCOME` |
| MetS | `MetS_CALERIE_24mo_Outcome.csv` | `DEID` becomes `SUBJECT_ID`; `MetS_Score` becomes `OUTCOME` |

Each outcome file must contain one row per subject. Its 24-month score is
joined to that subject's methylation visits. An optional CSV row-index column
is ignored by selecting the outcome columns by name.

The 24-month outcome is modeled from **every methylation follow-up**. Its
measurement time does not restrict the predictor visits. The runners preserve
the raw `fu` coding used by Track 1.1.1:

| Methylation visit | These OutcomeWAS runners | Track 1.1.1 beta runner |
|:---|:---|:---|
| Baseline | `FU = 0` | `FU = 0` |
| 12 months | `FU = 1` | `FU = 1` |
| 24 months | `FU = 2` | `FU = 2` |

Both `analysis_change` and `analysis_level` therefore contain `FU = 1` and
`FU = 2` against the same subject-level INF or MetS outcome. Baseline
methylation is the adjustment in each model, not a separate `FU = 0` outcome
effect. Each follow-up uses its own subjects with baseline and that follow-up;
a subject does not need measurements at both follow-ups to contribute.

Before model fitting, the runners require at least one baseline-paired subject
at each intended follow-up and log the visit labels and paired-subject counts.
Corrected results use the same `ANALYTE_NAME x FU` visit keys as the Track 1.1.1
beta treatment results for mediation; no follow-up relabeling is needed.

As in the 1.1.1 beta runner, the model uses genetic PCs `snppc1.x`–`snppc3.x`,
`agebl`, `deidsite`, `bmistrat`, cell PCs `cell_PC1`–`cell_PC4`, and control
PCs `PC1`–`PC3`. Age and genetic PCs are standardized before outcome-specific
filtering. Samples must have methylation and complete required phenotype,
covariate, and outcome values. Baseline/follow-up pairing is then enforced by
the pipeline. The runners use the existing cell PCs directly and do not
require the unused raw cell-count columns or run the 1.1.1 DunedinPACE helper.

### Output files

Each outcome has a dedicated directory under `~/FAST/Outputs/3.3/`:

| Outcome | Directory and filename prefix |
|:---|:---|
| INF | `DNAm_betas_3.3OWAS_INF` |
| MetS | `DNAm_betas_3.3OWAS_MetS` |

Within each directory, `<prefix>` is the value in the table above:

```text
<prefix>_results.rds
<prefix>_reports.rds
<prefix>_checkpoints/{change,level}/{all,male,female}/FU<n>/batch_<n>.rds
run.log
Figures/change/
Figures/level/
```

The results and report RDS objects use the nested schemas documented above.
Result estimates and report methylation summaries remain on the beta scale.
These paths are separate from legacy M-value runs and from the 1.1.1 results.
Resume only an unchanged run; changed inputs or settings require a new
checkpoint directory.

**Migrating from the previous 24-month-only beta run:** archive/deprecate the
entire previous outcome directory before launching these corrected runners.
The configured output paths are unchanged, so the archived directory must no
longer occupy the active path. Start with no old checkpoints: the previous
beta run stored 24-month fits under `FU1`, while corrected `FU1` means
12 months. Reusing those files would silently substitute 24-month fits for
the intended 12-month analysis. Preserve the archived results separately.

### Running

The runners set the working directory to the configured repository so the
bundled DNAm probe lists resolve correctly. They source `outcomewas/main.R`
and `outcomewas/R/plotting_helpers.R`.

```bash
Rscript ~/FAST/GitHub/track-3.3/outcomewas/CALERIE/DNAm/INF_24mo/run_DNAm_INF_24mo.R
Rscript ~/FAST/GitHub/track-3.3/outcomewas/CALERIE/DNAm/MetS_24mo/run_DNAm_Mets_24mo.R
```

Run one outcome at a time. Each is configured for 47 workers on the 48-vCPU
host, with BLAS/OpenMP threads capped at one per process and checkpoint
batches of 2,000 CpGs. Both analysis and reports enable `verbose = TRUE` and
append timestamped progress to `run.log`.

Reports remain serial. OutcomeWAS avoids the Track 1.1.1 per-CpG randomization
tests and repeated row-binding, but still computes summaries for every CpG
within each stratum, visit, and treatment arm. Progress logging does not change
that computation, and the full DNAm report runtime has not been benchmarked here.

---

## Failure Behavior

- Invalid required columns or invalid field types stop the run.
- Non-consecutive `FU` encoding stops the run unless `fu_labels` names every
  observed code.
- CALERIE DNAm beta runners stop before model fitting if either the 12-month
  or 24-month baseline-paired sample set is empty.
- Non-constant within-subject outcome, sex, or treatment stops the run.
- Time-to-event validation warns that `OUTCOME_TIME` is assumed to be measured
  in years.
- Analyte-level model errors emit warnings and retain an `outcome_effects` row
  with `STATUS = "fit_error"` and `NA` inference.
- Unavailable analyte inference, including zero-event survival cells, retains
  `STATUS = "not_estimable"` rows. An entirely unavailable cell remains visible.
- BH correction excludes unavailable p-values. DNAm filtered-set membership
  remains independent of inference availability.
