# Fit the Relative Risk of Death with a Logistic Regression

For each pathogen and antibiotic class, fits a logistic regression to
the death of admissions that died or were discharged alive:

## Usage

``` r
daly_fit_mortality_rr(
  data,
  admission_id_col = "PatientInformation_id",
  cluster_id_col = NULL,
  facility_col = "center_name",
  organism_col = "organism_name",
  syndrome_col = "syndrome",
  infection_type_col = "infection_type",
  antibiotic_class_col = "antibiotic_class",
  antibiotic_name_col = "antibiotic_name",
  antibiotic_value_col = "antibiotic_value",
  date_culture_col = "date_of_first_positive_culture",
  final_outcome_col = "final_outcome",
  death_value = "Death",
  survivor_value = "Discharged",
  age_col = "Age",
  sex_col = "Gender",
  unit_type_col = NULL,
  syndrome_name = NULL,
  organism_name = NULL,
  classes = NULL,
  hospital_effect = c("fixed", "none", "stratified"),
  reference_hospital = NULL,
  intermediate_as_resistant = TRUE,
  hai_value = "HAI",
  cai_value = "CAI",
  icu_values = c("ICU", "Intensive Care", "Critical Care", "PICU", "NICU"),
  firth = TRUE,
  min_n = 20L,
  min_resistant = 5L,
  min_susceptible = 5L,
  min_deaths = 10L,
  flag_min = 10L,
  ci_method = c("bootstrap", "delta", "none"),
  n_boot = 1000L,
  conf_level = 0.95,
  seed = NULL,
  return_draws = FALSE,
  patient_id_col = NULL,
  comorbidity_col = NULL,
  date_admission_col = NULL,
  final_outcome_date_col = NULL,
  hai_threshold_hours = NULL,
  phi_threshold = NULL
)
```

## Arguments

- data:

  Data frame with one row per antibiotic test result.

- admission_id_col:

  Character. Admission identifier; the unit of analysis. Default
  `"PatientInformation_id"`.

- cluster_id_col:

  Character or `NULL`. Identifier clustering repeated admissions of the
  same patient (bootstrap and sandwich covariance). `NULL` clusters by
  admission.

- facility_col:

  Character or `NULL`. Hospital column. `NULL` pools everything and
  forces `hospital_effect = "none"`.

- organism_col:

  Character. Pathogen column.

- syndrome_col:

  Character. Syndrome column (used with `syndrome_name`).

- infection_type_col:

  Character or `NULL`. Column holding the HAI/CAI classification.
  Default `"infection_type"`.

- antibiotic_class_col, antibiotic_name_col, antibiotic_value_col:

  Character. Antibiotic class, drug name and S/I/R result columns.

- date_culture_col:

  Character. Culture date column, used to take covariates from each
  admission's earliest culture of the pathogen.

- final_outcome_col:

  Character. Final outcome column.

- death_value, survivor_value:

  Character vectors. Outcome values coded as death (1) and as discharged
  alive (0). Other values are excluded.

- age_col, sex_col:

  Character or `NULL`. Age and sex columns; `NULL` leaves the covariate
  out.

- unit_type_col:

  Character or `NULL`. Ward / ICU column.

- syndrome_name:

  Character or `NULL`. Restrict to one syndrome.

- organism_name:

  Character vector or `NULL`. Pathogens to model.

- classes:

  `NULL` (all classes), a character vector, or a named list of character
  vectors (a panel per pathogen).

- hospital_effect:

  One of `"fixed"`, `"none"`, `"stratified"`.

- reference_hospital:

  Character or `NULL`. Reference level of the hospital fixed effect;
  `NULL` uses the hospital with most admissions. Does not change any
  estimate.

- intermediate_as_resistant:

  Logical. See "Resistance".

- hai_value, cai_value:

  Character. Values of `infection_type_col` for HAI and CAI.

- icu_values:

  Character vector. Values of `unit_type_col` counted as ICU
  (case-insensitive substrings).

- firth:

  Logical. Fit by Firth's penalised likelihood. Default `TRUE`.

- min_n, min_resistant, min_susceptible:

  Integer. Minimum admissions, resistant and susceptible admissions for
  a model.

- min_deaths:

  Integer. Minimum deaths, and minimum survivors, for a model.

- flag_min:

  Integer. Hospitals with fewer resistant or susceptible admissions than
  this are flagged `low_support`.

- ci_method:

  One of `"bootstrap"`, `"delta"`, `"none"`.

- n_boot:

  Integer. Bootstrap replicates. Default 1000.

- conf_level:

  Numeric. Confidence level. Default 0.95.

- seed:

  Integer or `NULL`. Random seed for the bootstrap.

- return_draws:

  Logical. Return the bootstrap replicates.

- patient_id_col:

  Deprecated. Use `admission_id_col`.

- comorbidity_col, date_admission_col, final_outcome_date_col,
  hai_threshold_hours, phi_threshold:

  Deprecated and ignored: comorbidity is no longer a covariate and
  HAI/CAI is read from `infection_type_col`.

## Value

A list with:

- `rr`:

  One row per pathogen x class (x hospital for `"stratified"`): counts
  (admissions, R, S, deaths), observed death rates of R and S
  admissions, `OR_death` with interval, `beta_logit`,
  `se_logit_cluster`, all-hospital `p_R`, `p_S`, `RR_death` and
  `risk_difference` with intervals, `RxHospital_p`, covariates and
  settings.

- `hospital`:

  One row per pathogen x class x hospital: counts, observed and
  predicted death rates of R and S admissions (a calibration check),
  `p_R`, `p_S`, `RR_death`, `risk_difference` with intervals,
  `low_support`, `zero_deaths`, `all_deaths`, `fallback_all_admissions`.

- `draws`:

  When `return_draws = TRUE` and `ci_method = "bootstrap"`: a list named
  `"pathogen | class"` (`"pathogen | class | hospital"` for
  `"stratified"`), each with `OR_death` (vector), `p_R`, `p_S`,
  `RR_death` (replicate x hospital matrices) and `p_R_all`, `p_S_all`,
  `RR_death_all` (vectors).

- `skipped`:

  Pathogen x class (x hospital) combinations not fitted, with the
  reason.

- `outcomes`:

  Admissions per final outcome and whether the outcome was used.

## Details

\$\$\mathrm{logit}\\P(Death_i = 1) = \beta_0 + \beta_R R_i + \beta_1
Age_i + \beta_2 Sex_i + \beta_3 HAI_i + \beta_4 ICU_i +
\gamma\_{h(i)}\$\$

and returns the odds ratio \\OR = \exp(\beta_R)\\ and, by g-computation,
the risk of death of resistant admissions (`p_R`), of the same
admissions had they been susceptible (`p_S`) and their ratio
`RR_death = p_R / p_S`, per hospital and for all hospitals combined.

## Cohort and unit of analysis

One row per admission x pathogen x antibiotic class. Only admissions
whose final outcome is `death_value` (death = 1) or `survivor_value`
(death = 0) are modelled; other outcomes (e.g. left against medical
advice, referred, blank) have an unknown vital status and are excluded
and counted in `outcomes`. An admission with several pathogens enters
each pathogen's models.

## Resistance (worst phenotype)

As in
[`daly_fit_los_rr()`](https://saketlab.github.io/anumaan/reference/daly_fit_los_rr.md):
a class is resistant (`R = 1`) when any result of that pathogen for any
drug in the class is R, and susceptible (`R = 0`) when it was tested and
no result is R. Results of other pathogens in the admission are not
used. With `intermediate_as_resistant = TRUE`, I counts as R except for
colistin (I -\> S); with `FALSE`, I results are dropped.

## Covariates

Taken from each admission's earliest culture of the pathogen: HAI (1 if
`infection_type_col` equals `hai_value`, 0 if `cai_value`, otherwise
missing), age (linear), sex and ICU (when `unit_type_col` is given).
Admissions with a missing covariate are dropped from that model
(`n_dropped_covariates`); a covariate with no variation in a model is
left out of it.

## Hospital effect

- `"fixed"` (default):

  One model per pathogen x class across all hospitals with hospital as a
  fixed effect: each hospital has its own baseline risk of death and the
  odds ratio of resistance is shared. Because the odds ratio is shared,
  the hospital RR differs with the hospital's baseline risk (it is
  closer to the OR where deaths are rarer).

- `"none"`:

  One model with no hospital term.

- `"stratified"`:

  A separate model in each hospital.

`RxHospital_p` is the likelihood-ratio p-value for adding a resistance x
hospital interaction (unpenalised fit).

## p_R, p_S and RR_death

For the resistant admissions of a hospital, each admission's predicted
risk is computed twice, with `R = 1` and with `R = 0`, keeping its other
covariates and hospital: \$\$p\_{R,h} = \frac{1}{n\_{R,h}} \sum\_{i \in
R_h} \mathrm{expit}(\eta_i \mid R_i = 1), \quad p\_{S,h} =
\frac{1}{n\_{R,h}} \sum\_{i \in R_h} \mathrm{expit}(\eta_i \mid R_i =
0), \quad RR\_{death,h} = p\_{R,h} / p\_{S,h}\$\$ `p_S` is the risk the
resistant admissions would have had with a susceptible infection, so
`RR_death` is standardised to the resistant admissions. A hospital with
no resistant admissions in a class is averaged over all its admissions
instead (`fallback_all_admissions = TRUE`). The all-hospital values in
`rr` are averaged over every resistant admission. With no covariates and
no Firth correction, `p_R` and `p_S` are the observed death rates of R
and S admissions and `RR_death` their ratio.

## Firth correction

With `firth = TRUE` (default) the model is fitted by Firth's penalised
likelihood, which gives finite estimates when a hospital has no deaths
(or only deaths) in a pathogen x class, and reduces small-sample bias.
Such hospitals are flagged `zero_deaths` / `all_deaths`. With
`firth = FALSE` the model is an ordinary logistic regression and those
hospitals are dropped from the model and listed in `skipped`.

## Confidence intervals

- `"bootstrap"` (default):

  Clusters (`cluster_id_col`, e.g. a patient ID; the admission when
  `NULL`) are resampled within each hospital, the model is refitted, and
  the OR, `p_R`, `p_S`, `RR_death` and the risk difference are
  recomputed. Intervals are percentiles of the replicates.

- `"delta"`:

  Delta method with a cluster-robust (sandwich) covariance matrix.

- `"none"`:

  No intervals.

## See also

[`daly_assign_mortality_rr_to_profiles`](https://saketlab.github.io/anumaan/reference/daly_assign_mortality_rr_to_profiles.md),
[`daly_calc_paf_mortality`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_mortality.md),
[`daly_fit_los_rr`](https://saketlab.github.io/anumaan/reference/daly_fit_los_rr.md)
