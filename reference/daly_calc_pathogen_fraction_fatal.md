# Calculate fatal pathogen distribution (P\_{Lk})

Computes, for an infectious syndrome L, the share of fatal cases
(deaths) associated with each pathogen k, per hospital and pooled:

## Usage

``` r
daly_calc_pathogen_fraction_fatal(
  data,
  syndrome_col,
  syndrome_name,
  specimen_col = NULL,
  specimen_name = NULL,
  polymicrobial_col = NULL,
  patient_col,
  pathogen_col,
  outcome_col,
  death_value = "Death",
  glass_ref = NULL,
  facility_col = NULL,
  facility_name = NULL,
  pathogen_name = NULL,
  polymicrobial_weight = c("full", "split")
)
```

## Arguments

- data:

  Data frame of facility-level microbiology records.

- syndrome_col:

  Character. Column containing infectious syndrome labels (L).

- syndrome_name:

  Character. Syndrome to analyse.

- specimen_col:

  Character or NULL. Column containing specimen type. If `NULL`, no
  specimen filter is applied.

- specimen_name:

  Character or NULL. Specimen to restrict to (e.g., `"Blood"`). Required
  when `specimen_col` is provided.

- polymicrobial_col:

  Character or `NULL`. Column flagging polymicrobial rows (1/0); needed
  only for the GLASS filter.

- patient_col:

  Character. Case identifier column. Use an admission ID to count
  admissions.

- pathogen_col:

  Character. Pathogen (organism) column (k).

- outcome_col:

  Character. Final outcome column.

- death_value:

  Character. Value indicating a fatal outcome. Default `"Death"`.

- glass_ref:

  Character vector of valid pathogen names, or a data frame with columns
  `specimen` and `pathogen`. Applied to polymicrobial rows only. When
  `specimen_name` is `NULL` and `glass_ref` is a data frame, all
  pathogens in the reference are used. `NULL` skips GLASS filtering.

- facility_col:

  Character or NULL. Facility identifier column. When provided without
  `facility_name`, returns both facility-level and pooled fractions.

- facility_name:

  Character or NULL. Restricts to a single facility.

- pathogen_name:

  Character vector or NULL. Filter to specific pathogen(s).

- polymicrobial_weight:

  One of `"full"` (default) or `"split"`. See "Cases with more than one
  pathogen".

## Value

A list with `P_Lk_fatal` (pooled over hospitals: `pathogen_col`,
`N_F_LK`, `N_F_L`, `P_Lk_fatal`) and, when `facility_col` is supplied
without `facility_name`, `facility_level`: one row per hospital x
pathogen with `N_F_hLK` (numerator), `N_F_hL` (the hospital's
denominator) and `P_Lk_fatal`. Pooled fractions are sums of numerators
over sums of denominators.

## Details

\$\$P\_{h,L,k} = \frac{N^{F}\_{h,L,k}}{N^{F}\_{h,L}}\$\$

(columns `N_F_hLK` and `N_F_hL` of `facility_level`). It is the fatal
counterpart of
[`daly_calc_pathogen_fraction_nonfatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_pathogen_fraction_nonfatal.md)
and follows the same rules; it splits the baseline YLL by pathogen
(\\YLL\_{h,k} = \sum_L \text{base\\YLL}\_{h,L} \times P\_{h,L,k}\\).

## Cases with more than one pathogen (`polymicrobial_weight`)

- `"full"` (default):

  Each death counts fully for every pathogen it has: \\N^{F}\_{h,L,k}\\
  is the number of distinct fatal cases with pathogen k, and
  \\N^{F}\_{h,L}\\ the number of distinct fatal cases with syndrome L in
  hospital h (counted before any pathogen, GLASS or blank-pathogen
  filtering); it equals `D_h_L` from
  [`daly_count_fatal_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_fatal_cases.md)
  for the same data. Fractions sum to more than 1 when deaths have
  several pathogens, so pathogen-specific YLL overlap and must not be
  summed across pathogens.

- `"split"`:

  Each death has total weight 1, split equally across its \\m\\
  pathogens (weight \\1/m\\); \\N^{F}\_{h,L}\\ is the number of deaths
  retained after filtering. Fractions sum to 1. (The behaviour before
  version 0.1.0.9049.)

Use an admission identifier as `patient_col` (e.g. `"readmission_id"`)
to count admissions, so the denominator matches \\D\_{h,L}\\. Rows with
a blank or missing pathogen are dropped from the numerator (reported in
a message). The GLASS filter, when `glass_ref` is given, applies to rows
flagged in `polymicrobial_col` only. `pathogen_name` restricts the
pathogens returned but, with `"full"`, not the denominator.
