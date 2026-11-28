# Calculate non-fatal pathogen distribution (P'\_{Lk})

Computes, for an infectious syndrome L, the share of non-fatal
(discharged) cases associated with each pathogen k, per hospital and
pooled:

## Usage

``` r
daly_calc_pathogen_fraction_nonfatal(
  data,
  syndrome_col,
  syndrome_name,
  specimen_col = NULL,
  specimen_name = NULL,
  polymicrobial_col = NULL,
  patient_col,
  pathogen_col,
  outcome_col,
  discharged_value = "Discharged",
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

  Character. Final patient outcome column.

- discharged_value:

  Character. Value of `outcome_col` indicating a non-fatal (discharged)
  outcome. Default `"Discharged"`.

- glass_ref:

  Character vector of valid pathogen names, or a data frame with columns
  `specimen` and `pathogen`. Applied to polymicrobial patients only.
  When `specimen_name` is `NULL` and `glass_ref` is a data frame, all
  pathogens in the reference are used regardless of specimen. `NULL`
  skips GLASS filtering.

- facility_col:

  Character or NULL. Facility identifier column. When provided without
  `facility_name`, returns both facility-level and pooled P_LK.

- facility_name:

  Character or NULL. Restricts to a single facility.

- pathogen_name:

  Character vector or NULL. Filter to specific pathogen(s).

- polymicrobial_weight:

  One of `"full"` (default) or `"split"`. See "Cases with more than one
  pathogen".

## Value

A list with `P_Lk_prime` (pooled over hospitals: `pathogen_col`,
`N_NF_LK`, `N_NF_L`, `P_Lk_prime`) and, when `facility_col` is supplied
without `facility_name`, `facility_level`: one row per hospital x
pathogen with `N_NF_hLK` (numerator), `N_NF_hL` (the hospital's
denominator) and `P_Lk_prime`. Pooled fractions are sums of numerators
over sums of denominators.

## Details

\$\$P'\_{h,L,k} = \frac{N^{NF}\_{h,L,k}}{N^{NF}\_{h,L}}\$\$

(columns `N_NF_hLK` and `N_NF_hL` of `facility_level`).

## Cases with more than one pathogen (`polymicrobial_weight`)

- `"full"` (default):

  Each case counts fully for every pathogen it has: \\N^{NF}\_{h,L,k}\\
  is the number of distinct discharged cases with pathogen k, and
  \\N^{NF}\_{h,L}\\ is the number of distinct discharged cases with
  syndrome L in hospital h (counted before any pathogen, GLASS or
  blank-pathogen filtering); it equals `I_h_L` from
  [`daly_count_non_fatal_incident_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_non_fatal_incident_cases.md)
  for the same data. This matches pathogen-specific models in which a
  case with several pathogens enters each pathogen's model. Fractions
  sum to more than 1 when cases have several pathogens, so
  pathogen-specific burdens computed from them overlap and must not be
  summed across pathogens.

- `"split"`:

  Each case has total weight 1, split equally across its \\m\\ pathogens
  (weight \\1/m\\); \\N^{NF}\_{h,L}\\ is the number of cases retained
  after filtering. Fractions sum to 1, so pathogen-specific burdens add
  up to the syndrome total.

Use an admission identifier as `patient_col` (e.g. `"readmission_id"`)
to count admissions, so the denominator matches \\I\_{h,L}\\. Rows with
a blank or missing pathogen are dropped from the numerator (reported in
a message). The GLASS filter, when `glass_ref` is given, applies to rows
flagged in `polymicrobial_col` only; with a reference table and no
`specimen_name`, all pathogens in the table are valid. `pathogen_name`
restricts the pathogens returned but, with `"full"`, not the
denominator.

## Examples

``` r
fac <- data.frame(
  patient_id = c("P01", "P02", "P03", "P04", "P04", "P05", "P06"),
  syndrome = "BSI", poly = c(0, 0, 0, 1, 1, 0, 0),
  organism = c(
    "E. coli", "E. coli", "E. coli", "K. pneumoniae", "E. coli",
    "K. pneumoniae", "S. aureus"
  ),
  outcome = c(
    "Discharged", "Discharged", "Death", "Discharged", "Discharged",
    "Discharged", "Death"
  )
)
# P04 has two pathogens: counted fully for each
daly_calc_pathogen_fraction_nonfatal(fac, "syndrome", "BSI",
  polymicrobial_col = "poly", patient_col = "patient_id",
  pathogen_col = "organism", outcome_col = "outcome"
)
#> P'LK computed (full weighting): 2 pathogen(s), N^NF_L = 4 case(s).
#> $P_Lk_prime
#>        organism N_NF_LK N_NF_L P_Lk_prime
#> 1       E. coli       3      4       0.75
#> 2 K. pneumoniae       2      4       0.50
#> 
```
