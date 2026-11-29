# Assign the Relative Risk of Death to Resistance Profiles

Gives each resistance profile the relative risk of death of its dominant
class (the max rule): among the classes the profile is resistant to, the
one with the highest `RR_death` in the profile's own hospital. The
all-susceptible profile has `RR_death_profile = 1`.

## Usage

``` r
daly_assign_mortality_rr_to_profiles(
  profiles,
  mort_fit,
  pathogen_col = "pathogen",
  profile_col = "profile",
  probability_col = "mean",
  hospital_col = "hospital",
  classes_col = "classes",
  class_order = NULL,
  fallback_rr = 1
)
```

## Arguments

- profiles:

  Data frame of profile strings, one row per (hospital x) pathogen x
  profile, e.g. `burden_profile_estimates_by_hospital.csv`.

- mort_fit:

  The list returned by
  [`daly_fit_mortality_rr()`](https://saketlab.github.io/anumaan/reference/daly_fit_mortality_rr.md).

- pathogen_col:

  Character. Pathogen column of `profiles`.

- profile_col:

  Character. Profile-string column. Default `"profile"`.

- probability_col:

  Character. Profile probability (R') column; copied to `probability`.
  Default `"mean"`.

- hospital_col:

  Character or `NULL`. Hospital column; `NULL` or absent uses the
  all-hospital estimates. Copied to `hospital`.

- classes_col:

  Character. Column holding the class order as one `;`-separated string.
  Default `"classes"`.

- class_order:

  `NULL`, a character vector or a named list of character vectors (one
  per pathogen); overrides `classes_col`.

- fallback_rr:

  Numeric. RR for a resistant class with no estimate. Default 1.

## Value

Named list (one data frame per pathogen): the profile rows with
`probability`, `hospital`, `dominant_class`, `RR_death_profile` with
`RR_death_lower_profile` / `RR_death_upper_profile`, `p_R_profile`,
`p_S_profile` (risks of the dominant class) and `mort_level`.

## Details

Profiles are the strings of R/S letters of a burden table (one row per
hospital x pathogen x profile), whose letters follow the class order in
`classes_col` (or `class_order`). Class names are matched to the
mortality results ignoring case and punctuation, and pathogens ignoring
case and spacing.

## Hospital-specific RR

Because the mortality model shares the odds ratio, not the risk ratio,
`RR_death` differs between hospitals, so the dominant class of the same
profile can differ between hospitals. A profile row whose hospital has
no estimate for a class (e.g. the burden table's all-hospital `"ALL"`
rows, or a hospital outside the model) takes the all-hospital estimate
from `mort_fit$rr` (`mort_level = "network"`). A resistant class with no
estimate at all takes `fallback_rr` (`mort_level = "fallback"`). Ties go
to the first class in class order.

## See also

[`daly_fit_mortality_rr`](https://saketlab.github.io/anumaan/reference/daly_fit_mortality_rr.md),
[`daly_calc_paf_mortality`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_mortality.md)
