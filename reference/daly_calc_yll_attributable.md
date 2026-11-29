# Compute YLL Attributable to Resistance

Years of life lost from deaths that would not have occurred had every
infection been susceptible, per hospital h, syndrome L and pathogen k:

## Usage

``` r
daly_calc_yll_attributable(
  profiles_with_rr,
  P_Lk_fatal_tbl,
  pathogen_col = "pathogen",
  plk_col = "P_Lk_fatal",
  base_yll_col = "base_YLL_h_L",
  facility_col = NULL,
  probability_col = "probability",
  dominant_class_col = "dominant_class",
  rr_col = "RR_death_profile",
  mort_draws = NULL,
  profile_draws = NULL,
  conf_level = 0.95,
  by_profile = FALSE,
  return_draws = FALSE
)
```

## Arguments

- profiles_with_rr:

  Named list (one data frame per pathogen) from
  [`daly_assign_mortality_rr_to_profiles()`](https://saketlab.github.io/anumaan/reference/daly_assign_mortality_rr_to_profiles.md).

- P_Lk_fatal_tbl:

  Data frame with one row per (hospital x) syndrome x pathogen holding
  `plk_col` and `base_yll_col`, e.g. the `facility_level` element of
  [`daly_calc_pathogen_fraction_fatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_pathogen_fraction_fatal.md)
  joined with `base_YLL_h_L` from
  [`daly_calc_base_yll()`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md).

- pathogen_col:

  Character. Pathogen column. Default `"pathogen"`.

- plk_col:

  Character. Fatal pathogen fraction column. Default `"P_Lk_fatal"`.

- base_yll_col:

  Character. Baseline YLL column. Default `"base_YLL_h_L"`.

- facility_col:

  Character or `NULL`. Hospital column of `P_Lk_fatal_tbl`; needed for
  hospital-specific profiles.

- probability_col, dominant_class_col, rr_col:

  Character. Profile probability, dominant class and RR columns of
  `profiles_with_rr`.

- mort_draws:

  `NULL` or the mortality bootstrap draws (see "Intervals").

- profile_draws:

  `NULL` or a data frame of profile-probability draws (see "Intervals").

- conf_level:

  Numeric. Confidence level. Default 0.95.

- by_profile:

  Logical. Also return YLL per resistant profile.

- return_draws:

  Logical. Also return `draws`: a matrix of the YLL of every paired
  draw, one row per row of `total` and one column per draw (column b
  uses mortality draw b and profile draw b). Needs `mort_draws`. Used by
  [`daly_calc_daly()`](https://saketlab.github.io/anumaan/reference/daly_calc_daly.md).

## Value

As
[`daly_calc_yll_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_associated.md),
with `MortPAF` and `YLL_attributable`.

## Details

\$\$YLL^{attrib}\_{h,L,k} = \text{base\\YLL}\_{h,L} \times P\_{h,L,k}
\times \text{MortPAF}\_{h,k}, \qquad \text{MortPAF}\_{h,k} =
\frac{\sum\_\delta R'\_{h,k,\delta}\\(RR\_{h,k,d^\*(\delta)} - 1)} {1 +
\sum\_\delta R'\_{h,k,\delta}\\(RR\_{h,k,d^\*(\delta)} - 1)}\$\$

The denominator equals that of
[`daly_calc_yll_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_associated.md),
so attributable YLL never exceed associated YLL when every RR is at
least 1. Inputs, intervals and outputs are as in
[`daly_calc_yll_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_associated.md).

## See also

[`daly_calc_paf_mortality`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_mortality.md)
