# Compute YLL Associated with Resistance

Years of life lost from deaths with a resistant infection, per hospital
h, syndrome L and pathogen k:

## Usage

``` r
daly_calc_yll_associated(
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

A list: `total` (`P_Lk_fatal_tbl` with `YLL_k` = base YLL x P, the
fraction and `YLL_associated`, with `_lower`/`_upper`, `n_draws` and
`uncertainty_sources` when draws are given); `by_pathogen` (summed over
syndromes per hospital x pathogen); and with `by_profile = TRUE`,
`by_profile` (one row per row x resistant profile: `R_prime`,
`RR_death`, `share` of the pathogen's deaths and the profile's YLL; rows
sum to the row's total).

## Details

\$\$YLL^{assoc}\_{h,L,k} = \text{base\\YLL}\_{h,L} \times P\_{h,L,k}
\times \text{Fraction}^{assoc}\_{h,k}, \qquad
\text{Fraction}^{assoc}\_{h,k} = \frac{\sum\_\delta R'\_{h,k,\delta}\\
RR\_{h,k,d^\*(\delta)}} {(1 - \sum\_\delta R'\_{h,k,\delta}) \times 1 +
\sum\_\delta R'\_{h,k,\delta}\\ RR\_{h,k,d^\*(\delta)}}\$\$

with sums over the resistant profiles \\\delta\\. `base_YLL` comes from
[`daly_calc_base_yll()`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md),
\\P\_{h,L,k}\\ from
[`daly_calc_pathogen_fraction_fatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_pathogen_fraction_fatal.md),
and \\R'\\ and \\RR\\ (the relative risk of death of the profile's
dominant class) from
[`daly_assign_mortality_rr_to_profiles()`](https://saketlab.github.io/anumaan/reference/daly_assign_mortality_rr_to_profiles.md).
Summed over syndromes, \\YLL\_{h,k} = \sum_L \text{base\\YLL}\_{h,L}
P\_{h,L,k}\\ times the fraction (`by_pathogen`). Pathogen-specific YLL
overlap when deaths have several pathogens and must not be summed across
pathogens.

## Intervals

With `mort_draws` (the `draws` element of
`daly_fit_mortality_rr(..., ci_method = "bootstrap", return_draws = TRUE)`)
the fraction is recomputed for every bootstrap draw, with each profile's
dominant class held at its point-estimate assignment; with
`profile_draws` (columns `pathogen`, `hospital`, `profile`, `draw`,
`probability`) the profile probabilities of draw b are paired with
mortality draw b. Percentile intervals follow. Without `profile_draws`,
profile probabilities are held at their point estimates
(`uncertainty_sources = "RR only"`). `base_YLL` and \\P\\ are observed
counts and carry no uncertainty.

## See also

[`daly_calc_yll_attributable`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_attributable.md),
[`daly_calc_base_yll`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md),
[`daly_calc_resistance_prevalence_fatal`](https://saketlab.github.io/anumaan/reference/daly_calc_resistance_prevalence_fatal.md)
