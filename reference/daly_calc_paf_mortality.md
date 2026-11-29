# Compute the Mortality Population Attributable Fraction per Resistance Profile

Multi-category Levin formula with the relative risk of death of each
profile's dominant class, per hospital:

## Usage

``` r
daly_calc_paf_mortality(
  profiles_with_rr,
  probability_col = "probability",
  rr_profile_col = "RR_death_profile",
  profile_col = "profile",
  hospital_col = "hospital"
)
```

## Arguments

- profiles_with_rr:

  Named list (one data frame per pathogen) from
  [`daly_assign_mortality_rr_to_profiles()`](https://saketlab.github.io/anumaan/reference/daly_assign_mortality_rr_to_profiles.md).

- probability_col:

  Character. Profile probability (R') column. Default `"probability"`.

- rr_profile_col:

  Character. Profile-level RR column. Default `"RR_death_profile"`.

- profile_col:

  Character. Profile label column. Default `"profile"`.

- hospital_col:

  Character or `NULL`. Hospital column used to group profiles. Default
  `"hospital"`.

## Value

Named list (one entry per pathogen) containing:

- `per_profile`: the profiles with `numerator_mort` (\\R'(RR - 1)\\),
  `denominator_mort` (the group's \\1 + \sum R'(RR - 1)\\) and
  `PAF_mortality`.

- `by_hospital`: one row per hospital with `sum_probability`,
  `denominator_mort` and `PAF_k_mort`.

- `PAF_k_mort`, `denominator_mort`: the values for a single group; `NA`
  when there are several hospitals (use `by_hospital`).

## Details

\$\$\text{PAF}\_{h,k,\delta} =
\frac{R'\_{h,k,\delta}\\(RR\_{h,k,d^\*(\delta)} - 1)} {1 +
\sum\_{\delta'} R'\_{h,k,\delta'}\\(RR\_{h,k,d^\*(\delta')} - 1)},
\qquad \text{MortPAF}\_{h,k} = \sum\_\delta \text{PAF}\_{h,k,\delta}\$\$

where \\R'\_{h,k,\delta}\\ is the share of profile \\\delta\\ among
pathogen k's infections in hospital h (summing to 1 within the hospital)
and \\RR\_{h,k,d^\*(\delta)}\\ the relative risk of death of its
dominant class. The all-susceptible profile has RR = 1 and contributes
0. `MortPAF` is the fraction of pathogen k's deaths in hospital h that
would not have occurred had every infection been susceptible.

Profiles are grouped by `hospital_col`; without that column (or when it
is entirely missing) all rows of a pathogen form one group. The
probabilities of each group should sum to 1; a group that does not is
reported in a warning and used as given.

**Usage pipeline:**

      mort <- daly_fit_mortality_rr(data, ...)
      prof <- daly_assign_mortality_rr_to_profiles(burden_table, mort)
      paf  <- daly_calc_paf_mortality(prof)
