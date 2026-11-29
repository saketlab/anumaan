# Calculate the Fraction of Deaths Associated with Resistance

For each pathogen k and hospital h, the share of deaths that had a
resistant infection, from the profile shares among infections and the
relative risk of death of each profile's dominant class:

## Usage

``` r
daly_calc_resistance_prevalence_fatal(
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

- `per_profile`: the profiles with `resistant`, `numerator_R_kd` (\\R'
  \times RR\\), `denominator_assoc` (the group's denominator) and `R_kd`
  (the profile's share of deaths).

- `by_hospital`: one row per hospital with `sum_probability`,
  `resistant_share_infections` (\\\sum R'\\ over resistant profiles),
  `denominator_assoc` and `fraction_assoc`.

- `R_k` (= `fraction_assoc`) and `denominator_assoc` for a single group;
  `NA` when there are several hospitals (use `by_hospital`).

## Details

\$\$\text{Fraction}^{assoc}\_{h,k} = \frac{\sum\_{\delta}
R'\_{h,k,\delta}\\ RR\_{h,k,d^\*(\delta)}} {(1 - \sum\_{\delta}
R'\_{h,k,\delta}) \times 1 + \sum\_{\delta} R'\_{h,k,\delta}\\
RR\_{h,k,d^\*(\delta)}}\$\$

where the sums run over the resistant profiles and \\1 - \sum\_\delta
R'\_{h,k,\delta}\\ is the share of the all-susceptible profile (RR = 1).
The denominator is the expected number of deaths relative to all
infections being susceptible; it equals the denominator of
[`daly_calc_paf_mortality()`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_mortality.md).
Each resistant profile's own share of deaths (`R_kd`) is also returned.

Profiles are grouped by `hospital_col`; without that column (or when it
is entirely missing) all rows of a pathogen form one group. A profile is
resistant when its `dominant_class` is not `"all_susceptible"`; without
a `dominant_class` column, when its profile string contains an `"R"`.
