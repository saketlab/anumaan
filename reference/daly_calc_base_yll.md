# Calculate the Baseline YLL by Syndrome and Hospital

Computes the years of life lost from the deaths of each infectious
syndrome L at each hospital h, before any pathogen or resistance split:

## Usage

``` r
daly_calc_base_yll(
  data,
  syndrome_col,
  syndrome_name = NULL,
  admission_col,
  outcome_col,
  death_value = "Death",
  age_bin_col,
  facility_col = NULL,
  sex_col = NULL,
  by_sex = FALSE,
  male_value = "Male",
  female_value = "Female",
  le_path = system.file("extdata", "life_expectancy_all.csv", package = "anumaan"),
  age_bin_map = c(`<1` = "0-1")
)
```

## Arguments

- data:

  Data frame with one or more rows per admission.

- syndrome_col:

  Character. Syndrome column.

- syndrome_name:

  Character vector or `NULL`. Syndrome(s) to include (matched ignoring
  case and spacing); `NULL` = all.

- admission_col:

  Character. Admission identifier column.

- outcome_col:

  Character. Final outcome column.

- death_value:

  Character. Value of `outcome_col` marking a death. Default `"Death"`.

- age_bin_col:

  Character. Column of age bins in the life table's labels (`"0-1"`,
  `"1-5"`, `"5-10"`, ..., `"85+"`); recode others with `age_bin_map`.

- facility_col:

  Character or `NULL`. Hospital column; `NULL` pools all records.

- sex_col:

  Character or `NULL`. Sex column (needed for `by_sex = TRUE`).

- by_sex:

  Logical. Stratify by sex and use sex-specific life expectancy. Default
  `FALSE`.

- male_value, female_value:

  Character. Values of `sex_col` for males and females.

- le_path:

  Character. Life table file (default: the bundled India table).

- age_bin_map:

  Named character vector recoding age-bin labels to the life table's.
  Default `c("<1" = "0-1")`.

## Value

A list:

- `total`:

  One row per (hospital x) syndrome: `D_h_L`, `n_age_missing` (deaths
  without an age bin, spread over the bins) and `base_YLL_h_L`.

- `by_age`:

  One row per (hospital x) syndrome x age bin: `n_observed`, `p_hat`,
  `D_x`, `e_x` (life expectancy; with `by_sex`, the death-weighted mean
  over sexes) and `base_YLL`. Sums to `total`.

- `by_sex`:

  With `by_sex = TRUE`: one row per (hospital x) syndrome x sex:
  `n_observed`, `D_s`, `base_YLL`. Sums to `total`.

- `by_age_sex`:

  With `by_sex = TRUE`: the age bin x sex cells the totals are built
  from.

## Details

\$\$D^x\_{h,L} = D\_{h,L} \times \hat p\_{h,L,x}, \qquad
\text{base\\YLL}\_{h,L} = \sum_x D^x\_{h,L}\\ e^\*\_x\$\$

where \\D\_{h,L}\\ is the number of fatal admissions
([`daly_count_fatal_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_fatal_cases.md)),
\\\hat p\_{h,L,x}\\ the observed proportion of those deaths in age bin x
(among deaths with a known age bin), and \\e^\*\_x\\ the life expectancy
at age bin x. With `by_sex = TRUE` the strata are age bin x sex and the
sex-specific life expectancy is used; deaths of another or unknown sex
use the combined life expectancy.

Because \\D\_{h,L}\\ and \\\hat p\\ come from the same deaths,
\\D^x\_{h,L}\\ equals the observed deaths in bin x; deaths with a
missing age bin are spread over the bins in proportion (`n_age_missing`
reports how many) instead of being dropped.

## See also

[`daly_count_fatal_cases`](https://saketlab.github.io/anumaan/reference/daly_count_fatal_cases.md)

## Examples

``` r
d <- data.frame(
  readmission_id = sprintf("A%d", 1:5), hospital = "H1",
  syndrome = "BSI", outcome = c("Death", "Death", "Death", "Discharged", "Death"),
  age_bin = c("40-45", "60-65", "60-65", "20-25", NA),
  sex = c("Male", "Female", "Male", "Male", "Female")
)
daly_calc_base_yll(d, "syndrome", NULL, "readmission_id", "outcome",
  age_bin_col = "age_bin", facility_col = "hospital"
)$total
#> Fatal cases: 4 fatal admission(s) across 1 syndrome(s) and 1 hospital(s).
#> Baseline YLL: 4 death(s), 1 without an age bin (spread over the bins); total base YLL = 95.5.
#>   hospital syndrome D_h_L n_age_missing base_YLL_h_L
#> 1       H1      BSI     4             1     95.46667
```
