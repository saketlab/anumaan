# Count Fatal Cases by Syndrome and Hospital

Counts the deaths from an infectious syndrome L at each hospital h,
\\D\_{h,L}\\: the number of distinct admissions with syndrome L whose
final outcome is death. This is the direct count used for the baseline
YLL (see
[`daly_calc_base_yll()`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md));
it is the fatal counterpart of
[`daly_count_non_fatal_incident_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_non_fatal_incident_cases.md)
and follows the same rules.

## Usage

``` r
daly_count_fatal_cases(
  data,
  syndrome_col,
  syndrome_name = NULL,
  admission_col,
  outcome_col,
  death_value = "Death",
  facility_col = NULL,
  facility_name = NULL
)
```

## Arguments

- data:

  Data frame with one or more rows per admission.

- syndrome_col:

  Character. Column holding the syndrome of each admission (e.g.
  `"chosen_syndrome"`).

- syndrome_name:

  Character vector or `NULL`. Syndrome(s) to count (matched ignoring
  case and spacing). `NULL` counts every syndrome present.

- admission_col:

  Character. Admission identifier column (e.g. `"readmission_id"`).
  Cases are distinct admissions, not rows or patients.

- outcome_col:

  Character. Final outcome column.

- death_value:

  Character. Value of `outcome_col` marking a death. Default `"Death"`.

- facility_col:

  Character or `NULL`. Hospital column. When given, counts are returned
  per hospital; `NULL` pools all records.

- facility_name:

  Character or `NULL`. Restrict to one hospital.

## Value

Data frame with `facility_col` (when given), `syndrome_col` and `D_h_L`
(distinct fatal admissions, the deaths \\D\_{h,L}\\). Hospital x
syndrome combinations with no death are not listed.

## Details

Each admission is counted once per syndrome, however many isolates,
pathogens or antibiotic rows it has. Admissions with a missing or blank
syndrome are not counted under any syndrome; a message reports how many
fatal admissions that excludes. A warning is raised if an admission
carries more than one syndrome, because it is then counted under each.

## See also

[`daly_count_non_fatal_incident_cases`](https://saketlab.github.io/anumaan/reference/daly_count_non_fatal_incident_cases.md),
[`daly_calc_base_yll`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md)

## Examples

``` r
adm <- data.frame(
  readmission_id = c("A1", "A1", "A2", "A3", "A4", "A5"),
  hospital = c("H1", "H1", "H1", "H1", "H2", "H2"),
  syndrome = c("BSI", "BSI", "BSI", "UTI", "BSI", ""),
  outcome = c("Death", "Death", "Discharged", "Death", "Death", "Death")
)
daly_count_fatal_cases(adm, "syndrome", NULL, "readmission_id", "outcome",
  facility_col = "hospital"
)
#> 1 fatal admission(s) have no syndrome and are not counted under any syndrome.
#> Fatal cases: 3 fatal admission(s) across 2 syndrome(s) and 2 hospital(s).
#>   hospital syndrome D_h_L
#> 1       H1      BSI     1
#> 2       H1      UTI     1
#> 3       H2      BSI     1
```
