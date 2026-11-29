# Combine YLL and YLD into DALYs

Adds years of life lost and years lived with disability, for burden
associated with and attributable to resistance, per group (e.g. hospital
x syndrome x pathogen):

## Usage

``` r
daly_calc_daly(
  yld,
  yll,
  by,
  yld_draws = NULL,
  yll_draws = NULL,
  conf_level = 0.95
)
```

## Arguments

- yld:

  Data frame with the `by` columns, `YLD_associated` and
  `YLD_attributable`, one row per group (e.g. the `total` tables of
  [`daly_calc_yld_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yld_associated.md)
  and
  [`daly_calc_yld_attributable()`](https://saketlab.github.io/anumaan/reference/daly_calc_yld_attributable.md)
  merged).

- yll:

  Data frame with the `by` columns, `YLL_associated` and
  `YLL_attributable`, one row per group.

- by:

  Character vector. Columns identifying a group in both tables.

- yld_draws, yll_draws:

  `NULL` or a list with matrices `associated` and `attributable`: one
  row per row of `yld` (`yll`) in the same order and one column per
  draw.

- conf_level:

  Numeric. Confidence level. Default 0.95.

## Value

Data frame, one row per group: the YLD and YLL of both kinds,
`DALY_associated` and `DALY_attributable` (with `_lower`/`_upper` when
draws are given), `YLL_share_associated` and `YLL_share_attributable`
(YLL / DALY), `has_yld`, `has_yll`, `n_draws` and `uncertainty_sources`.

## Details

\$\$DALY^{assoc} = YLL^{assoc} + YLD^{assoc}, \qquad DALY^{attrib} =
YLL^{attrib} + YLD^{attrib}\$\$

## Groups present on one side only

A group in `yll` but not in `yld` (or the reverse) has no cases of that
kind – e.g. a pathogen with deaths but no discharged cases in a hospital
– so the missing component counts as 0 (`has_yld` / `has_yll` report
it). A group present on a side with a missing value (e.g. no profiles
for that hospital) gets a missing DALY.

## Intervals

With `yld_draws` and `yll_draws` (the `draws` element of
`daly_calc_yld_*(..., return_draws = TRUE)` and
`daly_calc_yll_*(..., return_draws = TRUE)`), the DALY of draw b is YLD
draw b + YLL draw b and percentile intervals are taken over draws. The
YLD and YLL draws of the same index share the profile posterior draw b
when both used the same profile draws; their LOS and mortality bootstrap
draws are independent. A side without draws is held at its point value
(reported in `uncertainty_sources`).

## See also

[`daly_calc_yld_associated`](https://saketlab.github.io/anumaan/reference/daly_calc_yld_associated.md),
[`daly_calc_yll_associated`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_associated.md)

## Examples

``` r
yld <- data.frame(h = c("H1", "H2"), YLD_associated = c(0.5, 0.2), YLD_attributable = c(0.1, 0.05))
yll <- data.frame(h = c("H1", "H3"), YLL_associated = c(40, 10), YLL_attributable = c(15, 3))
daly_calc_daly(yld, yll, by = "h")
#> DALY computed: 3 group(s); total DALY associated = 50.70, attributable = 18.15 (YLL share 98.6%).
#>    h has_yld has_yll YLD_associated YLL_associated DALY_associated
#> 1 H1    TRUE    TRUE            0.5             40            40.5
#> 2 H3   FALSE    TRUE            0.0             10            10.0
#> 3 H2    TRUE   FALSE            0.2              0             0.2
#>   YLL_share_associated YLD_attributable YLL_attributable DALY_attributable
#> 1            0.9876543             0.10               15             15.10
#> 2            1.0000000             0.00                3              3.00
#> 3            0.0000000             0.05                0              0.05
#>   YLL_share_attributable n_draws uncertainty_sources
#> 1              0.9933775       0                <NA>
#> 2              1.0000000       0                <NA>
#> 3              0.0000000       0                <NA>
```
