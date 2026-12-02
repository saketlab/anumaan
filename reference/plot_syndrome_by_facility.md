# Plot Infectious-Syndrome Distribution Across Facilities (Stacked)

Produces a 100% stacked bar chart with one bar per centre (plus an
optional pooled `"Overall"` bar) showing the share of patients in each
infectious-syndrome group. The `n=` under each centre name gives the
number of unique patients in that centre.

## Usage

``` r
plot_syndrome_by_facility(
  data,
  patient_col = "PatientInformation_id",
  syndrome_col = "syndrome_name",
  center_col = "center_name",
  syndrome_groups = c(`Bloodstream infection` = "^bloodstream",
    `Lower respiratory infection` = "^lower respiratory", `Urinary tract infection` =
    "^urinary tract", `Peritoneal / intra-abdominal` = "^peritoneal",
    `Skin and subcutaneous` = "skin", Diarrhoea = "^diarrh", `CNS infection` =
    "^meningitis|central nervous"),
  other_label = "Other / unspecified",
  unassigned_pattern = "^unassigned$",
  unassigned_label = "Unassigned",
  show_overall = TRUE,
  label_min_pct = 5,
  colours = NULL,
  base_size = 14,
  title = NULL
)
```

## Arguments

- data:

  Data frame. Long-format AMR dataset.

- patient_col:

  Character. Patient ID column. Default `"PatientInformation_id"`.

- syndrome_col:

  Character. Syndrome column. Default `"syndrome_name"`.

- center_col:

  Character. Centre column. Default `"center_name"`.

- syndrome_groups:

  Named character vector of regular expressions (see Details), or `NULL`
  for raw values. Default groups: BSI, LRI, UTI,
  peritoneal/intra-abdominal, skin, diarrhoea and CNS.

- other_label:

  Character. Label for syndromes matching no group. Default
  `"Other / unspecified"`.

- unassigned_pattern:

  Character. Regular expression for unassigned values. Default
  `"^unassigned$"`.

- unassigned_label:

  Character. Label for unassigned patients. Default `"Unassigned"`.

- show_overall:

  Logical. Add a pooled `"Overall"` bar. Default `TRUE`.

- label_min_pct:

  Numeric. Segments below this percentage get no in-bar label. Default
  `5`.

- colours:

  Named character vector of fill colours keyed by group label. Default:
  a colour-blind-friendly palette with grey for other / unassigned.

- base_size:

  Numeric. Base font size. Default `14`.

- title:

  Character. Custom title. Auto-generated if `NULL`.

## Value

A `ggplot` object.

## Details

**Grouping:** raw syndrome values are mapped to groups with
`syndrome_groups`, a named character vector of case-insensitive regular
expressions (names are the group labels, matched in order). Values
matching no pattern go to `other_label`; values matching
`unassigned_pattern` (or blank / `NA`) go to `unassigned_label`. Set
`syndrome_groups = NULL` to plot the raw syndrome values.

**Counting:** unique patients per centre and group. A patient with
admissions in several syndrome groups is counted once in each; a patient
is `unassigned_label` only when none of their records has an assigned
syndrome. Segment shares are computed over these counts, so each bar
sums to 100%.
