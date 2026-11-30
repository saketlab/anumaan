# anumaan 0.1.0.9051

* `daly_compute_patient_los()` and `daly_fit_los_rr()` accept several values
  in `final_outcome_value`, e.g. `c("Discharged", "LAMA", "Referred")`, so
  length of stay can be computed for patients who left against medical advice
  or were referred as well as for discharged patients. A single value works
  as before.

# anumaan 0.1.0.9050

* New `daly_calc_daly()` adds YLL and YLD into DALYs associated with and
  attributable to resistance per group (e.g. hospital x syndrome x
  pathogen). A group with only YLL or only YLD counts the missing side as 0.
  With the YLD and YLL draws it adds them draw by draw and returns
  percentile intervals.
* `daly_calc_yld_associated()`, `daly_calc_yld_attributable()`,
  `daly_calc_yll_associated()` and `daly_calc_yll_attributable()` gain
  `return_draws`: with `TRUE` the result also holds `draws`, a matrix with
  one row per row of `total` and one column per paired draw.

# anumaan 0.1.0.9049

* `daly_fit_mortality_rr()` is rewritten to match `daly_fit_los_rr()`. It
  fits one logistic regression per pathogen x antibiotic class across all
  hospitals, with hospital as a fixed effect (`hospital_effect = "fixed"`;
  `"none"` and `"stratified"` are also available), on admissions that died
  (`death_value`) or were discharged alive (`survivor_value`); other outcomes
  are excluded and counted in `outcomes`. The unit is the admission
  (`admission_id_col`), clustered by `cluster_id_col`. Covariates are age,
  sex, HAI (from `infection_type_col`) and ICU, taken from the earliest
  culture of the pathogen; comorbidity and syndrome are no longer used. By
  g-computation over each hospital's resistant admissions it returns `p_R`,
  `p_S`, `RR_death = p_R / p_S` and the risk difference per hospital, with
  bootstrap (default) or delta-method intervals and optional draws, besides
  the shared `OR_death`. `firth = TRUE` (default) fits by Firth's penalised
  likelihood so hospitals with no deaths keep finite estimates. The return
  value is now a list (`rr`, `hospital`, `draws`, `skipped`, `outcomes`)
  instead of a data frame. `patient_id_col` is deprecated; `comorbidity_col`,
  `date_admission_col`, `final_outcome_date_col`, `hai_threshold_hours` and
  `phi_threshold` are deprecated and ignored.
* New `daly_assign_mortality_rr_to_profiles()` gives each resistance profile
  (R/S strings of a burden table) the relative risk of death of its dominant
  class, chosen with each hospital's own `RR_death` (max rule), with the
  all-hospital estimate for rows without a hospital estimate.
* `daly_calc_paf_mortality()` uses the relative risk of death
  (`rr_profile_col = "RR_death_profile"`) instead of the odds ratio and
  computes the Levin PAF within each hospital (`hospital_col`), returning
  `by_hospital`; `PAF_k_mort` is `NA` when there are several hospitals.
* `daly_calc_resistance_prevalence_fatal()` computes the fraction of deaths
  associated with resistance, sum(R' x RR) / ((1 - sum R') x 1 + sum(R' x RR))
  over the resistant profiles, within each hospital (`hospital_col`), using
  the relative risk of death (`rr_profile_col = "RR_death_profile"`) instead
  of the odds ratio. Resistant profiles are those whose `dominant_class` is
  not `"all_susceptible"` (or whose profile string contains an R). It
  returns `by_hospital` (`fraction_assoc`, `denominator_assoc`,
  `resistant_share_infections`) and each profile's share of deaths (`R_kd`);
  `E_OR_k` is replaced by `denominator_assoc`, and `R_k` is `NA` when there
  are several hospitals.
* New `daly_count_fatal_cases()` counts the deaths D_h,L: distinct fatal
  admissions per syndrome and hospital, with the same rules as
  `daly_count_non_fatal_incident_cases()` (both now share one counting
  helper).
* New `daly_calc_base_yll()` computes the baseline YLL per hospital and
  syndrome, base_YLL_h,L = sum over age bins of D_h,L x p_x x e_x, where p_x
  is the observed share of the deaths in age bin x (deaths without an age bin
  are spread over the bins) and e_x the life expectancy from the bundled
  India life table. With `by_sex = TRUE` the strata are age bin x sex with
  sex-specific life expectancy. Returns `total`, `by_age` and, with sex,
  `by_sex` and `by_age_sex`, which all sum to the same total.
* `daly_calc_pathogen_fraction_fatal()` now matches
  `daly_calc_pathogen_fraction_nonfatal()` (one shared implementation). It
  gains `polymicrobial_weight`; the new default `"full"` counts a death fully
  for every pathogen it has, with the denominator every death of the
  syndrome in the hospital (= D_h,L); `"split"` keeps the previous 1/m
  weighting. The per-hospital counts are named `N_F_hLK` / `N_F_hL`, and
  `polymicrobial_col` is only needed with `glass_ref`.
* `daly_calc_yll_associated()` and `daly_calc_yll_attributable()` are
  rewritten as direct, hospital-wise equations, replacing the previous
  patient-level versions: YLL = base_YLL_h,L x P_h,L,k x the fraction of
  deaths associated with resistance (associated) or the mortality PAF
  (attributable), both computed from the profile shares and the relative
  risk of death of each profile's dominant class. With `mort_draws` (the
  mortality bootstrap draws) and `profile_draws` they return percentile
  intervals from paired draws; `by_pathogen` sums over syndromes and
  `by_profile = TRUE` gives each resistant profile's contribution.

# anumaan 0.1.0.9048

* `daly_calc_yld_associated()` and `daly_calc_yld_attributable()` gain
  `by_profile`. With `TRUE` they return `list(total, by_profile)`, where
  `by_profile` has one row per hospital x pathogen x resistant profile
  (profile, dominant class, R', LOSR/LOSS, the profile's YLD) that sums to the
  pathogen total, with percentile intervals from the same paired LOS and
  profile draws.
* `daly_calc_pathogen_fraction_nonfatal()`'s per-hospital output
  (`facility_level`) names its counts `N_NF_hLK` (numerator) and `N_NF_hL`
  (the hospital's denominator); the pooled output keeps `N_NF_LK` / `N_NF_L`.
  The YLD functions' `incidence_col` default is now `"N_NF_hL"`.
* `daly_calc_pathogen_fraction_nonfatal()` gains `polymicrobial_weight`.
  The new default `"full"` counts a case fully for every pathogen it has, and
  the denominator is every discharged case of the syndrome (before pathogen,
  GLASS or blank-pathogen filtering), `N_NF_L` per hospital; fractions can
  sum to more than 1 and pathogen-specific burdens are not additive.
  `"split"` keeps the previous 1/m weighting. Blank pathogens are dropped,
  `polymicrobial_col` is only needed with `glass_ref`, matching ignores case,
  and a GLASS reference table with no `specimen_name` now keeps all its
  pathogens instead of removing every polymicrobial row.

* `daly_count_non_fatal_incident_cases()` returns the count as `I_h_L`
  (previously `N_NF_L`), matching the I_h,L of the YLD equations.
  `N_NF_L` is still the name of the non-fatal denominator returned by
  `daly_calc_pathogen_fraction_nonfatal()`, and the YLD functions'
  `incidence_col` default is unchanged; pass `incidence_col = "I_h_L"` after
  joining the direct count onto the P'_Lk table.

# anumaan 0.1.0.9047

* `daly_count_incident_cases()` is renamed `daly_count_non_fatal_incident_cases()`
  and now counts non-fatal incident cases (I_h,L): distinct discharged
  admissions (`admission_col`, `outcome_col`, `discharged_value`) per syndrome
  and hospital, returned as `N_NF_L`. Previously it counted distinct patients
  of any outcome. `syndrome_name = NULL` counts every syndrome; syndromes are
  matched and grouped ignoring case and spacing. Admissions without a
  syndrome are reported and not counted, and admissions with more than one
  syndrome raise a warning. The pathogen filter is removed, because it made
  the count pathogen-specific.

# anumaan 0.1.0.9046

* `daly_assign_rr_to_profiles()` reads the class of each profile letter from
  the profile table's `classes` column (e.g. the postfit
  `burden_profile_estimates_by_hospital.csv`), so `profile_class_order` is
  optional; a warning is raised when both are given and differ. Burden-table
  column names (`hospital`, `profile`, `mean`) are recognised, and class
  names are matched ignoring case and punctuation, so
  `Third_generation_cephalosporins` matches `Third-generation-cephalosporins`.

# anumaan 0.1.0.9045

* `daly_fit_los_rr()` has been rewritten. It now returns a list (`rr`,
  `hospital`, `draws`, `skipped`) instead of a data frame.
  - Hospitals enter as a fixed effect in one model per pathogen x class
    (`hospital_effect = "fixed"`, the new default), so the relative LOS is
    shared and every hospital keeps its own LOS level. `"none"` and
    `"stratified"` (one model per hospital, the previous behaviour) remain
    available. `RxHospital_p` tests whether the resistance effect differs
    between hospitals.
  - The unit is the admission (`admission_id_col`; `patient_id_col` is
    deprecated). Resistance is the worst phenotype of the pathogen's own
    results in the admission, and covariates come from its earliest culture
    of that pathogen. Polymicrobial admissions now enter every pathogen's
    models.
  - Returns adjusted `LOSR` and `LOSS` (model predictions averaged over each
    hospital's resistant admissions with R = 1 and R = 0) and their
    difference, per hospital and overall, instead of raw means only.
  - Confidence intervals for `RR_LOS`, `LOSR`, `LOSS` and the excess from a
    bootstrap that resamples clusters (`cluster_id_col`, e.g. patients)
    within hospitals (`ci_method = "bootstrap"`), or from the delta method
    with a cluster-robust covariance (`"delta"`). `return_draws = TRUE`
    returns the bootstrap replicates.
  - New arguments `classes` (a panel per pathogen), `reference_hospital`,
    `intermediate_as_resistant`, `hai_value`, `cai_value`, `icu_values`,
    `flag_min`. `hai_threshold_hours` is deprecated.
* `daly_assign_rr_to_profiles()` accepts profiles as R/S strings (e.g. the
  `profile_delta` / `R_mean` output of `profile_aggregate_for_daly()`) with
  `profile_class_order` giving the class of each letter, and accepts the
  `daly_fit_los_rr()` list directly. Each profile then takes the adjusted
  LOS of its dominant class at its own hospital. Ties in the max rule go to
  the first class in class order and are reported.
* `daly_calc_yld_associated()` and `daly_calc_yld_attributable()` match each
  hospital to its own profiles and LOS when profiles are hospital-specific,
  and return percentile intervals when given `los_draws` (bootstrap draws
  from `daly_fit_los_rr()`) and optionally `profile_draws` (profile
  posterior draws).
* `daly_fit_mortality_rr()` now builds class resistance from each pathogen's
  own results. Previously one pathogen's results could set another
  pathogen's resistance in the same patient, and patients with several
  pathogens entered only one pathogen's models.

# anumaan 0.1.0.9044

* `prep_standardize_antibiotics()` now keeps combination antibiotics intact.
  Names such as "piperacillin-tazobactam" and "trimethoprim-sulfamethoxazole"
  were reduced to one component and given that component's class
  ("Penicillins", "Sulfonamides"). They now match their WHO combination rows
  ("Beta-lactam/beta-lactamase-inhibitor_anti-pseudomonal",
  "Sulfonamide-trimethoprim-combinations"), and reserve combinations such as
  ceftazidime-avibactam keep their AWaRe category. Matching treats `-`, `+`,
  `/`, `&` and "and" as one separator, ignores word order and tolerates
  one-letter misspellings in long names.
* A combination with no reference row keeps its full name, is left
  unclassified and is reported in a warning instead of being reduced to one
  component.
* Added `inst/extdata/antibiotic_combination_supplement.csv` for combinations
  absent from `WHO_aware_class.csv` (cefoperazone-sulbactam,
  ticarcillin-clavulanic acid). It is appended to the default reference.

# anumaan 0.1.0.9042

* Added the joint Bernoulli resistance-profile pipeline (`profile_*`), a
  log-linear model over all 2^D resistance states that marginalises untested
  antibiotic classes exactly. It covers cohort selection and support audits
  (`profile_select_cohort()`, `profile_audit_support()`,
  `profile_plan_precision()`, `profile_define_cohort()`), model design and
  fitting (`profile_build_design()`, `profile_fit_joint_bernoulli()`),
  diagnostics (`profile_check_sampler()`, `profile_ppc()`,
  `profile_prior_predictive()`), validation (`profile_validate_masked()`,
  `profile_validate_heldout()`, `profile_validate_newpatient()`,
  `profile_validate_temporal()`), estimation (`profile_estimate()`),
  aggregation (`profile_aggregate_for_daly()`) and reporting
  (`profile_release()`, `profile_render_report()`).
* Added `profile_audit_profile_distribution()` for per-profile prevalence
  auditing and `profile_aggregate_counts_with_allocation()` for discrete
  count aggregation.
* Patient holdout validation now supports stratified sampling and scores
  complete joint profiles. Sampling is fixed for single numeric patient IDs,
  singleton strata stay in training, and stratum holdout is capped.
* Masked validation no longer leaves an event with no observed classes, and
  average precision no longer depends on the order of tied scores.
* Estimation and masked-cell prediction share one compatible-state softmax,
  which prevents underflow in conditional profile probabilities.
* Validation refits now receive the original model specification through
  `design_spec`; unknown `design_spec` fields are an error.
* The burden eligibility flags from `profile_aggregate_for_daly()` are renamed
  `computational_checks_passed_YLL` and `computational_checks_passed_YLD`, so
  they are not read as a release decision.
* `prep_deduplicate_ast()` is generalised, and the `profile_*` functions
  delegate their AST conflict policy to it.
* Length of stay now has a single definition. Distribution-based LOS uses
  medians, and `daly_fit_los_distn_by_profile()` fits LOS at profile level.
  `prepare_los_data()` is removed.
* Removed unused multivariate-probit utilities:
  `plot_probit_diagnostics()`, `plot_probit_posterior_predictive_checks()`,
  `compute_probit_ppc_statistics()`, `compute_posterior_predictive_status()`,
  `compute_prior_predictive_status()`,
  `compute_prior_predictive_fingerprint()` and the
  `simulate_probit_*_predictive()` functions.
* `compute_hospital_daly()` moved from the plotting file to the YLL file; its
  behaviour is unchanged.

# anumaan 0.1.0.9036

* Prepared for CRAN submission: every exported example now runs, internal
  helpers no longer produce Rd pages, and console tables printed during
  preprocessing are emitted with `message()` so `suppressMessages()` silences
  them.
* Pathway 1 now works with osqp >= 1.0. osqp 1.0 removed the `$solve()`
  method, so every osqp solve errored and `estimate_profiles_convex()`,
  `compute_resistance_profiles()` and `bootstrap_profiles_convex()` silently
  returned uniform profile probabilities flagged as non-converged. They now call
  `osqp::solve_osqp()`, which works across osqp versions.
* `compute_marginals_from_data()` and `compute_pairwise_from_data()` no longer
  drop antibiotic classes whose names contain hyphens, slashes or spaces (e.g.
  "Third-generation-cephalosporins"), which `preprocess_for_profiles()` had
  renamed when pivoting to wide format.
* Organism, drug and syndrome names are now compared case-insensitively through
  one lower-case key. As a result `org_group` and `rr_pathogen` are populated for
  `run_preprocess()` output (previously "Other" and `NA` for every row), and
  `panel_map`, `syndrome_name` and `pathogen_name` arguments match regardless of
  case; outputs keep the data's own labels. The derived keys `rr_pathogen` and
  the `pathogen` column of `daly_load_rr_reference()` are now lower case.
* Fixed `inst/extdata/adjustment_for_CFR.csv`: an unquoted comma in "Infections
  of bones, joints, and related organs" corrupted that row.
* Functions that take a `seed` argument now restore the caller's random number
  generator state on exit.
* `preprocess_for_profiles()` no longer errors at the deduplication step; it now
  deduplicates isolate x drug rows before collapsing to antibiotic class level.
* `daly_calc_yll_associated()` and `daly_load_rr_reference()` now read the
  bundled CSV reference tables (the `.xlsx` files they expected are no longer
  shipped).

# anumaan 0.1.0.9021

* Expanded the specimen classification reference with stewardship sample labels
  seen in 2021-era extracts, including brain abscess, instrument, lung aspirate,
  lymph node, hair, and superficial biopsy.
* Collapsed `sterile_classification` outputs from detailed reference labels to
  `Sterile`, `Non-Sterile`, and `Others/Ambiguous` for downstream analysis.
* Made EDA and burden plotting functions usable without `ggpubr`; when `ggpubr`
  is not installed, `eda_theme()` falls back to `ggplot2::theme_bw()`.
* Refreshed vignettes and installation guidance for the 0.1.0.9021 workflow.
