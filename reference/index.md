# Package index

## Pipeline

Main preprocessing pipeline and configuration

- [`run_preprocess()`](https://saketlab.github.io/anumaan/reference/run_preprocess.md)
  : AMR Data Preprocessing Pipeline
- [`amr_config()`](https://saketlab.github.io/anumaan/reference/amr_config.md)
  : Create AMR Preprocessing Configuration
- [`validate_config()`](https://saketlab.github.io/anumaan/reference/validate_config.md)
  : Validate AMR Configuration
- [`print(`*`<amr_config>`*`)`](https://saketlab.github.io/anumaan/reference/print.amr_config.md)
  : Print AMR Configuration
- [`print(`*`<amr_result>`*`)`](https://saketlab.github.io/anumaan/reference/print.amr_result.md)
  : Print Method for AMR Preprocessing Results
- [`summary(`*`<amr_result>`*`)`](https://saketlab.github.io/anumaan/reference/summary.amr_result.md)
  : Summary Method for AMR Preprocessing Results
- [`print(`*`<amr_preprocessing_report>`*`)`](https://saketlab.github.io/anumaan/reference/print.amr_preprocessing_report.md)
  : Print Preprocessing Report
- [`detect_preprocessing_capabilities()`](https://saketlab.github.io/anumaan/reference/detect_preprocessing_capabilities.md)
  : Detect Preprocessing Capabilities
- [`prep_report_capabilities()`](https://saketlab.github.io/anumaan/reference/prep_report_capabilities.md)
  : Report Preprocessing Capabilities

## Standardization

Standardize column names, organisms, antibiotics, specimens, and values

- [`prep_standardize_column_names()`](https://saketlab.github.io/anumaan/reference/prep_standardize_column_names.md)
  : Standardize Column Names to Package Convention
- [`prep_standardize_organisms()`](https://saketlab.github.io/anumaan/reference/prep_standardize_organisms.md)
  : Normalize Organism Names
- [`prep_standardize_antibiotics()`](https://saketlab.github.io/anumaan/reference/prep_standardize_antibiotics.md)
  : Normalize Antibiotic Names
- [`prep_standardize_specimens()`](https://saketlab.github.io/anumaan/reference/prep_standardize_specimens.md)
  : Normalize Specimen/Sample Type
- [`prep_standardize_sex()`](https://saketlab.github.io/anumaan/reference/prep_standardize_sex.md)
  : Standardize Sex Values
- [`prep_standardize_outcome()`](https://saketlab.github.io/anumaan/reference/prep_standardize_outcome.md)
  : Standardize Outcome Values (deprecated)
- [`prep_clean_ast_values()`](https://saketlab.github.io/anumaan/reference/prep_clean_ast_values.md)
  : Clean Antibiotic Susceptibility Values
- [`prep_recode_intermediate_ast()`](https://saketlab.github.io/anumaan/reference/prep_recode_intermediate_ast.md)
  : Recode Intermediate (I) Susceptibility Values
- [`prep_parse_date_column()`](https://saketlab.github.io/anumaan/reference/prep_parse_date_column.md)
  : Detect and decode encrypted or non-standard date columns
- [`prep_coerce_dates()`](https://saketlab.github.io/anumaan/reference/prep_coerce_dates.md)
  : Detect and convert all date-like columns in a table
- [`prep_standardize_final_outcome()`](https://saketlab.github.io/anumaan/reference/prep_standardize_final_outcome.md)
  : Standardize Final Outcome Column
- [`prep_standardize_infection_type()`](https://saketlab.github.io/anumaan/reference/prep_standardize_infection_type.md)
  : Standardize Infection Type Column
- [`prep_harmonize_ast()`](https://saketlab.github.io/anumaan/reference/prep_harmonize_ast.md)
  : Harmonize AST Values
- [`prep_flag_invalid_ast()`](https://saketlab.github.io/anumaan/reference/prep_flag_invalid_ast.md)
  : Flag Invalid AST Values
- [`prep_decode_antibiotic_code()`](https://saketlab.github.io/anumaan/reference/prep_decode_antibiotic_code.md)
  : Decode Antibiotic Short Codes to Full Names

## Classification

MDR/XDR classification, organism grouping, AWaRe, and mortality

- [`prep_classify_mdr_xdr()`](https://saketlab.github.io/anumaan/reference/prep_classify_mdr_xdr.md)
  : Classify MDR and XDR
- [`prep_assign_organism_group()`](https://saketlab.github.io/anumaan/reference/prep_assign_organism_group.md)
  : Assign Organism Group
- [`prep_classify_antibiotic_class()`](https://saketlab.github.io/anumaan/reference/prep_classify_antibiotic_class.md)
  : Classify Antibiotic to WHO Class
- [`prep_classify_aware()`](https://saketlab.github.io/anumaan/reference/prep_classify_aware.md)
  : Classify AWaRe Category
- [`prep_classify_mortality()`](https://saketlab.github.io/anumaan/reference/prep_classify_mortality.md)
  : Classify Infection-Related Mortality
- [`prep_derive_hai_cai()`](https://saketlab.github.io/anumaan/reference/prep_derive_hai_cai.md)
  : Derive HAI/CAI Infection Type
- [`prep_extract_genus()`](https://saketlab.github.io/anumaan/reference/prep_extract_genus.md)
  : Extract Genus from Organism Name
- [`prep_extract_species()`](https://saketlab.github.io/anumaan/reference/prep_extract_species.md)
  : Extract Species from Organism Name
- [`prep_classify_readmission()`](https://saketlab.github.io/anumaan/reference/prep_classify_readmission.md)
  : Classify Readmission Type
- [`prep_flag_organism_unmatched()`](https://saketlab.github.io/anumaan/reference/prep_flag_organism_unmatched.md)
  : Flag Organisms Unmatched in Reference

## Enrichment

Derive missing variables from existing data

- [`prep_fill_age()`](https://saketlab.github.io/anumaan/reference/prep_fill_age.md)
  : Fill Missing Age Values
- [`prep_assign_age_bins()`](https://saketlab.github.io/anumaan/reference/prep_assign_age_bins.md)
  : Assign Age Bins
- [`prep_assign_facility_type()`](https://saketlab.github.io/anumaan/reference/prep_assign_facility_type.md)
  : Assign a facility type / sector column from a user-supplied mapping
- [`prep_infer_department()`](https://saketlab.github.io/anumaan/reference/prep_infer_department.md)
  : Infer Hospital Department
- [`prep_clean_optional_columns()`](https://saketlab.github.io/anumaan/reference/prep_clean_optional_columns.md)
  : Clean Optional Columns
- [`prep_derive_los_from_dates()`](https://saketlab.github.io/anumaan/reference/prep_derive_los_from_dates.md)
  : Derive Length of Stay from Date Columns
- [`prep_derive_icu_flag()`](https://saketlab.github.io/anumaan/reference/prep_derive_icu_flag.md)
  : Derive ICU Flag
- [`prep_derive_dob_from_components()`](https://saketlab.github.io/anumaan/reference/prep_derive_dob_from_components.md)
  : Derive Date of Birth from Age Components
- [`prep_flag_hai_inferred()`](https://saketlab.github.io/anumaan/reference/prep_flag_hai_inferred.md)
  : Flag HAI Inferred vs Observed
- [`prep_reconcile_hai_observed_inferred()`](https://saketlab.github.io/anumaan/reference/prep_reconcile_hai_observed_inferred.md)
  : Reconcile Observed and Inferred HAI/CAI Classification

## Deduplication and collapsing

Event IDs, deduplication, contaminant flagging, and data reshaping

- [`prep_create_event_ids()`](https://saketlab.github.io/anumaan/reference/prep_create_event_ids.md)
  : Create Event IDs from Patient-Level Data
- [`prep_deduplicate_events()`](https://saketlab.github.io/anumaan/reference/prep_deduplicate_events.md)
  : Deduplicate Events
- [`prep_flag_contaminants()`](https://saketlab.github.io/anumaan/reference/prep_flag_contaminants.md)
  : Flag Contaminant Organisms
- [`prep_get_contaminant_list()`](https://saketlab.github.io/anumaan/reference/prep_get_contaminant_list.md)
  : Get Contaminant List from Reference File
- [`prep_is_contaminant()`](https://saketlab.github.io/anumaan/reference/prep_is_contaminant.md)
  : Check if Organism is a Contaminant
- [`prep_flag_polymicrobial()`](https://saketlab.github.io/anumaan/reference/prep_flag_polymicrobial.md)
  [`flag_polymicrobial()`](https://saketlab.github.io/anumaan/reference/prep_flag_polymicrobial.md)
  : Flag Polymicrobial Infections
- [`prep_compute_poly_weights()`](https://saketlab.github.io/anumaan/reference/prep_compute_poly_weights.md)
  [`compute_polymicrobial_weight()`](https://saketlab.github.io/anumaan/reference/prep_compute_poly_weights.md)
  : Compute Polymicrobial Weights
- [`prep_collapse_class_level()`](https://saketlab.github.io/anumaan/reference/prep_collapse_class_level.md)
  : Collapse to Class Level
- [`prep_pivot_ast_wide_to_long()`](https://saketlab.github.io/anumaan/reference/prep_pivot_ast_wide_to_long.md)
  : Convert Wide Format to Long Format
- [`prep_create_wide_ast_matrix()`](https://saketlab.github.io/anumaan/reference/prep_create_wide_ast_matrix.md)
  : Create Wide Format AST Matrix
- [`prep_create_resistance_profile()`](https://saketlab.github.io/anumaan/reference/prep_create_resistance_profile.md)
  : Create Resistance Profile
- [`prep_filter_analysis_ready()`](https://saketlab.github.io/anumaan/reference/prep_filter_analysis_ready.md)
  : Filter Analysis-Ready Records
- [`prep_deduplicate_ast()`](https://saketlab.github.io/anumaan/reference/prep_deduplicate_ast.md)
  : Handle Duplicate AST Results
- [`prep_split_poly_episode()`](https://saketlab.github.io/anumaan/reference/prep_split_poly_episode.md)
  : Split Polymicrobial Episodes by Strategy
- [`prep_flag_readmission()`](https://saketlab.github.io/anumaan/reference/prep_flag_readmission.md)
  : Flag and Classify Readmissions
- [`prep_filter_fungal()`](https://saketlab.github.io/anumaan/reference/prep_filter_fungal.md)
  : Filter Fungal Organisms
- [`prep_filter_minimally_usable()`](https://saketlab.github.io/anumaan/reference/prep_filter_minimally_usable.md)
  : Filter Minimally Usable Records

## Multi-centre stewardship import

Joining and validating multi-centre stewardship datasets

- [`prep_check_columns()`](https://saketlab.github.io/anumaan/reference/prep_check_columns.md)
  : Check required columns exist and report types
- [`prep_check_keys()`](https://saketlab.github.io/anumaan/reference/prep_check_keys.md)
  : Check join key quality
- [`prep_validate_table()`](https://saketlab.github.io/anumaan/reference/prep_validate_table.md)
  : Run all pre-join sanity checks for one table
- [`prep_detect_schema_drift()`](https://saketlab.github.io/anumaan/reference/prep_detect_schema_drift.md)
  : Detect Schema Drift Across Centres
- [`prep_apply_column_map()`](https://saketlab.github.io/anumaan/reference/prep_apply_column_map.md)
  : Apply Column Map to Rename Columns
- [`prep_assert_standard_names()`](https://saketlab.github.io/anumaan/reference/prep_assert_standard_names.md)
  : Assert Standard Names Are Present
- [`prep_build_column_map()`](https://saketlab.github.io/anumaan/reference/prep_build_column_map.md)
  : Build and Validate a Column Map Against a Dataset

## Diagnosis and syndrome mapping

Map free-text diagnoses to ICD-10 codes and clinical syndromes

- [`prep_map_diagnosis_to_icd()`](https://saketlab.github.io/anumaan/reference/prep_map_diagnosis_to_icd.md)
  : Map Diagnosis Text to ICD Candidates
- [`prep_map_icd_to_syndrome()`](https://saketlab.github.io/anumaan/reference/prep_map_icd_to_syndrome.md)
  : Map ICD Codes to Infectious Syndromes
- [`prep_diagnosis_text()`](https://saketlab.github.io/anumaan/reference/prep_diagnosis_text.md)
  : Prepare Diagnosis Text
- [`prep_assign_patient_syndrome()`](https://saketlab.github.io/anumaan/reference/prep_assign_patient_syndrome.md)
  : Assign One Syndrome Per Patient or Event
- [`infer_patient_syndrome_wide()`](https://saketlab.github.io/anumaan/reference/infer_patient_syndrome_wide.md)
  : Assign Syndrome from Wide-Format Syndrome Flags

## Outcome cohorts and attrition

Build outcome cohorts and track patient counts through pipeline stages

- [`prep_attrition_flow()`](https://saketlab.github.io/anumaan/reference/prep_attrition_flow.md)
  : Track Attrition Through the Pipeline
- [`prep_build_fatal_cohort()`](https://saketlab.github.io/anumaan/reference/prep_build_fatal_cohort.md)
  : Build Fatal Cohort
- [`prep_build_nonfatal_cohort()`](https://saketlab.github.io/anumaan/reference/prep_build_nonfatal_cohort.md)
  : Build Non-Fatal Cohort

## Resistance profiles (core)

Marginal resistance, co-resistance matrices, and low-level profile
computation, shared across pipelines

- [`compute_marginal_resistance()`](https://saketlab.github.io/anumaan/reference/compute_marginal_resistance.md)
  : Compute Marginal Resistance per Pathogen and Antibiotic Class
- [`compute_pairwise_coresistance()`](https://saketlab.github.io/anumaan/reference/compute_pairwise_coresistance.md)
  : Compute Pairwise Co-resistance Matrices per Pathogen
- [`compute_resistance_profiles()`](https://saketlab.github.io/anumaan/reference/compute_resistance_profiles.md)
  : Compute Resistance Profile Probabilities per Pathogen
- [`select_resistance_class()`](https://saketlab.github.io/anumaan/reference/select_resistance_class.md)
  : Select Resistance Class for Burden Attribution
- [`enumerate_binary_profiles()`](https://saketlab.github.io/anumaan/reference/enumerate_binary_profiles.md)
  : Enumerate All Binary Resistance Profiles for a Set of Antibiotic
  Classes
- [`build_constraint_matrix()`](https://saketlab.github.io/anumaan/reference/build_constraint_matrix.md)
  : Build QP Constraint Matrix and Target Vector

## Pathway 1: Convex Profile Estimation

End-to-end pipeline for estimating resistance-profile probability
distributions from facility-level or aggregate surveillance data via
convex optimisation (GBD equation 7.5.1.3). Supports geography, year,
and outcome stratification; optional override with externally modelled
marginals (e.g. GBD ST-GPR). Use as the top-level dispatcher for both
Pathway 1 and Pathway 2.

- [`estimate_resistance_profiles()`](https://saketlab.github.io/anumaan/reference/estimate_resistance_profiles.md)
  : Estimate Resistance Profiles: Pathway 1 (Convex) or Pathway 2
  (Bayesian)
- [`validate_profile_inputs()`](https://saketlab.github.io/anumaan/reference/validate_profile_inputs.md)
  : Validate Inputs for Resistance Profile Estimation (Pathway 1)
- [`preprocess_for_profiles()`](https://saketlab.github.io/anumaan/reference/preprocess_for_profiles.md)
  : Preprocess AST Data for Resistance Profile Estimation (Pathway 1)
- [`validate_aggregate_inputs()`](https://saketlab.github.io/anumaan/reference/validate_aggregate_inputs.md)
  : Validate Pre-computed Aggregate Marginal Inputs
- [`compute_marginals_from_data()`](https://saketlab.github.io/anumaan/reference/compute_marginals_from_data.md)
  : Compute Marginal Resistance Rates from Preprocessed Wide Data
- [`compute_pairwise_from_data()`](https://saketlab.github.io/anumaan/reference/compute_pairwise_from_data.md)
  : Compute Pairwise Co-resistance Using Pearson Back-calculation
- [`estimate_profiles_convex()`](https://saketlab.github.io/anumaan/reference/estimate_profiles_convex.md)
  : Estimate Resistance Profile Probabilities via Convex Optimisation
- [`check_profile_constraints()`](https://saketlab.github.io/anumaan/reference/check_profile_constraints.md)
  : Formally Check Resistance Profile Probability Constraints
- [`bootstrap_profiles_convex()`](https://saketlab.github.io/anumaan/reference/bootstrap_profiles_convex.md)
  : Bootstrap Uncertainty Intervals for Resistance Profile Probabilities

## Joint Bernoulli resistance-profile pipeline

Generic pipeline for estimating resistance-profile probability
distributions from facility event-level AST data: a saturated log-linear
joint Bernoulli model over the full 2^D state space, with exact
marginalization of untested classes (no simulation or approximation).
ONE joint model is fit across every configured stratum at once – never a
silent separate fit per stratum – with shared (never stratum-indexed)
interaction coefficients and the stratifier (hospital, state, district,
country, or none) encoded as fixed effects in the covariate design via
profile_build_fixed_effect_design(), a config-level choice, never
hardcoded to “hospital”. Covers the whole lifecycle: cohort selection,
pre-fit assumption review, data-support screening, panel feasibility,
prior predictive checks, Stan design and fitting, run monitoring,
sampler/MCSE diagnostics, posterior predictive checks, held-out
validation, final estimation with credible intervals, sensitivity
analysis, simulation-based calibration, release reporting, and plotting.

- [`profile_select_cohort()`](https://saketlab.github.io/anumaan/reference/profile_select_cohort.md)
  : Select and Record the Modeling Cohort From Raw Event Data
- [`profile_check_assumptions()`](https://saketlab.github.io/anumaan/reference/profile_check_assumptions.md)
  : Structured Pre-Fit Assumption Register
- [`profile_audit_support()`](https://saketlab.github.io/anumaan/reference/profile_audit_support.md)
  : Tabulate Class-Level Testing Support, by Group
- [`profile_audit_profile_distribution()`](https://saketlab.github.io/anumaan/reference/profile_audit_profile_distribution.md)
  : Audit the Observed Frequency of Every Resistance Profile, Per Group
- [`profile_plan_precision()`](https://saketlab.github.io/anumaan/reference/profile_plan_precision.md)
  : Evaluate Precision Against a Set of Named Tiers
- [`profile_define_cohort()`](https://saketlab.github.io/anumaan/reference/profile_define_cohort.md)
  : Build an Eligible-Group Roster From Precision-Evaluated Support
- [`profile_precision_bound()`](https://saketlab.github.io/anumaan/reference/profile_precision_bound.md)
  : Minimum Complete-Event Count for a Simultaneous Profile-Precision
  Bound
- [`profile_check_panel_feasibility()`](https://saketlab.github.io/anumaan/reference/profile_check_panel_feasibility.md)
  : Pathogen x Candidate-Panel x Hospital Feasibility Table
- [`profile_audit_interaction_support()`](https://saketlab.github.io/anumaan/reference/profile_audit_interaction_support.md)
  : Audit Direct Co-Tested Support for Each Interaction Order of a
  Candidate Panel
- [`profile_prepare_model_data()`](https://saketlab.github.io/anumaan/reference/profile_prepare_model_data.md)
  : Build the Wide Model Dataset for a Chosen Panel
- [`profile_summarize_cohort_eligibility()`](https://saketlab.github.io/anumaan/reference/profile_summarize_cohort_eligibility.md)
  : Per-Group Cohort Eligibility Summary (One Report, Every Eligibility
  Fact)
- [`profile_enumerate_states()`](https://saketlab.github.io/anumaan/reference/profile_enumerate_states.md)
  : Enumerate the 2^D Joint Resistance States
- [`profile_interaction_design()`](https://saketlab.github.io/anumaan/reference/profile_interaction_design.md)
  : Interaction-Order Design Matrix Over the State Space
- [`profile_bernoulli_terms()`](https://saketlab.github.io/anumaan/reference/profile_bernoulli_terms.md)
  : Full Parameter Manifest for a D-Class Joint Bernoulli Model
- [`profile_compatible_states()`](https://saketlab.github.io/anumaan/reference/profile_compatible_states.md)
  : Which Joint States Are Compatible With a Partially-Observed Event
- [`profile_build_fixed_effect_design()`](https://saketlab.github.io/anumaan/reference/profile_build_fixed_effect_design.md)
  : Build a Covariate Design Matrix With a Config-Chosen Fixed-Effect
  Stratifier
- [`profile_build_design()`](https://saketlab.github.io/anumaan/reference/profile_build_design.md)
  : Build Stan-Ready Design for a D-Class Joint Bernoulli Resistance
  Model
- [`profile_prior_predictive()`](https://saketlab.github.io/anumaan/reference/profile_prior_predictive.md)
  : Prior Predictive Checks for a Joint Bernoulli Design
- [`profile_run_simulation_study()`](https://saketlab.github.io/anumaan/reference/profile_run_simulation_study.md)
  : SBC + Recovery/Robustness Simulation Harness
- [`profile_fit_joint_bernoulli()`](https://saketlab.github.io/anumaan/reference/profile_fit_joint_bernoulli.md)
  : Fit the Joint Bernoulli Resistance-Profile Model
- [`profile_monitor_run()`](https://saketlab.github.io/anumaan/reference/profile_monitor_run.md)
  : Run-State Monitor for a profile_fit_joint_bernoulli() Run
- [`profile_check_sampler()`](https://saketlab.github.io/anumaan/reference/profile_check_sampler.md)
  : Check Sampler Validity and Render Diagnostic Plots
- [`profile_ppc()`](https://saketlab.github.io/anumaan/reference/profile_ppc.md)
  : Posterior Predictive Checks for a Joint Bernoulli Fit
- [`profile_validate_masked()`](https://saketlab.github.io/anumaan/reference/profile_validate_masked.md)
  : Masked-Cell Validation (In-Sample, No Refit)
- [`profile_validate_heldout()`](https://saketlab.github.io/anumaan/reference/profile_validate_heldout.md)
  : Masked-Cell Validation (Genuine Holdout, Refits the Model)
- [`profile_validate_newpatient()`](https://saketlab.github.io/anumaan/reference/profile_validate_newpatient.md)
  : New-Patient Held-Out Validation (Within Represented Hospitals)
- [`profile_validate_temporal()`](https://saketlab.github.io/anumaan/reference/profile_validate_temporal.md)
  : Temporal Held-Out Validation
- [`profile_estimate()`](https://saketlab.github.io/anumaan/reference/profile_estimate.md)
  : Estimate Resistance Profiles From a Fitted Joint Bernoulli Model
- [`profile_sensitivity()`](https://saketlab.github.io/anumaan/reference/profile_sensitivity.md)
  : Sensitivity Contrast Across Alternative Model Fits
- [`profile_sensitivity_scenarios()`](https://saketlab.github.io/anumaan/reference/profile_sensitivity_scenarios.md)
  : Named Sensitivity-Scenario Catalog
- [`profile_release()`](https://saketlab.github.io/anumaan/reference/profile_release.md)
  : Final Per-Group Release Table
- [`profile_render_report()`](https://saketlab.github.io/anumaan/reference/profile_render_report.md)
  : Fixed-Order Evidence Report, With a Release Gate
- [`profile_aggregate_for_daly()`](https://saketlab.github.io/anumaan/reference/profile_aggregate_for_daly.md)
  : Aggregate Posterior Profile Estimates for DALY Use
- [`profile_aggregate_counts_with_allocation()`](https://saketlab.github.io/anumaan/reference/profile_aggregate_counts_with_allocation.md)
  : Aggregate Hospital-Profile Counts Under Discrete Missing-Data
  Allocation
- [`profile_plot_calibration_forest()`](https://saketlab.github.io/anumaan/reference/profile_plot_calibration_forest.md)
  : Observed-vs-Model Calibration Forest Plot
- [`profile_plot_profile_heatmap()`](https://saketlab.github.io/anumaan/reference/profile_plot_profile_heatmap.md)
  : Hospital x Profile-State Heatmap
- [`profile_plot_pairwise_heatmap()`](https://saketlab.github.io/anumaan/reference/profile_plot_pairwise_heatmap.md)
  : Pairwise Co-Resistance Heatmap, One Hospital

## Pathway 2: Bayesian Profile Estimation

Bayesian hierarchical multivariate probit model for estimating
resistance-profile distributions from facility-level AST data. Fits a
Stan model (via cmdstanr) with zero or an arbitrary, user-declared
number of named random-intercept blocks (see – e.g. hospital, patient,
admission, or any other grouping the analysis layer declares; the
package does not hardcode which blocks are scientifically appropriate
for a given dataset). Use for a fixed-effects-only model and supply when
profiles are to be grouped. Two residual structures are supported:
identity (default, no residual correlation) and correlated (full
LKJ-Cholesky residual covariance). CPU and OpenCL backends are both
supported as execution choices; backend selection changes
compilation/sampling only, not the underlying model. Run once per
pathogen; orchestrate across pathogens in the analysis repository.

- [`fit_bayesian_multivariate_probit()`](https://saketlab.github.io/anumaan/reference/fit_bayesian_multivariate_probit.md)
  : Fit Bayesian Hierarchical Multivariate Probit Model for Resistance
  Profiles
- [`validate_compute_backend()`](https://saketlab.github.io/anumaan/reference/validate_compute_backend.md)
  : Validate a selectable Stan compute backend configuration
- [`prepare_random_effects()`](https://saketlab.github.io/anumaan/reference/prepare_random_effects.md)
  : Build the generic random-effect representation for an arbitrary
  number of blocks
- [`re_contribution()`](https://saketlab.github.io/anumaan/reference/re_contribution.md)
  : Compute each event's total random-effect contribution from a
  flattened re_effect\[D, total_re_levels\] matrix (as emitted by the
  generic Stan models' generated re_effect, or reconstructed R-side from
  posterior draws of z_re/tau_re/L_corr_re). This is the SINGLE generic
  helper every downstream mu-reconstruction site should call instead of
  hand-summing hospital_effect/patient_effect/admission_effect.
- [`compute_event_profile_probabilities()`](https://saketlab.github.io/anumaan/reference/compute_event_profile_probabilities.md)
  : Compute Observed-Plus-Imputed Resistance Profile Probabilities
- [`assess_gibbs_profile_stability()`](https://saketlab.github.io/anumaan/reference/assess_gibbs_profile_stability.md)
  : Assess Numerical Stability of Correlated Profile Completion
- [`aggregate_profiles_for_daly()`](https://saketlab.github.io/anumaan/reference/aggregate_profiles_for_daly.md)
  : Aggregate Posterior Profile Draws into R_ALL / R_KNOWN_OUTCOME /
  R_NF Summaries
- [`summarize_fit_correlation_matrix()`](https://saketlab.github.io/anumaan/reference/summarize_fit_correlation_matrix.md)
  : Summarize a posterior D x D correlation matrix from stored fit draws
- [`plot_omega_correlation_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_omega_correlation_heatmap.md)
  : Posterior-median latent cross-class correlation heatmap (Omega)
- [`plot_omega_convergence_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_omega_convergence_heatmap.md)
  : Sampling-diagnostic (Rhat) heatmap for Omega
- [`plot_omega_summary_table()`](https://saketlab.github.io/anumaan/reference/plot_omega_summary_table.md)
  : Full per-pair Omega summary table (rho, 95% CrI, Rhat, ESS
  bulk/tail)
- [`plot_omega_degeneracy_diagnostic()`](https://saketlab.github.io/anumaan/reference/plot_omega_degeneracy_diagnostic.md)
  : Near-degeneracy diagnostic for the posterior Omega correlation
  matrix
- [`plot_probit_fixed_effect_diagnostics()`](https://saketlab.github.io/anumaan/reference/plot_probit_fixed_effect_diagnostics.md)
  : Fixed-effect coefficient diagnostics, split by contrast type and
  faceted by antimicrobial class
- [`plot_probit_beta_family_diagnostics()`](https://saketlab.github.io/anumaan/reference/plot_probit_beta_family_diagnostics.md)
  : Fixed-effect convergence broken out by source of variation
- [`plot_probit_worst_parameters()`](https://saketlab.github.io/anumaan/reference/plot_probit_worst_parameters.md)
  : Human-readable worst-converging structural parameters
- [`plot_probit_worst_offender_diagnostics()`](https://saketlab.github.io/anumaan/reference/plot_probit_worst_offender_diagnostics.md)
  : Trace and rank plots for the worst-converging structural parameters

## Pathway 2: Model Validation

Observed-versus-model calibration checks for a fitted Bayesian
multivariate probit model – a different question from profile estimation
above (“does the fitted model reproduce the resistance patterns actually
observed?” rather than “what is the observed-plus- imputed resistance
profile?”). Kept as a distinct status () from sampler diagnostics. Gibbs
profile-completion stability is a separate numerical status () assessed
with .

- [`validate_marginal_calibration()`](https://saketlab.github.io/anumaan/reference/validate_marginal_calibration.md)
  : Observed-versus-Model Marginal Resistance Validation
- [`validate_pairwise_calibration()`](https://saketlab.github.io/anumaan/reference/validate_pairwise_calibration.md)
  : Observed-versus-Model Pairwise Co-resistance Validation
- [`validate_complete_profile_calibration()`](https://saketlab.github.io/anumaan/reference/validate_complete_profile_calibration.md)
  : Observed-versus-Model Complete-Profile Validation
- [`compute_profile_validation_status()`](https://saketlab.github.io/anumaan/reference/compute_profile_validation_status.md)
  : Summarise Validation Checks into a Profile-Validation Status
- [`mask_and_validate_ast()`](https://saketlab.github.io/anumaan/reference/mask_and_validate_ast.md)
  : Masked-AST Holdout Validation

## Burden estimation (YLL/YLD/DALY)

GBD-methodology burden calculations

- [`daly_add_rr_mappings()`](https://saketlab.github.io/anumaan/reference/daly_add_rr_mappings.md)
  : Add RR Pathogen and Drug Class Mappings
- [`daly_assign_mortality_rr_to_profiles()`](https://saketlab.github.io/anumaan/reference/daly_assign_mortality_rr_to_profiles.md)
  : Assign the Relative Risk of Death to Resistance Profiles
- [`daly_assign_rr_to_profiles()`](https://saketlab.github.io/anumaan/reference/daly_assign_rr_to_profiles.md)
  : Assign Per-Class LOS RR to Resistance Profiles (Max Rule)
- [`daly_calc_base_yll()`](https://saketlab.github.io/anumaan/reference/daly_calc_base_yll.md)
  : Calculate the Baseline YLL by Syndrome and Hospital
- [`daly_calc_case_fatality()`](https://saketlab.github.io/anumaan/reference/daly_calc_case_fatality.md)
  : Calculate case fatality ratio by syndrome and pathogen (CFR\_{Lk})
- [`daly_calc_cr_l()`](https://saketlab.github.io/anumaan/reference/daly_calc_cr_l.md)
  : Calculate the CFR adjustment factor (CR_L)
- [`daly_calc_daly()`](https://saketlab.github.io/anumaan/reference/daly_calc_daly.md)
  : Combine YLL and YLD into DALYs
- [`daly_calc_deaths_by_cause()`](https://saketlab.github.io/anumaan/reference/daly_calc_deaths_by_cause.md)
  : Calculate Deaths by Underlying Cause (D_J)
- [`daly_calc_deaths_by_syndrome()`](https://saketlab.github.io/anumaan/reference/daly_calc_deaths_by_syndrome.md)
  : Calculate Deaths by Infectious Syndrome (D_L)
- [`daly_calc_incidence_from_cfr()`](https://saketlab.github.io/anumaan/reference/daly_calc_incidence_from_cfr.md)
  : Calculate syndrome incidence from deaths, CFR, and CR_L
  (formula-based)
- [`daly_calc_infection_fraction()`](https://saketlab.github.io/anumaan/reference/daly_calc_infection_fraction.md)
  : Calculate Infection Fraction of Deaths by Cause (S_J)
- [`daly_calc_paf_los()`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_los.md)
  : Compute PAF for length of stay per resistance profile
- [`daly_calc_paf_mortality()`](https://saketlab.github.io/anumaan/reference/daly_calc_paf_mortality.md)
  : Compute the Mortality Population Attributable Fraction per
  Resistance Profile
- [`daly_calc_pathogen_fraction_fatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_pathogen_fraction_fatal.md)
  : Calculate fatal pathogen distribution (P\_{Lk})
- [`daly_calc_pathogen_fraction_nonfatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_pathogen_fraction_nonfatal.md)
  : Calculate non-fatal pathogen distribution (P'\_{Lk})
- [`daly_calc_resistance_prevalence_fatal()`](https://saketlab.github.io/anumaan/reference/daly_calc_resistance_prevalence_fatal.md)
  : Calculate the Fraction of Deaths Associated with Resistance
- [`daly_calc_syndrome_fraction()`](https://saketlab.github.io/anumaan/reference/daly_calc_syndrome_fraction.md)
  : Calculate Infectious Syndrome Fraction (M_LJ)
- [`daly_calc_yld_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yld_associated.md)
  : Compute YLD Associated with Resistance (Direct, Profile-Specific)
- [`daly_calc_yld_attributable()`](https://saketlab.github.io/anumaan/reference/daly_calc_yld_attributable.md)
  : Compute YLD Attributable to Resistance (Direct, Profile-Specific)
- [`daly_calc_yll_associated()`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_associated.md)
  : Compute YLL Associated with Resistance
- [`daly_calc_yll_attributable()`](https://saketlab.github.io/anumaan/reference/daly_calc_yll_attributable.md)
  : Compute YLL Attributable to Resistance
- [`daly_compute_patient_los()`](https://saketlab.github.io/anumaan/reference/daly_compute_patient_los.md)
  : Compute Patient-Level Length of Stay
- [`daly_count_fatal_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_fatal_cases.md)
  : Count Fatal Cases by Syndrome and Hospital
- [`daly_count_non_fatal_incident_cases()`](https://saketlab.github.io/anumaan/reference/daly_count_non_fatal_incident_cases.md)
  : Count Non-Fatal Incident Cases by Syndrome and Hospital
- [`daly_derive_hai_cai_for_mortality()`](https://saketlab.github.io/anumaan/reference/daly_derive_hai_cai_for_mortality.md)
  : Classify HAI/CAI Infection Type for the Mortality Cohort
- [`daly_filter_profiles_to_rr_classes()`](https://saketlab.github.io/anumaan/reference/daly_filter_profiles_to_rr_classes.md)
  : Filter Resistance Profiles to Classes with RR Estimates
- [`daly_fit_los_distn_by_profile()`](https://saketlab.github.io/anumaan/reference/daly_fit_los_distn_by_profile.md)
  : Estimate Profile-Specific Median LOS (Section 5.3)
- [`daly_fit_los_rr()`](https://saketlab.github.io/anumaan/reference/daly_fit_los_rr.md)
  : Fit Relative Length of Stay with a Gamma GLM (Log Link)
- [`daly_fit_los_rr_distribution()`](https://saketlab.github.io/anumaan/reference/daly_fit_los_rr_distribution.md)
  : Estimate Per-Class LOS Relative Risk via Parametric Distribution
  Fitting
- [`daly_fit_mortality_rr()`](https://saketlab.github.io/anumaan/reference/daly_fit_mortality_rr.md)
  : Fit the Relative Risk of Death with a Logistic Regression
- [`daly_get_top_pathogens()`](https://saketlab.github.io/anumaan/reference/daly_get_top_pathogens.md)
  : Identify top N pathogens by occurrence
- [`daly_load_rr_reference()`](https://saketlab.github.io/anumaan/reference/daly_load_rr_reference.md)
  : Load RR (Relative Risk) Reference Data
- [`compute_hospital_daly()`](https://saketlab.github.io/anumaan/reference/compute_hospital_daly.md)
  : Compute Hospital-Level DALY Breakdown

## LOS modeling

Length-of-stay distribution fitting and comparison

- [`safe_fit()`](https://saketlab.github.io/anumaan/reference/safe_fit.md)
  : Safely Fit a Distribution
- [`fit_distributions()`](https://saketlab.github.io/anumaan/reference/fit_distributions.md)
  : Fit Multiple Distributions
- [`compare_distribution_aic()`](https://saketlab.github.io/anumaan/reference/compare_distribution_aic.md)
  : Compare Distribution Fits by AIC
- [`summarise_distribution()`](https://saketlab.github.io/anumaan/reference/summarise_distribution.md)
  : Summarise a Fitted Distribution
- [`plot_los_distributions()`](https://saketlab.github.io/anumaan/reference/plot_los_distributions.md)
  : Plot LOS Distribution with Fitted Overlays
- [`get_los_by_resistance()`](https://saketlab.github.io/anumaan/reference/get_los_by_resistance.md)
  : Extract LOS Vectors by Resistance Status

## Burden plots

Hospital-level and organism-level burden visualizations

- [`plot_burden_by_hospital()`](https://saketlab.github.io/anumaan/reference/plot_burden_by_hospital.md)
  : Plot YLL or YLD Associated vs Attributable per Hospital
- [`plot_burden_by_organism()`](https://saketlab.github.io/anumaan/reference/plot_burden_by_organism.md)
  : Plot YLL or YLD Associated vs Attributable by Organism
- [`plot_yll_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_yll_heatmap.md)
  : Heatmap of YLL per 1 000 Admissions by Resistance Class and Pathogen
  Group
- [`plot_yld_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_yld_heatmap.md)
  : Heatmap of YLD per 1 000 Admissions by Organism Group

## EDA plots

Exploratory plots for AMR surveillance data

- [`plot_top_organisms()`](https://saketlab.github.io/anumaan/reference/plot_top_organisms.md)
  : Plot Top Pathogens by Unique Patients
- [`plot_abx_susceptibility()`](https://saketlab.github.io/anumaan/reference/plot_abx_susceptibility.md)
  : Plot Antibiotic Susceptibility Pattern (Stacked R/S Bars)
- [`plot_abx_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_abx_heatmap.md)
  : Plot Antibiotic Resistance Heatmap
- [`plot_abx_complex_heatmap()`](https://saketlab.github.io/anumaan/reference/plot_abx_complex_heatmap.md)
  : Plot Antibiotic Resistance ComplexHeatmap
- [`plot_outcome_distribution()`](https://saketlab.github.io/anumaan/reference/plot_outcome_distribution.md)
  : Plot Distribution of Final Outcomes
- [`plot_outcome_by_organism()`](https://saketlab.github.io/anumaan/reference/plot_outcome_by_organism.md)
  : Plot Final Outcome Proportions for Resistant or Susceptible Patients
- [`plot_death_discharged()`](https://saketlab.github.io/anumaan/reference/plot_death_discharged.md)
  : Plot Death vs Discharged Counts for Top Pathogens
- [`plot_resistance_by_sample()`](https://saketlab.github.io/anumaan/reference/plot_resistance_by_sample.md)
  : Plot Distribution of Antibiotic Resistance Across Sample Types
- [`plot_outcome_by_agebin()`](https://saketlab.github.io/anumaan/reference/plot_outcome_by_agebin.md)
  : Plot Final Outcome Proportions by Age Bin
- [`plot_mono_poly_by_facility()`](https://saketlab.github.io/anumaan/reference/plot_mono_poly_by_facility.md)
  : Plot Mono vs Polymicrobial Infections by Facility
- [`plot_hai_cai_by_facility()`](https://saketlab.github.io/anumaan/reference/plot_hai_cai_by_facility.md)
  : Plot HAI vs CAI Infection Distribution by Facility
- [`plot_location_by_facility()`](https://saketlab.github.io/anumaan/reference/plot_location_by_facility.md)
  : Plot Patient Distribution by Location Type Across Facilities
- [`plot_infection_type_by_location()`](https://saketlab.github.io/anumaan/reference/plot_infection_type_by_location.md)
  : Plot Infection Type (HAI/CAI) by Location (ICU/Ward), Faceted by
  Hospital
- [`plot_los_ridge()`](https://saketlab.github.io/anumaan/reference/plot_los_ridge.md)
  : Ridge / Density Plot of Length of Stay (LOS)
- [`plot_age_ridge()`](https://saketlab.github.io/anumaan/reference/plot_age_ridge.md)
  : Ridge / Density Plot of Patient Age
- [`plot_los_by_agebin()`](https://saketlab.github.io/anumaan/reference/plot_los_by_agebin.md)
  : Boxplot of Length of Stay by Age Group
- [`plot_outcome_by_year()`](https://saketlab.github.io/anumaan/reference/plot_outcome_by_year.md)
  : Plot Distribution of Final Outcomes by Year
- [`plot_patients_by_hospital()`](https://saketlab.github.io/anumaan/reference/plot_patients_by_hospital.md)
  : Plot Unique Patient Count by Hospital
- [`plot_syndrome_distribution()`](https://saketlab.github.io/anumaan/reference/plot_syndrome_distribution.md)
  : Plot Syndrome Distribution
- [`plot_syndrome_by_facility()`](https://saketlab.github.io/anumaan/reference/plot_syndrome_by_facility.md)
  : Plot Infectious-Syndrome Distribution Across Facilities (Stacked)
- [`plot_resistance_by_agebin()`](https://saketlab.github.io/anumaan/reference/plot_resistance_by_agebin.md)
  : Resistance proportion by age group
- [`plot_resistance_by_organism()`](https://saketlab.github.io/anumaan/reference/plot_resistance_by_organism.md)
  : Resistance proportion for top N organisms

## Visualization

Generic AMR plotting utilities

- [`eda_theme()`](https://saketlab.github.io/anumaan/reference/eda_theme.md)
  : EDA ggplot2 Theme
- [`class_display_label()`](https://saketlab.github.io/anumaan/reference/class_display_label.md)
  : Human-readable antimicrobial class label
- [`class_short_label()`](https://saketlab.github.io/anumaan/reference/class_short_label.md)
  : Short antimicrobial class label (for dense facet strips)
- [`class_pair_label()`](https://saketlab.github.io/anumaan/reference/class_pair_label.md)
  : Human-readable class-pair label
- [`hospital_display_label()`](https://saketlab.github.io/anumaan/reference/hospital_display_label.md)
  : Human-readable hospital/site display label

## Validation and reporting

Data quality checks and reports

- [`validate_data_quality()`](https://saketlab.github.io/anumaan/reference/validate_data_quality.md)
  : Validate Data Quality
- [`validate_required_fields()`](https://saketlab.github.io/anumaan/reference/validate_required_fields.md)
  : Validate required fields exist and meet completeness threshold
- [`summarize_column_mapping()`](https://saketlab.github.io/anumaan/reference/summarize_column_mapping.md)
  : Summarize Column Mapping
- [`summarize_data_quality()`](https://saketlab.github.io/anumaan/reference/summarize_data_quality.md)
  : Summarize Data Quality
- [`summarize_raw_data()`](https://saketlab.github.io/anumaan/reference/summarize_raw_data.md)
  : Summarize Raw Data
- [`summarize_transformations()`](https://saketlab.github.io/anumaan/reference/summarize_transformations.md)
  : Summarize Data Transformations
- [`compute_processing_statistics()`](https://saketlab.github.io/anumaan/reference/compute_processing_statistics.md)
  : Compute Processing Statistics
- [`generate_preprocessing_report()`](https://saketlab.github.io/anumaan/reference/generate_preprocessing_report.md)
  : Generate Preprocessing Report
- [`export_report()`](https://saketlab.github.io/anumaan/reference/export_report.md)
  : Export Report to File
- [`prep_check_organism_ast_consistency()`](https://saketlab.github.io/anumaan/reference/prep_check_organism_ast_consistency.md)
  : Check Organism-AST Consistency
- [`prep_validate_analysis_ready()`](https://saketlab.github.io/anumaan/reference/prep_validate_analysis_ready.md)
  : Validate Analysis-Ready Dataset
- [`prep_validate_date_logic()`](https://saketlab.github.io/anumaan/reference/prep_validate_date_logic.md)
  : Validate Date Logic
- [`prep_missingness_report()`](https://saketlab.github.io/anumaan/reference/prep_missingness_report.md)
  : Missingness Report

## Utilities

Helper functions

- [`round_to_sum()`](https://saketlab.github.io/anumaan/reference/round_to_sum.md)
  : Largest-Remainder Rounding
- [`shorten_drug_class()`](https://saketlab.github.io/anumaan/reference/shorten_drug_class.md)
  : Shorten Antibiotic Class Names
- [`default_column_mappings`](https://saketlab.github.io/anumaan/reference/default_column_mappings.md)
  : Default column name mappings for fuzzy matching
- [`get_age_bins()`](https://saketlab.github.io/anumaan/reference/get_age_bins.md)
  : Get Age Bin Labels
- [`prep_inventory_columns()`](https://saketlab.github.io/anumaan/reference/prep_inventory_columns.md)
  : Inventory Columns
- [`prep_log_source()`](https://saketlab.github.io/anumaan/reference/prep_log_source.md)
  : Log Data Source Provenance
