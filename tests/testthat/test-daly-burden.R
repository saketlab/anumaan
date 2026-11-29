# DALY burden components: deaths, fractions, CFR, incidence, PAF, YLL

vital_reg <- function() {
  data.frame(
    cause_of_death     = c("A41.9", "A41.9", "J18.9", "J18.9", "I21.9", "N39.0"),
    is_infection_death = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
    syndrome           = c("BSI", "BSI", "LRI", "LRI", NA, "UTI")
  )
}

facility <- function() {
  data.frame(
    patient_id = sprintf("P%02d", 1:10),
    syndrome = "BSI",
    specimen = "Blood",
    poly = FALSE,
    organism = rep(c("E. coli", "K. pneumoniae"), c(6, 4)),
    outcome = c(
      "Death", "Alive", "Alive", "Death", "Alive", "Alive",
      "Death", "Death", "Alive", "Alive"
    )
  )
}

test_that("population death components follow D_J, S_J, M_LJ and D_L definitions", {
  vr <- vital_reg()
  d_j <- suppressMessages(daly_calc_deaths_by_cause(vr))
  expect_equal(
    setNames(d_j$D_J, d_j$cause_of_death),
    c(A41.9 = 2L, I21.9 = 1L, J18.9 = 2L, N39.0 = 1L)
  )

  s_j <- suppressMessages(daly_calc_infection_fraction(vr))
  expect_equal(s_j$S_J[s_j$cause_of_death == "I21.9"], 0)
  expect_equal(s_j$S_J[s_j$cause_of_death == "A41.9"], 1)

  m_lj <- suppressMessages(daly_calc_syndrome_fraction(vr))
  expect_true(all(m_lj$M_LJ >= 0 & m_lj$M_LJ <= 1))

  d_l <- suppressMessages(daly_calc_deaths_by_syndrome(pop_data = vr))
  expect_equal(setNames(d_l$D_L, d_l$syndrome), c(BSI = 2, LRI = 2, UTI = 1))
  # infection deaths are conserved across syndromes
  expect_equal(sum(d_l$D_L), sum(vr$is_infection_death))
})

test_that("daly_calc_deaths_by_cause honours a pre-aggregated deaths column", {
  agg <- data.frame(cause_of_death = c("A41.9", "J18.9"), n = c(10, 4))
  d_j <- suppressMessages(daly_calc_deaths_by_cause(agg, deaths_col = "n"))
  expect_equal(setNames(d_j$D_J, d_j$cause_of_death), c(A41.9 = 10, J18.9 = 4))
})

test_that("facility counts, top pathogens, CFR and fatal pathogen fractions are correct", {
  fac <- facility()
  top <- suppressMessages(daly_get_top_pathogens(fac, "organism", n = 1))
  expect_equal(top$organism, "E. coli")

  n <- suppressMessages(daly_count_non_fatal_incident_cases(fac, "syndrome", "BSI", "patient_id",
    "outcome", discharged_value = "Alive"
  ))
  expect_equal(n$I_h_L, 6L) # 10 cases, 4 deaths

  cfr <- suppressMessages(daly_calc_case_fatality(fac, "syndrome", "BSI", "specimen", "Blood",
    "poly", "patient_id", "organism", "outcome",
    death_value = "Death"
  ))$cfr_table
  expect_equal(setNames(cfr$CFR_LK, cfr$organism), c(`E. coli` = 2 / 6, `K. pneumoniae` = 2 / 4))

  pf <- suppressMessages(daly_calc_pathogen_fraction_fatal(fac, "syndrome", "BSI",
    polymicrobial_col = "poly", patient_col = "patient_id", pathogen_col = "organism",
    outcome_col = "outcome"
  ))$P_Lk_fatal
  expect_equal(sum(pf$P_Lk_fatal), 1)
  expect_equal(pf$N_F_LK, c(2, 2))
})

test_that("daly_calc_cr_l implements the three adjustment types", {
  adj <- utils::read.csv(system.file("extdata", "adjustment_for_CFR.csv", package = "anumaan"),
    check.names = FALSE
  )
  expect_equal(nrow(adj), 12L) # guards against unquoted commas in the reference file

  fac <- data.frame(
    patient_id = c("P1", "P1", "P2", "P3", "P4"),
    visit = c("Outpatient", "Inpatient", "Outpatient", "Outpatient", "Inpatient")
  )
  crl <- function(syn) {
    fac$syndrome <- syn
    suppressWarnings(suppressMessages(daly_calc_cr_l(fac, "syndrome", syn, "patient_id", "visit",
      adjustment_ref = adj
    )))$CR_L
  }
  expect_equal(crl("Bloodstream infections"), 1)
  # patients with >= 1 inpatient visit / all patients = 2 / 4
  expect_equal(crl("Urinary tract infections and pyelonephritis – community acquired"), 0.5)
  # OP patients who also had IP / OP patients = 1 / 3
  expect_equal(crl("Sexually transmitted infections"), 1 / 3)
  expect_warning(daly_calc_cr_l(transform(fac, syndrome = "X"), "syndrome", "X", "patient_id",
    "visit",
    adjustment_ref = adj
  ), "not found")
})

test_that("daly_calc_incidence_from_cfr divides deaths by the pathogen-weighted CFR", {
  out <- suppressMessages(daly_calc_incidence_from_cfr(
    deaths_L = 10,
    cfr_lk_tbl = data.frame(pathogen = c("E", "K"), CFR_LK = c(0.2, 0.5)),
    P_Lk_prime_tbl = data.frame(pathogen = c("E", "K"), P_Lk_prime = c(0.6, 0.4))
  ))
  expect_equal(out$CFR_L, 0.6 * 0.2 + 0.4 * 0.5)
  expect_equal(out$I_L, 10 / 0.32)
})

test_that("PAF mortality and fatal resistance prevalence match the closed-form expressions", {
  pr <- list(K = data.frame(profile = c("S", "R"), probability = c(0.6, 0.4), RR_LOS_profile = c(1, 2)))
  paf <- suppressMessages(daly_calc_paf_mortality(pr, rr_profile_col = "RR_LOS_profile"))
  expect_equal(paf$K$PAF_k_mort, round(0.4 / 1.4, 6))
  expect_equal(paf$K$denominator_mort, 1.4)

  prev <- suppressMessages(daly_calc_resistance_prevalence_fatal(pr, rr_profile_col = "RR_LOS_profile"))
  expect_equal(prev$K$denominator_assoc, 1.4)
  expect_equal(prev$K$R_k, round(0.8 / 1.4, 6))

  bad <- list(K = data.frame(profile = "S", probability = 1, RR_LOS_profile = -1))
  expect_warning(out <- suppressMessages(daly_calc_paf_mortality(bad, rr_profile_col = "RR_LOS_profile")), "denominator")
  expect_length(out, 0L)
})

test_that("YLL associated / attributable apply the fraction and MortPAF per hospital", {
  prof <- list("K" = data.frame(
    hospital = c("H1", "H1", "H1", "H2", "H2"),
    profile = c("RR", "RS", "SS", "RR", "SS"),
    probability = c(0.5, 0.2, 0.3, 0.6, 0.4),
    dominant_class = c("C1", "C1", "all_susceptible", "C2", "all_susceptible"),
    RR_death_profile = c(1.5, 1.5, 1, 2, 1),
    mort_level = c("hospital", "hospital", NA, "hospital", NA)
  ))
  tbl <- data.frame(
    hospital = c("H1", "H1", "H2"), syndrome = c("BSI", "LRI", "BSI"), pathogen = "K",
    P_Lk_fatal = c(0.4, 0.5, 0.25), base_YLL_h_L = c(100, 60, 80)
  )
  a <- suppressMessages(daly_calc_yll_associated(prof, tbl, facility_col = "hospital", by_profile = TRUE))
  b <- suppressMessages(daly_calc_yll_attributable(prof, tbl, facility_col = "hospital"))
  # H1: sum R'RR = 0.7 x 1.5 = 1.05; denominator 0.3 + 1.05 = 1.35
  f1 <- 1.05 / 1.35; p1 <- 0.7 * 0.5 / 1.35
  f2 <- 1.2 / (0.4 + 1.2); p2 <- 0.6 / 1.6
  expect_equal(a$total$Fraction_assoc, c(f1, f1, f2))
  expect_equal(a$total$YLL_associated, c(100 * 0.4, 60 * 0.5, 80 * 0.25) * c(f1, f1, f2))
  expect_equal(b$total$MortPAF, c(p1, p1, p2))
  expect_equal(b$total$MortPAF[1], (0.7 * 0.5) / (1 + 0.7 * 0.5)) # Levin form
  expect_true(all(b$total$YLL_attributable <= a$total$YLL_associated))
  # summed over syndromes per hospital x pathogen
  bp <- a$by_pathogen
  expect_equal(bp$YLL_associated[bp$hospital == "H1"], (40 + 30) * f1)
  # profile rows sum to the row total
  pr <- a$by_profile
  expect_equal(sum(pr$YLL_associated[pr$hospital == "H1" & pr$syndrome == "BSI"]), a$total$YLL_associated[1])
})

test_that("YLL intervals pair mortality draws with profile draws", {
  prof <- list("K" = data.frame(
    hospital = "H1", profile = c("R", "S"), probability = c(0.6, 0.4),
    dominant_class = c("C1", "all_susceptible"), RR_death_profile = c(1.5, 1),
    mort_level = c("hospital", NA)
  ))
  tbl <- data.frame(hospital = "H1", pathogen = "K", P_Lk_fatal = 0.5, base_YLL_h_L = 100)
  set.seed(1)
  rr_b <- 1.5 * exp(rnorm(200, 0, 0.05))
  md <- list("K | C1" = list(RR_death = matrix(rr_b, ncol = 1, dimnames = list(NULL, "H1")),
                             RR_death_all = rr_b))
  pdraw <- data.frame(pathogen = "K", hospital = "H1", profile = rep(c("R", "S"), each = 200),
                      draw = rep(1:200, 2), probability = c(rep(0.6, 200), rep(0.4, 200)))
  a <- suppressMessages(daly_calc_yll_associated(prof, tbl, facility_col = "hospital",
                                                 mort_draws = md, profile_draws = pdraw))$total
  y <- 50 * (0.6 * rr_b) / (0.4 + 0.6 * rr_b)
  expect_equal(a$YLL_associated_lower, unname(quantile(y, 0.025)))
  expect_equal(a$YLL_associated_upper, unname(quantile(y, 0.975)))
  expect_equal(a$uncertainty_sources, "RR + profile")
  expect_equal(a$n_draws, 200L)
  w <- suppressMessages(daly_calc_yll_associated(prof, tbl, facility_col = "hospital", mort_draws = md,
                                                 profile_draws = pdraw, return_draws = TRUE))
  expect_equal(dim(w$draws), c(1L, 200L))
  expect_equal(as.numeric(w$draws[1, ]), y)
  r <- suppressMessages(daly_calc_yll_attributable(prof, tbl, facility_col = "hospital", mort_draws = md))$total
  expect_equal(r$uncertainty_sources, "RR only")
  expect_true(r$YLL_attributable_lower < r$YLL_attributable && r$YLL_attributable < r$YLL_attributable_upper)
})

test_that("daly_calc_pathogen_fraction_nonfatal weights discharged patients only", {
  fac <- facility()
  fac$outcome[fac$outcome == "Alive"] <- "Discharged"
  out <- suppressMessages(daly_calc_pathogen_fraction_nonfatal(fac, "syndrome", "BSI",
    polymicrobial_col = "poly", patient_col = "patient_id", pathogen_col = "organism",
    outcome_col = "outcome"
  ))$P_Lk_prime
  # 6 discharged: 4 E. coli, 2 K. pneumoniae
  expect_equal(setNames(out$P_Lk_prime, out$organism), c(`E. coli` = 4 / 6, `K. pneumoniae` = 2 / 6))
  expect_equal(sum(out$P_Lk_prime), 1)
})

test_that("daly_count_non_fatal_incident_cases counts distinct discharged admissions per hospital x syndrome", {
  adm <- data.frame(
    readmission_id = c("A1", "A1", "A1", "A2", "A3", "A4", "A5", "A6", "A7"),
    hospital = c("H1", "H1", "H1", "H1", "H1", "H2", "H2", "H2", "H2"),
    syndrome = c("BSI", "BSI", "BSI", "BSI", "UTI", "bsi", "", NA, "UTI"),
    outcome = c("Discharged", "Discharged", "Discharged", "Death", "Discharged",
                "Discharged", "Discharged", "Discharged", "LAMA")
  )
  expect_message(
    out <- daly_count_non_fatal_incident_cases(adm, "syndrome", NULL, "readmission_id", "outcome",
      facility_col = "hospital"
    ),
    "2 discharged admission\\(s\\) have no syndrome"
  )
  out <- out[order(out$hospital, out$syndrome), ]
  # A1 (3 rows) counts once; A2 death, A7 LAMA excluded; A5/A6 have no syndrome
  expect_equal(out$hospital, c("H1", "H1", "H2"))
  expect_equal(tolower(out$syndrome), c("bsi", "uti", "bsi"))
  expect_equal(out$I_h_L, c(1L, 1L, 1L))

  bsi <- suppressMessages(daly_count_non_fatal_incident_cases(adm, "syndrome", "BSI", "readmission_id",
    "outcome", facility_col = "hospital", facility_name = "H1"
  ))
  expect_equal(bsi$I_h_L, 1L)
  pooled <- suppressMessages(daly_count_non_fatal_incident_cases(adm, "syndrome", "bsi", "readmission_id", "outcome"))
  expect_equal(pooled$I_h_L, 2L) # A1 and A4, case-insensitive syndrome match

  two <- rbind(adm, data.frame(readmission_id = "A1", hospital = "H1", syndrome = "UTI", outcome = "Discharged"))
  expect_warning(
    suppressMessages(daly_count_non_fatal_incident_cases(two, "syndrome", NULL, "readmission_id", "outcome")),
    "more than one syndrome"
  )
  expect_error(daly_count_non_fatal_incident_cases(adm, "syndrome", NULL, "readmission_id", "missing_col"), "Missing column")
})

test_that("daly_calc_pathogen_fraction_nonfatal counts polymicrobial cases fully or split", {
  d <- data.frame(
    adm = c("A1", "A2", "A2", "A2", "A3", "A4", "A5", "A6"),
    hosp = c("H1", "H1", "H1", "H1", "H1", "H1", "H2", "H2"),
    syndrome = "BSI",
    poly = c(0, 1, 1, 1, 0, 0, 0, 0),
    organism = c("Kleb", "Kleb", "Acin", "Ecoli", "Ecoli", "", "Kleb", "Ecoli"),
    outcome = c("Discharged", "Discharged", "Discharged", "Discharged", "Discharged", "Discharged", "Discharged", "Death")
  )
  args <- list(d, "BSI", syndrome_col = "syndrome", patient_col = "adm", pathogen_col = "organism",
               outcome_col = "outcome", facility_col = "hosp")
  full <- suppressMessages(do.call(daly_calc_pathogen_fraction_nonfatal, c(args[-2], syndrome_name = "BSI")))
  h1 <- full$facility_level[full$facility_level$hosp == "H1", ]
  # H1: 4 discharged admissions (A4 has no organism but still counts in I_h_L)
  expect_true(all(h1$N_NF_hL == 4))
  expect_equal(setNames(h1$N_NF_hLK, h1$organism)[c("Kleb", "Acin", "Ecoli")], c(Kleb = 2, Acin = 1, Ecoli = 2))
  expect_equal(sum(h1$P_Lk_prime), 5 / 4) # polymicrobial A2 counted under all three
  # denominator equals the direct count of non-fatal incident cases
  ihl <- suppressMessages(daly_count_non_fatal_incident_cases(d, "syndrome", "BSI", "adm", "outcome", facility_col = "hosp"))
  expect_equal(unique(full$facility_level$N_NF_hL[full$facility_level$hosp == "H1"]), ihl$I_h_L[ihl$hosp == "H1"])
  expect_false("I_h_L" %in% names(full$facility_level))
  expect_equal(full$P_Lk_prime$N_NF_L[1], 5) # pooled: H1 4 + H2 1

  split <- suppressMessages(do.call(daly_calc_pathogen_fraction_nonfatal,
                                    c(args[-2], syndrome_name = "BSI", polymicrobial_weight = "split")))
  s1 <- split$facility_level[split$facility_level$hosp == "H1", ]
  expect_equal(setNames(s1$N_NF_hLK, s1$organism)[c("Kleb", "Acin", "Ecoli")], c(Kleb = 1 + 1 / 3, Acin = 1 / 3, Ecoli = 1 + 1 / 3))
  expect_equal(sum(s1$P_Lk_prime), 1)

  # pathogen_name does not shrink the "full" denominator
  k <- suppressMessages(do.call(daly_calc_pathogen_fraction_nonfatal, c(args[-2], syndrome_name = "BSI", pathogen_name = "kleb")))
  expect_equal(k$facility_level$P_Lk_prime[k$facility_level$hosp == "H1"], 2 / 4)

  # GLASS list without a specimen keeps listed pathogens of polymicrobial rows
  g <- suppressMessages(do.call(daly_calc_pathogen_fraction_nonfatal,
    c(args[-2], syndrome_name = "BSI", polymicrobial_col = "poly",
      glass_ref = list(data.frame(specimen = "Blood", pathogen = c("Kleb", "Ecoli"))))))
  g1 <- g$facility_level[g$facility_level$hosp == "H1", ]
  expect_false("Acin" %in% g1$organism)
  expect_equal(setNames(g1$N_NF_hLK, g1$organism)[c("Kleb", "Ecoli")], c(Kleb = 2, Ecoli = 2))
})

test_that("daly_count_fatal_cases counts distinct fatal admissions per hospital x syndrome", {
  adm <- data.frame(
    readmission_id = c("A1", "A1", "A2", "A3", "A4", "A5", "A6"),
    hospital = c("H1", "H1", "H1", "H1", "H2", "H2", "H2"),
    syndrome = c("BSI", "BSI", "BSI", "UTI", "bsi", "", "UTI"),
    outcome = c("Death", "Death", "Discharged", "Death", "Death", "Death", "LAMA")
  )
  expect_message(
    out <- daly_count_fatal_cases(adm, "syndrome", NULL, "readmission_id", "outcome", facility_col = "hospital"),
    "1 fatal admission\\(s\\) have no syndrome"
  )
  out <- out[order(out$hospital, tolower(out$syndrome)), ]
  expect_equal(out$D_h_L, c(1L, 1L, 1L)) # H1 BSI (A1 once), H1 UTI, H2 BSI
  expect_equal(tolower(out$syndrome), c("bsi", "uti", "bsi"))
})

test_that("daly_calc_pathogen_fraction_fatal counts deaths fully or split, denominator = D_h_L", {
  d <- data.frame(
    adm = c("A1", "A2", "A2", "A3", "A4", "A5"),
    hosp = c("H1", "H1", "H1", "H1", "H1", "H2"),
    syndrome = "BSI",
    organism = c("Kleb", "Kleb", "Ecoli", "Ecoli", "", "Kleb"),
    outcome = c("Death", "Death", "Death", "Discharged", "Death", "Death")
  )
  args <- list(d, syndrome_col = "syndrome", syndrome_name = "BSI", patient_col = "adm",
               pathogen_col = "organism", outcome_col = "outcome", facility_col = "hosp")
  full <- suppressMessages(do.call(daly_calc_pathogen_fraction_fatal, args))
  h1 <- full$facility_level[full$facility_level$hosp == "H1", ]
  # H1 deaths: A1, A2 (Kleb + Ecoli), A4 (no organism) -> 3
  expect_true(all(h1$N_F_hL == 3))
  expect_equal(setNames(h1$N_F_hLK, h1$organism)[c("Kleb", "Ecoli")], c(Kleb = 2, Ecoli = 1))
  expect_equal(sum(h1$P_Lk_fatal), 1)
  dhl <- suppressMessages(daly_count_fatal_cases(d, "syndrome", "BSI", "adm", "outcome", facility_col = "hosp"))
  expect_equal(h1$N_F_hL[1], dhl$D_h_L[dhl$hosp == "H1"])
  expect_equal(full$P_Lk_fatal$N_F_L[1], 4) # pooled: H1 3 + H2 1
  split <- suppressMessages(do.call(daly_calc_pathogen_fraction_fatal, c(args, polymicrobial_weight = "split")))
  s1 <- split$facility_level[split$facility_level$hosp == "H1", ]
  expect_equal(setNames(s1$N_F_hLK, s1$organism)[c("Kleb", "Ecoli")], c(Kleb = 1.5, Ecoli = 0.5))
  expect_equal(sum(s1$P_Lk_fatal), 1)
})

test_that("daly_calc_base_yll spreads missing ages and sums age and sex strata to the total", {
  d <- data.frame(
    adm = c("A1", "A2", "A3", "A4", "A5", "A6", "A6"),
    hosp = c("H1", "H1", "H1", "H1", "H1", "H2", "H2"),
    syndrome = "BSI",
    outcome = c("Death", "Death", "Death", "Discharged", "Death", "Death", "Death"),
    age_bin = c("40-45", "60-65", "60-65", "20-25", NA, "<1", "<1"),
    sex = c("Male", "Female", "Male", "Male", "Female", "Female", "Female")
  )
  le <- daly_load_life_expectancy(system.file("extdata", "life_expectancy_all.csv", package = "anumaan"))
  e <- function(s, a) le$life_expectancy[le$sex == s & le$age_bin == a]
  r <- suppressMessages(daly_calc_base_yll(d, "syndrome", NULL, "adm", "outcome",
    age_bin_col = "age_bin", facility_col = "hosp"))
  t1 <- r$total[r$total$hosp == "H1", ]
  expect_equal(t1$D_h_L, 4L)
  expect_equal(t1$n_age_missing, 1L)
  # 3 deaths with a known age, scaled to the 4 deaths
  expect_equal(t1$base_YLL_h_L, 4 / 3 * (e("Combined", "40-45") + 2 * e("Combined", "60-65")))
  expect_equal(r$total$base_YLL_h_L[r$total$hosp == "H2"], e("Combined", "0-1")) # "<1" -> "0-1", A6 once
  expect_equal(sum(r$by_age$base_YLL), sum(r$total$base_YLL_h_L))
  expect_equal(sum(r$by_age$D_x[r$by_age$hosp == "H1"]), 4)

  s <- suppressMessages(daly_calc_base_yll(d, "syndrome", NULL, "adm", "outcome",
    age_bin_col = "age_bin", facility_col = "hosp", sex_col = "sex", by_sex = TRUE))
  expect_equal(s$total$base_YLL_h_L[s$total$hosp == "H1"],
               4 / 3 * (e("Male", "40-45") + e("Female", "60-65") + e("Male", "60-65")))
  expect_equal(sum(s$by_sex$base_YLL), sum(s$total$base_YLL_h_L))
  expect_equal(sum(s$by_age$base_YLL), sum(s$total$base_YLL_h_L))
  expect_equal(sum(s$by_age_sex$base_YLL), sum(s$total$base_YLL_h_L))
  expect_error(daly_calc_base_yll(d, "syndrome", NULL, "adm", "outcome", age_bin_col = "age_bin", by_sex = TRUE),
               "sex_col")
})
