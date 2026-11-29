# Mortality relative risk (logistic regression + g-computation) and its
# assignment to resistance profiles

# Synthetic cohort: two hospitals with different baseline risk of death;
# resistance raises the odds of death (true OR = 3).
mort_cohort <- function(n = 600, seed = 7) {
  set.seed(seed)
  hosp <- sample(c("H1", "H2"), n, replace = TRUE)
  res <- stats::rbinom(n, 1, ifelse(hosp == "H1", 0.6, 0.4))
  icu <- stats::rbinom(n, 1, 0.4)
  age <- round(stats::runif(n, 18, 85))
  eta <- -2 + log(3) * res + 0.8 * icu + 0.02 * (age - 50) + ifelse(hosp == "H2", 1, 0)
  died <- stats::rbinom(n, 1, stats::plogis(eta)) == 1
  adm <- as.Date("2024-01-01") + sample(0:200, n, replace = TRUE)
  data.frame(
    PatientInformation_id = sprintf("A%04d", seq_len(n)),
    patient = sprintf("P%04d", (seq_len(n) + 1) %/% 2), # two admissions per patient
    center_name = hosp,
    organism_name = "Klebsiella pneumoniae",
    infection_type = sample(c("HAI", "CAI"), n, replace = TRUE),
    antibiotic_class = "Carbapenems",
    antibiotic_name = "Meropenem",
    antibiotic_value = ifelse(res == 1, "R", "S"),
    unit_type = ifelse(icu == 1, "ICU", "Ward"),
    date_of_first_positive_culture = adm + 2,
    final_outcome = ifelse(died, "Death", "Discharged"),
    Age = age,
    Gender = sample(c("M", "F"), n, replace = TRUE),
    stringsAsFactors = FALSE
  )
}

fit_mort <- function(d, ...) {
  suppressWarnings(suppressMessages(daly_fit_mortality_rr(d, ...)))
}

test_that("with resistance only, p_R / p_S are the observed death rates and RR their ratio", {
  d <- mort_cohort()
  fit <- fit_mort(d, age_col = NULL, sex_col = NULL, infection_type_col = NULL,
                  hospital_effect = "none", firth = FALSE, ci_method = "none")
  rr <- fit$rr
  rate_r <- mean(d$final_outcome[d$antibiotic_value == "R"] == "Death")
  rate_s <- mean(d$final_outcome[d$antibiotic_value == "S"] == "Death")
  expect_equal(rr$p_R, rate_r, tolerance = 1e-8)
  expect_equal(rr$p_S, rate_s, tolerance = 1e-8)
  expect_equal(rr$RR_death, rate_r / rate_s, tolerance = 1e-8)
  expect_equal(rr$OR_death, (rate_r / (1 - rate_r)) / (rate_s / (1 - rate_s)), tolerance = 1e-8)
  expect_equal(rr$death_rate_resistant, rate_r)
})

test_that("stratified models without covariates reproduce each hospital's crude RR", {
  d <- mort_cohort()
  fit <- fit_mort(d, age_col = NULL, sex_col = NULL, infection_type_col = NULL,
                  hospital_effect = "stratified", firth = FALSE, ci_method = "none")
  h <- fit$hospital
  crude <- sapply(c("H1", "H2"), function(x) {
    s <- d[d$center_name == x, ]
    mean(s$final_outcome[s$antibiotic_value == "R"] == "Death") /
      mean(s$final_outcome[s$antibiotic_value == "S"] == "Death")
  })
  expect_equal(h$RR_death[match(c("H1", "H2"), h$hospital)], unname(crude), tolerance = 1e-8)
})

test_that("Firth with resistance only equals the 2x2 table with 0.5 added to each cell", {
  d <- mort_cohort(n = 300)
  fit <- fit_mort(d, age_col = NULL, sex_col = NULL, infection_type_col = NULL,
                  hospital_effect = "none", firth = TRUE, ci_method = "none")
  dr <- d$final_outcome == "Death"; r <- d$antibiotic_value == "R"
  or_haldane <- ((sum(dr & r) + 0.5) * (sum(!dr & !r) + 0.5)) /
    ((sum(!dr & r) + 0.5) * (sum(dr & !r) + 0.5))
  expect_equal(fit$rr$OR_death, or_haldane, tolerance = 1e-6)
})

test_that("hospital fixed effect shares the OR and gives hospital-specific RR with intervals", {
  fit <- fit_mort(mort_cohort(n = 800), cluster_id_col = "patient", unit_type_col = "unit_type",
                  ci_method = "bootstrap", n_boot = 60, seed = 4, return_draws = TRUE)
  rr <- fit$rr; h <- fit$hospital
  expect_equal(nrow(rr), 1L)
  expect_true(rr$OR_death > 1.5 && rr$OR_death < 6)
  expect_equal(rr$OR_death, exp(rr$beta_logit))
  expect_true(rr$OR_lower < rr$OR_death && rr$OR_death < rr$OR_upper)
  expect_setequal(h$hospital, c("H1", "H2"))
  expect_equal(h$RR_death, h$p_R / h$p_S)
  # shared OR, so the higher-risk hospital (H2) has the smaller RR
  expect_true(h$RR_death[h$hospital == "H2"] < h$RR_death[h$hospital == "H1"])
  expect_true(all(h$RR_death > 1 & h$RR_death < rr$OR_death))
  expect_true(all(h$RR_death_lower < h$RR_death & h$RR_death < h$RR_death_upper))
  expect_true(all(h$p_S_lower < h$p_S & h$p_S < h$p_S_upper))
  expect_true(grepl("ICU", rr$covariates))
  expect_true(is.finite(rr$RxHospital_p))
  dr <- fit$draws[["Klebsiella pneumoniae | Carbapenems"]]
  expect_length(dr$OR_death, rr$n_boot_ok)
  expect_equal(dim(dr$RR_death), c(rr$n_boot_ok, 2L))
  expect_equal(dr$RR_death, dr$p_R / dr$p_S)
})

test_that("delta-method intervals are close to the bootstrap", {
  d <- mort_cohort(n = 800)
  a <- fit_mort(d, ci_method = "delta")$hospital
  b <- fit_mort(d, ci_method = "bootstrap", n_boot = 300, seed = 2)$hospital
  expect_equal(a$RR_death, b$RR_death)
  expect_equal(a$RR_death_lower, b$RR_death_lower, tolerance = 0.06)
  expect_equal(a$RR_death_upper, b$RR_death_upper, tolerance = 0.06)
})

test_that("only death and discharged outcomes are modelled; others are counted", {
  d <- mort_cohort()
  d$final_outcome[1:30] <- "LAMA"
  d$final_outcome[31:35] <- ""
  fit <- fit_mort(d, ci_method = "none")
  oc <- fit$outcomes
  expect_equal(oc$n_admissions[oc$final_outcome == "LAMA"], 30L)
  expect_false(oc$used[oc$final_outcome == "LAMA"])
  expect_equal(fit$rr$n_admissions, nrow(d) - 35L)
})

test_that("a hospital with no deaths is kept with Firth and skipped without it", {
  d <- mort_cohort()
  h3 <- d[1:40, ]
  h3$center_name <- "H3"; h3$final_outcome <- "Discharged"
  h3$PatientInformation_id <- paste0("H3_", h3$PatientInformation_id)
  d <- rbind(d, h3)
  f <- fit_mort(d, ci_method = "none")
  expect_true("H3" %in% f$hospital$hospital)
  expect_true(f$hospital$zero_deaths[f$hospital$hospital == "H3"])
  expect_true(is.finite(f$hospital$RR_death[f$hospital$hospital == "H3"]))
  g <- fit_mort(d, ci_method = "none", firth = FALSE)
  expect_false("H3" %in% g$hospital$hospital)
  expect_true(any(g$skipped$hospital == "H3" & grepl("no deaths", g$skipped$reason)))
})

test_that("resistance is built from each pathogen's own results", {
  base <- mort_cohort(n = 300, seed = 21)
  other <- base
  other$organism_name <- "Escherichia coli"
  other$antibiotic_value <- "R"
  one <- fit_mort(base, ci_method = "none")$rr
  both <- fit_mort(rbind(base, other), ci_method = "none")$rr
  kp <- both[both$pathogen == "Klebsiella pneumoniae", ]
  expect_equal(kp$n_resistant, one$n_resistant)
  expect_equal(kp$OR_death, one$OR_death)
})

test_that("deprecated mortality arguments warn", {
  expect_warning(
    suppressMessages(daly_fit_mortality_rr(mort_cohort(), comorbidity_col = "x", ci_method = "none")),
    "Deprecated and ignored"
  )
  expect_warning(
    suppressMessages(daly_fit_mortality_rr(mort_cohort(), patient_id_col = "PatientInformation_id",
                                           ci_method = "none")),
    "deprecated"
  )
})

# ---- assignment to profiles ---------------------------------------------------

toy_mort_fit <- function() {
  list(
    rr = data.frame(
      pathogen = "Klebsiella pneumoniae", antibiotic_class = c("Carbapenems", "Fluoroquinolones"),
      hospital = NA_character_, RR_death = c(1.5, 1.2), RR_death_lower = c(1.3, 1.1),
      RR_death_upper = c(1.7, 1.3), p_R = c(0.30, 0.24), p_S = c(0.20, 0.20)
    ),
    hospital = data.frame(
      pathogen = "Klebsiella pneumoniae",
      antibiotic_class = c("Carbapenems", "Fluoroquinolones", "Carbapenems", "Fluoroquinolones"),
      hospital = c("H1", "H1", "H2", "H2"),
      RR_death = c(1.6, 1.3, 1.1, 1.4), RR_death_lower = c(1.4, 1.1, 1.0, 1.2),
      RR_death_upper = c(1.8, 1.5, 1.2, 1.6), p_R = c(0.32, 0.26, 0.33, 0.42),
      p_S = c(0.20, 0.20, 0.30, 0.30)
    )
  )
}

toy_burden <- function() {
  data.frame(
    hospital = c("H1", "H1", "H1", "H2", "H2", "H2", "ALL"),
    pathogen = "klebsiella pneumoniae",
    profile = c("RR", "SR", "SS", "RR", "SR", "SS", "RR"),
    mean = c(0.5, 0.2, 0.3, 0.6, 0.1, 0.3, 0.55),
    classes = "Carbapenems;Fluoroquinolones"
  )
}

test_that("the max rule uses each hospital's own RR", {
  out <- suppressMessages(daly_assign_mortality_rr_to_profiles(toy_burden(), toy_mort_fit()))
  p <- out[["klebsiella pneumoniae"]]
  rr_h1 <- p[p$hospital == "H1" & p$profile == "RR", ]
  rr_h2 <- p[p$hospital == "H2" & p$profile == "RR", ]
  expect_equal(rr_h1$dominant_class, "Carbapenems")      # 1.6 > 1.3
  expect_equal(rr_h1$RR_death_profile, 1.6)
  expect_equal(rr_h2$dominant_class, "Fluoroquinolones") # 1.4 > 1.1
  expect_equal(rr_h2$RR_death_profile, 1.4)
  expect_equal(rr_h2$p_R_profile, 0.42)
  expect_equal(rr_h2$mort_level, "hospital")
  ss <- p[p$profile == "SS", ]
  expect_true(all(ss$RR_death_profile == 1 & ss$dominant_class == "all_susceptible"))
  all_row <- p[p$hospital == "ALL", ]
  expect_equal(all_row$mort_level, "network")
  expect_equal(all_row$RR_death_profile, 1.5)
  expect_equal(p$probability, toy_burden()$mean)
})

test_that("a class without a mortality estimate falls back with a warning", {
  b <- toy_burden()
  b$classes <- "Carbapenems;Colistin"
  expect_warning(
    out <- suppressMessages(daly_assign_mortality_rr_to_profiles(b, toy_mort_fit())),
    "fallback"
  )
  p <- out[[1]]
  sr <- p[p$profile == "SR" & p$hospital == "H1", ]
  expect_equal(sr$RR_death_profile, 1)
  expect_equal(sr$mort_level, "fallback")
})

test_that("daly_calc_paf_mortality applies the Levin formula within each hospital", {
  prof <- suppressMessages(daly_assign_mortality_rr_to_profiles(
    toy_burden()[toy_burden()$hospital != "ALL", ], toy_mort_fit()
  ))
  paf <- suppressMessages(daly_calc_paf_mortality(prof))[[1]]
  bh <- paf$by_hospital
  s1 <- 0.5 * (1.6 - 1) + 0.2 * (1.3 - 1)
  s2 <- 0.6 * (1.4 - 1) + 0.1 * (1.4 - 1)
  expect_equal(bh$PAF_k_mort[bh$hospital == "H1"], round(s1 / (1 + s1), 6))
  expect_equal(bh$PAF_k_mort[bh$hospital == "H2"], round(s2 / (1 + s2), 6))
  expect_equal(bh$sum_probability, c(1, 1))
  expect_true(is.na(paf$PAF_k_mort))
  pp <- paf$per_profile
  expect_equal(pp$PAF_mortality[pp$hospital == "H1" & pp$profile == "RR"], round(0.5 * 0.6 / (1 + s1), 6))
})

test_that("the associated fraction of deaths is computed within each hospital", {
  prof <- suppressMessages(daly_assign_mortality_rr_to_profiles(toy_burden(), toy_mort_fit()))
  expect_warning(
    fa <- suppressMessages(daly_calc_resistance_prevalence_fatal(prof))[[1]],
    "do not sum to 1" # the toy "ALL" rows hold one profile only
  )
  bh <- fa$by_hospital
  # H1: resistant RR (0.5 x 1.6) and SR (0.2 x 1.3); susceptible 0.3 x 1
  num1 <- 0.5 * 1.6 + 0.2 * 1.3
  expect_equal(bh$fraction_assoc[bh$hospital == "H1"], round(num1 / ((1 - 0.7) * 1 + num1), 6))
  expect_equal(bh$resistant_share_infections[bh$hospital == "H1"], 0.7)
  num2 <- 0.6 * 1.4 + 0.1 * 1.4
  expect_equal(bh$fraction_assoc[bh$hospital == "H2"], round(num2 / (0.3 + num2), 6))
  # "ALL" rows use the all-hospital RR (1.5 for RR, 1.2 for SR)
  num_all <- 0.55 * 1.5
  expect_equal(bh$fraction_assoc[bh$hospital == "ALL"], round(num_all / (0.45 + num_all), 6))
  # same denominator as the PAF, and per-profile shares add up to the fraction
  paf <- suppressWarnings(suppressMessages(daly_calc_paf_mortality(prof)))[[1]]$by_hospital
  expect_equal(bh$denominator_assoc, paf$denominator_mort[match(bh$hospital, paf$hospital)])
  pp <- fa$per_profile
  expect_equal(as.numeric(tapply(pp$R_kd, pp$hospital, sum)[bh$hospital]), bh$fraction_assoc, tolerance = 1e-5)
  expect_true(is.na(fa$R_k))
})
