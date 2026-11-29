# Mortality relative risk: logistic regression with hospital fixed effects,
# g-computation per hospital, and assignment to resistance profiles.

# daly_fit_mortality_rr
#' Fit the Relative Risk of Death with a Logistic Regression
#'
#' For each pathogen and antibiotic class, fits a logistic regression to the
#' death of admissions that died or were discharged alive:
#'
#' \deqn{\mathrm{logit}\,P(Death_i = 1) = \beta_0 + \beta_R R_i + \beta_1 Age_i
#'   + \beta_2 Sex_i + \beta_3 HAI_i + \beta_4 ICU_i + \gamma_{h(i)}}
#'
#' and returns the odds ratio \eqn{OR = \exp(\beta_R)} and, by
#' g-computation, the risk of death of resistant admissions (\code{p_R}), of
#' the same admissions had they been susceptible (\code{p_S}) and their ratio
#' \code{RR_death = p_R / p_S}, per hospital and for all hospitals combined.
#'
#' @section Cohort and unit of analysis:
#' One row per admission x pathogen x antibiotic class. Only admissions whose
#' final outcome is \code{death_value} (death = 1) or \code{survivor_value}
#' (death = 0) are modelled; other outcomes (e.g. left against medical
#' advice, referred, blank) have an unknown vital status and are excluded and
#' counted in \code{outcomes}. An admission with several pathogens enters
#' each pathogen's models.
#'
#' @section Resistance (worst phenotype):
#' As in \code{daly_fit_los_rr()}: a class is resistant (\code{R = 1}) when any
#' result of that pathogen for any drug in the class is R, and susceptible
#' (\code{R = 0}) when it was tested and no result is R. Results of other
#' pathogens in the admission are not used. With
#' \code{intermediate_as_resistant = TRUE}, I counts as R except for colistin
#' (I -> S); with \code{FALSE}, I results are dropped.
#'
#' @section Covariates:
#' Taken from each admission's earliest culture of the pathogen: HAI (1 if
#' \code{infection_type_col} equals \code{hai_value}, 0 if \code{cai_value},
#' otherwise missing), age (linear), sex and ICU (when \code{unit_type_col}
#' is given). Admissions with a missing covariate are dropped from that model
#' (\code{n_dropped_covariates}); a covariate with no variation in a model is
#' left out of it.
#'
#' @section Hospital effect:
#' \describe{
#'   \item{\code{"fixed"} (default)}{One model per pathogen x class across all
#'     hospitals with hospital as a fixed effect: each hospital has its own
#'     baseline risk of death and the odds ratio of resistance is shared.
#'     Because the odds ratio is shared, the hospital RR differs with the
#'     hospital's baseline risk (it is closer to the OR where deaths are
#'     rarer).}
#'   \item{\code{"none"}}{One model with no hospital term.}
#'   \item{\code{"stratified"}}{A separate model in each hospital.}
#' }
#' \code{RxHospital_p} is the likelihood-ratio p-value for adding a
#' resistance x hospital interaction (unpenalised fit).
#'
#' @section p_R, p_S and RR_death:
#' For the resistant admissions of a hospital, each admission's predicted
#' risk is computed twice, with \code{R = 1} and with \code{R = 0}, keeping
#' its other covariates and hospital:
#' \deqn{p_{R,h} = \frac{1}{n_{R,h}} \sum_{i \in R_h}
#'   \mathrm{expit}(\eta_i \mid R_i = 1), \quad
#'   p_{S,h} = \frac{1}{n_{R,h}} \sum_{i \in R_h}
#'   \mathrm{expit}(\eta_i \mid R_i = 0), \quad
#'   RR_{death,h} = p_{R,h} / p_{S,h}}
#' \code{p_S} is the risk the resistant admissions would have had with a
#' susceptible infection, so \code{RR_death} is standardised to the resistant
#' admissions. A hospital with no resistant admissions in a class is averaged
#' over all its admissions instead (\code{fallback_all_admissions = TRUE}).
#' The all-hospital values in \code{rr} are averaged over every resistant
#' admission. With no covariates and no Firth correction, \code{p_R} and
#' \code{p_S} are the observed death rates of R and S admissions and
#' \code{RR_death} their ratio.
#'
#' @section Firth correction:
#' With \code{firth = TRUE} (default) the model is fitted by Firth's
#' penalised likelihood, which gives finite estimates when a hospital has no
#' deaths (or only deaths) in a pathogen x class, and reduces small-sample
#' bias. Such hospitals are flagged \code{zero_deaths} / \code{all_deaths}.
#' With \code{firth = FALSE} the model is an ordinary logistic regression and
#' those hospitals are dropped from the model and listed in \code{skipped}.
#'
#' @section Confidence intervals:
#' \describe{
#'   \item{\code{"bootstrap"} (default)}{Clusters (\code{cluster_id_col}, e.g.
#'     a patient ID; the admission when \code{NULL}) are resampled within
#'     each hospital, the model is refitted, and the OR, \code{p_R},
#'     \code{p_S}, \code{RR_death} and the risk difference are recomputed.
#'     Intervals are percentiles of the replicates.}
#'   \item{\code{"delta"}}{Delta method with a cluster-robust (sandwich)
#'     covariance matrix.}
#'   \item{\code{"none"}}{No intervals.}
#' }
#'
#' @param data Data frame with one row per antibiotic test result.
#' @param admission_id_col Character. Admission identifier; the unit of
#'   analysis. Default \code{"PatientInformation_id"}.
#' @param cluster_id_col Character or \code{NULL}. Identifier clustering
#'   repeated admissions of the same patient (bootstrap and sandwich
#'   covariance). \code{NULL} clusters by admission.
#' @param facility_col Character or \code{NULL}. Hospital column. \code{NULL}
#'   pools everything and forces \code{hospital_effect = "none"}.
#' @param organism_col Character. Pathogen column.
#' @param syndrome_col Character. Syndrome column (used with
#'   \code{syndrome_name}).
#' @param infection_type_col Character or \code{NULL}. Column holding the
#'   HAI/CAI classification. Default \code{"infection_type"}.
#' @param antibiotic_class_col,antibiotic_name_col,antibiotic_value_col
#'   Character. Antibiotic class, drug name and S/I/R result columns.
#' @param date_culture_col Character. Culture date column, used to take
#'   covariates from each admission's earliest culture of the pathogen.
#' @param final_outcome_col Character. Final outcome column.
#' @param death_value,survivor_value Character vectors. Outcome values coded
#'   as death (1) and as discharged alive (0). Other values are excluded.
#' @param age_col,sex_col Character or \code{NULL}. Age and sex columns;
#'   \code{NULL} leaves the covariate out.
#' @param unit_type_col Character or \code{NULL}. Ward / ICU column.
#' @param syndrome_name Character or \code{NULL}. Restrict to one syndrome.
#' @param organism_name Character vector or \code{NULL}. Pathogens to model.
#' @param classes \code{NULL} (all classes), a character vector, or a named
#'   list of character vectors (a panel per pathogen).
#' @param hospital_effect One of \code{"fixed"}, \code{"none"},
#'   \code{"stratified"}.
#' @param reference_hospital Character or \code{NULL}. Reference level of the
#'   hospital fixed effect; \code{NULL} uses the hospital with most
#'   admissions. Does not change any estimate.
#' @param intermediate_as_resistant Logical. See "Resistance".
#' @param hai_value,cai_value Character. Values of \code{infection_type_col}
#'   for HAI and CAI.
#' @param icu_values Character vector. Values of \code{unit_type_col} counted
#'   as ICU (case-insensitive substrings).
#' @param firth Logical. Fit by Firth's penalised likelihood. Default
#'   \code{TRUE}.
#' @param min_n,min_resistant,min_susceptible Integer. Minimum admissions,
#'   resistant and susceptible admissions for a model.
#' @param min_deaths Integer. Minimum deaths, and minimum survivors, for a
#'   model.
#' @param flag_min Integer. Hospitals with fewer resistant or susceptible
#'   admissions than this are flagged \code{low_support}.
#' @param ci_method One of \code{"bootstrap"}, \code{"delta"}, \code{"none"}.
#' @param n_boot Integer. Bootstrap replicates. Default 1000.
#' @param conf_level Numeric. Confidence level. Default 0.95.
#' @param seed Integer or \code{NULL}. Random seed for the bootstrap.
#' @param return_draws Logical. Return the bootstrap replicates.
#' @param patient_id_col Deprecated. Use \code{admission_id_col}.
#' @param comorbidity_col,date_admission_col,final_outcome_date_col,hai_threshold_hours,phi_threshold
#'   Deprecated and ignored: comorbidity is no longer a covariate and HAI/CAI
#'   is read from \code{infection_type_col}.
#'
#' @return A list with:
#' \describe{
#'   \item{\code{rr}}{One row per pathogen x class (x hospital for
#'     \code{"stratified"}): counts (admissions, R, S, deaths), observed death
#'     rates of R and S admissions, \code{OR_death} with interval,
#'     \code{beta_logit}, \code{se_logit_cluster}, all-hospital \code{p_R},
#'     \code{p_S}, \code{RR_death} and \code{risk_difference} with
#'     intervals, \code{RxHospital_p}, covariates and settings.}
#'   \item{\code{hospital}}{One row per pathogen x class x hospital: counts,
#'     observed and predicted death rates of R and S admissions (a
#'     calibration check), \code{p_R}, \code{p_S}, \code{RR_death},
#'     \code{risk_difference} with intervals, \code{low_support},
#'     \code{zero_deaths}, \code{all_deaths}, \code{fallback_all_admissions}.}
#'   \item{\code{draws}}{When \code{return_draws = TRUE} and
#'     \code{ci_method = "bootstrap"}: a list named \code{"pathogen | class"}
#'     (\code{"pathogen | class | hospital"} for \code{"stratified"}), each
#'     with \code{OR_death} (vector), \code{p_R}, \code{p_S},
#'     \code{RR_death} (replicate x hospital matrices) and \code{p_R_all},
#'     \code{p_S_all}, \code{RR_death_all} (vectors).}
#'   \item{\code{skipped}}{Pathogen x class (x hospital) combinations not
#'     fitted, with the reason.}
#'   \item{\code{outcomes}}{Admissions per final outcome and whether the
#'     outcome was used.}
#' }
#' @seealso \code{\link{daly_assign_mortality_rr_to_profiles}},
#'   \code{\link{daly_calc_paf_mortality}}, \code{\link{daly_fit_los_rr}}
#' @export
daly_fit_mortality_rr <- function(
  data,
  admission_id_col = "PatientInformation_id",
  cluster_id_col = NULL,
  facility_col = "center_name",
  organism_col = "organism_name",
  syndrome_col = "syndrome",
  infection_type_col = "infection_type",
  antibiotic_class_col = "antibiotic_class",
  antibiotic_name_col = "antibiotic_name",
  antibiotic_value_col = "antibiotic_value",
  date_culture_col = "date_of_first_positive_culture",
  final_outcome_col = "final_outcome",
  death_value = "Death",
  survivor_value = "Discharged",
  age_col = "Age",
  sex_col = "Gender",
  unit_type_col = NULL,
  syndrome_name = NULL,
  organism_name = NULL,
  classes = NULL,
  hospital_effect = c("fixed", "none", "stratified"),
  reference_hospital = NULL,
  intermediate_as_resistant = TRUE,
  hai_value = "HAI",
  cai_value = "CAI",
  icu_values = c("ICU", "Intensive Care", "Critical Care", "PICU", "NICU"),
  firth = TRUE,
  min_n = 20L,
  min_resistant = 5L,
  min_susceptible = 5L,
  min_deaths = 10L,
  flag_min = 10L,
  ci_method = c("bootstrap", "delta", "none"),
  n_boot = 1000L,
  conf_level = 0.95,
  seed = NULL,
  return_draws = FALSE,
  patient_id_col = NULL,
  comorbidity_col = NULL,
  date_admission_col = NULL,
  final_outcome_date_col = NULL,
  hai_threshold_hours = NULL,
  phi_threshold = NULL
) {
  hospital_effect <- match.arg(hospital_effect)
  ci_method <- match.arg(ci_method)
  if (!is.null(patient_id_col)) {
    warning("`patient_id_col` is deprecated; use `admission_id_col`. Using it as the admission ID.", call. = FALSE)
    admission_id_col <- patient_id_col
  }
  ignored <- c(
    comorbidity_col = !is.null(comorbidity_col), date_admission_col = !is.null(date_admission_col),
    final_outcome_date_col = !is.null(final_outcome_date_col),
    hai_threshold_hours = !is.null(hai_threshold_hours), phi_threshold = !is.null(phi_threshold)
  )
  if (any(ignored)) {
    warning(sprintf(
      "Deprecated and ignored: %s. Covariates are age, sex, HAI (from `infection_type_col`), ICU and hospital.",
      paste0("`", names(ignored)[ignored], "`", collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  required <- c(
    admission_id_col, organism_col, infection_type_col,
    antibiotic_class_col, antibiotic_name_col, antibiotic_value_col,
    final_outcome_col, facility_col, cluster_id_col, age_col, sex_col, unit_type_col
  )
  if (!is.null(syndrome_name)) required <- c(required, syndrome_col)
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Missing required column(s): %s", paste(missing_cols, collapse = ", ")))
  }

  data <- as.data.frame(data)
  if (is.null(facility_col)) {
    facility_col <- ".facility_pooled"
    data[[facility_col]] <- "pooled"
    if (hospital_effect != "none") {
      message("No facility_col provided: hospital_effect set to 'none'.")
      hospital_effect <- "none"
    }
  }
  if (!is.null(syndrome_name)) {
    data <- data[.name_key(data[[syndrome_col]]) == .name_key(syndrome_name), , drop = FALSE]
  }
  data <- data[!is.na(data[[organism_col]]) & trimws(as.character(data[[organism_col]])) != "", , drop = FALSE]

  # Vital status: one outcome per admission
  oc <- trimws(as.character(data[[final_outcome_col]]))
  oc[is.na(oc)] <- ""
  adm <- data.frame(
    .id = as.character(data[[admission_id_col]]), .outcome = oc,
    .hosp = as.character(data[[facility_col]]), stringsAsFactors = FALSE
  )
  adm <- adm[!is.na(adm$.id), , drop = FALSE]
  adm_u <- unique(adm)
  if (anyDuplicated(adm_u$.id)) {
    warning(sprintf(
      "%d admission(s) have more than one final outcome or hospital; the first is kept.",
      length(unique(adm_u$.id[duplicated(adm_u$.id)]))
    ), call. = FALSE)
    adm_u <- adm_u[!duplicated(adm_u$.id), , drop = FALSE]
  }
  is_death <- toupper(adm_u$.outcome) %in% toupper(death_value)
  is_surv <- toupper(adm_u$.outcome) %in% toupper(survivor_value)
  outcomes <- stats::aggregate(list(n_admissions = rep(1L, nrow(adm_u))),
                               by = list(final_outcome = adm_u$.outcome), FUN = sum)
  outcomes$used <- toupper(outcomes$final_outcome) %in% toupper(c(death_value, survivor_value))
  outcomes <- outcomes[order(!outcomes$used, -outcomes$n_admissions), , drop = FALSE]
  rownames(outcomes) <- NULL
  n_excl <- sum(!is_death & !is_surv)
  message(sprintf(
    "Mortality cohort: %d admission(s) died, %d discharged alive; %d with another or no outcome excluded.",
    sum(is_death), sum(is_surv), n_excl
  ))
  vital <- data.frame(
    .id = adm_u$.id[is_death | is_surv], .hosp = adm_u$.hosp[is_death | is_surv],
    death = as.integer(is_death[is_death | is_surv]), stringsAsFactors = FALSE
  )
  if (nrow(vital) == 0L) {
    warning("No admissions with a death or survivor outcome.", call. = FALSE)
    return(c(.mort_rr_empty(), list(outcomes = outcomes)))
  }

  status <- .los_class_status(
    data, admission_id_col, organism_col, antibiotic_class_col,
    antibiotic_name_col, antibiotic_value_col, intermediate_as_resistant
  )
  covs <- .los_admission_covariates(
    data, admission_id_col, organism_col, date_culture_col, infection_type_col,
    hai_value, cai_value, age_col, sex_col, unit_type_col, icu_values,
    NULL, cluster_id_col
  )
  cov_terms <- c(
    if (!is.null(age_col)) "Age_model",
    if (!is.null(sex_col)) "Sex_model",
    if (!is.null(infection_type_col)) "HAI",
    if (!is.null(unit_type_col)) "ICU"
  )

  pathogens <- if (!is.null(organism_name)) {
    unique(as.character(status$.org)[.name_key(status$.org) %in% .name_key(organism_name)])
  } else {
    sort(unique(as.character(status$.org)))
  }
  if (length(pathogens) == 0L) {
    warning("None of the requested pathogens were found.", call. = FALSE)
    return(c(.mort_rr_empty(), list(outcomes = outcomes)))
  }

  alpha <- (1 - conf_level) / 2
  rr_rows <- list(); hosp_rows <- list(); draws <- list(); skipped <- list()
  skip <- function(path, cls, hosp, reason) {
    skipped[[length(skipped) + 1L]] <<- data.frame(
      pathogen = path, antibiotic_class = cls, hospital = hosp, reason = reason,
      stringsAsFactors = FALSE
    )
  }

  for (path in pathogens) {
    st_p <- status[status$.org == path, , drop = FALSE]
    path_classes <- .los_classes_for(classes, path, unique(st_p$.class))
    for (cls in path_classes) {
      st <- st_p[.name_key(st_p$.class) == .name_key(cls), c(".id", ".org", "R"), drop = FALSE]
      if (nrow(st) == 0L) {
        skip(path, cls, NA_character_, "class not tested for this pathogen")
        next
      }
      md <- merge(st, vital, by = ".id")
      md <- merge(md, covs, by = c(".id", ".org"))
      n_before <- nrow(md)
      if (length(cov_terms)) md <- md[stats::complete.cases(md[, cov_terms, drop = FALSE]), , drop = FALSE]
      n_dropped <- n_before - nrow(md)

      groups <- if (hospital_effect == "stratified") sort(unique(md$.hosp)) else NA_character_
      for (grp in groups) {
        sub <- if (is.na(grp)) md else md[md$.hosp == grp, , drop = FALSE]
        if (!firth && hospital_effect == "fixed" && nrow(sub)) {
          dh <- tapply(sub$death, sub$.hosp, mean)
          bad <- names(dh)[dh == 0 | dh == 1]
          for (h in bad) {
            skip(path, cls, h, if (dh[[h]] == 0) "no deaths in this hospital (firth = FALSE)" else "no survivors in this hospital (firth = FALSE)")
          }
          sub <- sub[!sub$.hosp %in% bad, , drop = FALSE]
        }
        n_r <- sum(sub$R == 1L); n_s <- sum(sub$R == 0L)
        n_d <- sum(sub$death == 1L); n_a <- sum(sub$death == 0L)
        if (nrow(sub) < min_n || n_r < min_resistant || n_s < min_susceptible) {
          skip(path, cls, grp, sprintf(
            "too few admissions (n = %d, R = %d, S = %d; minimum %d / %d / %d)",
            nrow(sub), n_r, n_s, min_n, min_resistant, min_susceptible
          ))
          next
        }
        if (n_d < min_deaths || n_a < min_deaths) {
          skip(path, cls, grp, sprintf(
            "too few deaths or survivors (deaths = %d, survivors = %d; minimum %d)",
            n_d, n_a, min_deaths
          ))
          next
        }
        res <- .mort_fit_one(
          sub, cov_terms, use_hospital = hospital_effect == "fixed",
          reference_hospital = reference_hospital, firth = firth,
          ci_method = ci_method, n_boot = n_boot, alpha = alpha,
          return_draws = return_draws, flag_min = flag_min
        )
        if (!is.null(res$error)) {
          skip(path, cls, grp, res$error)
          next
        }
        rr_rows[[length(rr_rows) + 1L]] <- data.frame(
          pathogen = path, antibiotic_class = cls, hospital = grp,
          res$rr, n_dropped_covariates = n_dropped,
          hospital_effect = hospital_effect, ci_method = ci_method, firth = firth,
          model_family = "binomial", link_function = "logit",
          syndrome_scope = if (!is.null(syndrome_name)) syndrome_name else "all",
          stringsAsFactors = FALSE
        )
        hosp_rows[[length(hosp_rows) + 1L]] <- data.frame(
          pathogen = path, antibiotic_class = cls, res$hospital,
          stringsAsFactors = FALSE
        )
        if (return_draws && !is.null(res$draws)) {
          key <- paste(c(path, cls, if (!is.na(grp)) grp), collapse = " | ")
          draws[[key]] <- res$draws
        }
      }
    }
  }

  empty <- .mort_rr_empty()
  out <- list(
    rr = if (length(rr_rows)) do.call(rbind, rr_rows) else empty$rr,
    hospital = if (length(hosp_rows)) do.call(rbind, hosp_rows) else empty$hospital,
    draws = if (return_draws) draws else NULL,
    skipped = if (length(skipped)) do.call(rbind, skipped) else empty$skipped,
    outcomes = outcomes
  )
  rownames(out$rr) <- NULL; rownames(out$hospital) <- NULL; rownames(out$skipped) <- NULL
  if (nrow(out$rr) == 0L) {
    warning("No mortality models could be fitted.", call. = FALSE)
  } else {
    message(sprintf(
      "Logistic mortality models fitted: %d pathogen-class estimate(s) (hospital effect: %s; Firth: %s; CI: %s).",
      nrow(out$rr), hospital_effect, firth, ci_method
    ))
  }
  out
}

# Empty return value of daly_fit_mortality_rr()
.mort_rr_empty <- function() {
  list(
    rr = data.frame(pathogen = character(), antibiotic_class = character(),
                    hospital = character(), OR_death = numeric(), RR_death = numeric(),
                    stringsAsFactors = FALSE),
    hospital = data.frame(pathogen = character(), antibiotic_class = character(),
                          hospital = character(), p_R = numeric(), p_S = numeric(),
                          RR_death = numeric(), stringsAsFactors = FALSE),
    draws = NULL,
    skipped = data.frame(pathogen = character(), antibiotic_class = character(),
                         hospital = character(), reason = character(), stringsAsFactors = FALSE)
  )
}

# Logistic regression by Newton-Raphson; with firth = TRUE, Firth's penalised
# likelihood (Jeffreys prior): score X'(y - pi + h (1/2 - pi)), h the
# diagonal of the weighted hat matrix. X must have full column rank.
# Returns coefficients, fitted probabilities and (X'WX)^-1, or NULL.
.mort_logit_fit <- function(X, y, firth = TRUE, start = NULL, maxit = 200L, tol = 1e-6) {
  if (!firth) {
    fit <- tryCatch(
      suppressWarnings(stats::glm.fit(X, y, family = stats::binomial(), start = start,
                                      control = stats::glm.control(maxit = 100))),
      error = function(e) NULL
    )
    if (is.null(fit) || !fit$converged || anyNA(fit$coefficients)) return(NULL)
    b <- fit$coefficients
    p <- drop(stats::plogis(X %*% b))
    ch <- tryCatch(chol(crossprod(X * sqrt(p * (1 - p)))), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    return(list(coefficients = b, fitted = p, bread = chol2inv(ch)))
  }
  b <- if (is.null(start)) rep(0, ncol(X)) else start
  names(b) <- colnames(X)
  pll <- function(b) {
    eta <- drop(X %*% b)
    p <- stats::plogis(eta)
    ch <- tryCatch(chol(crossprod(X * sqrt(p * (1 - p)))), error = function(e) NULL)
    if (is.null(ch)) return(list(value = -Inf))
    list(
      value = sum(y * stats::plogis(eta, log.p = TRUE) + (1 - y) * stats::plogis(-eta, log.p = TRUE)) +
        sum(log(diag(ch))),
      p = p, ch = ch
    )
  }
  cur <- pll(b)
  if (!is.finite(cur$value)) return(NULL)
  converged <- FALSE
  for (it in seq_len(maxit)) {
    p <- cur$p
    inv <- chol2inv(cur$ch)
    Xw <- X * sqrt(p * (1 - p))
    h <- rowSums((Xw %*% inv) * Xw)
    score <- drop(crossprod(X, y - p + h * (0.5 - p)))
    # converged: modified score ~ 0 (a coefficient of a level with few,
    # all-same outcomes converges only linearly, so the step criterion alone
    # would need many iterations)
    if (max(abs(score)) < tol) {
      converged <- TRUE
      break
    }
    step <- drop(inv %*% score)
    mx <- max(abs(step))
    if (mx > 5) step <- step * 5 / mx
    for (k in 0:25) {
      new <- pll(b + step)
      if (is.finite(new$value) && new$value >= cur$value - 1e-10) break
      step <- step / 2
    }
    if (!is.finite(new$value)) return(NULL)
    b <- b + step
    gain <- new$value - cur$value
    cur <- new
    # converged: tiny step, or the penalised likelihood no longer improves
    # (it can be flat along a coefficient supported by very few admissions)
    if (max(abs(step)) < tol || abs(gain) < 1e-10) {
      converged <- TRUE
      break
    }
  }
  if (!converged) return(NULL)
  list(coefficients = b, fitted = cur$p, bread = chol2inv(cur$ch))
}

# p_R / p_S over `rows`: mean predicted risk with R = 1 and R = 0, and their
# gradients with respect to the coefficients (for the delta method).
.mort_gcomp <- function(X, b, rows) {
  X1 <- X[rows, , drop = FALSE]; X1[, "R"] <- 1
  X0 <- X1; X0[, "R"] <- 0
  p1 <- stats::plogis(drop(X1 %*% b)); p0 <- stats::plogis(drop(X0 %*% b))
  list(p_R = mean(p1), p_S = mean(p0),
       g1 = colMeans(X1 * (p1 * (1 - p1))), g0 = colMeans(X0 * (p0 * (1 - p0))))
}

# Fit one logistic model and compute OR, p_R / p_S / RR (all hospitals and
# per hospital) and their intervals.
.mort_fit_one <- function(md, cov_terms, use_hospital, reference_hospital, firth,
                          ci_method, n_boot, alpha, return_draws, flag_min = 10L) {
  terms <- "R"
  for (v in cov_terms) {
    if (length(unique(md[[v]])) > 1L) terms <- c(terms, v)
  }
  if ("Sex_model" %in% terms) {
    tab <- sort(table(md$Sex_model), decreasing = TRUE)
    md$Sex_model <- factor(md$Sex_model, levels = names(tab))
  }
  hosp_levels <- sort(unique(md$.hosp))
  ref <- NA_character_
  if (use_hospital && length(hosp_levels) > 1L) {
    counts <- table(md$.hosp)
    ref <- if (!is.null(reference_hospital) && reference_hospital %in% hosp_levels) {
      reference_hospital
    } else {
      names(counts)[which.max(counts)]
    }
    md$.hosp_f <- stats::relevel(factor(md$.hosp), ref = ref)
    terms <- c(terms, ".hosp_f")
  }
  form <- stats::as.formula(paste("death ~", paste(terms, collapse = " + ")))
  X <- stats::model.matrix(form, data = md)
  qx <- qr(X)
  keep <- sort(qx$pivot[seq_len(qx$rank)])
  if (!"R" %in% colnames(X)[keep]) return(list(error = "resistance term not estimable"))
  X <- X[, keep, drop = FALSE]
  y <- md$death

  fit <- .mort_logit_fit(X, y, firth = firth)
  if (is.null(fit)) return(list(error = "model did not converge"))
  b <- fit$coefficients
  mu <- fit$fitted
  meat <- rowsum(X * (y - mu), md$.cluster)
  G <- nrow(meat)
  V <- fit$bread %*% crossprod(meat) %*% fit$bread * (if (G > 1L) G / (G - 1L) else 1)
  dimnames(V) <- list(colnames(X), colnames(X))
  se_r <- sqrt(V["R", "R"])
  z <- stats::qnorm(1 - alpha)

  rx_p <- NA_real_
  if (use_hospital && length(hosp_levels) > 1L) {
    f0 <- tryCatch(suppressWarnings(stats::glm(form, data = md, family = stats::binomial())),
                   error = function(e) NULL)
    f1 <- tryCatch(suppressWarnings(stats::glm(stats::update(form, . ~ . + R:.hosp_f), data = md,
                                               family = stats::binomial())),
                   error = function(e) NULL)
    if (!is.null(f0) && !is.null(f1)) {
      rx_p <- tryCatch(stats::anova(f0, f1, test = "LRT")[["Pr(>Chi)"]][2L], error = function(e) NA_real_)
    }
  }

  is_r <- md$R == 1L
  hosp_sel <- function(rows_r, rows_h) {
    i <- rows_h & rows_r
    if (!any(i)) list(rows = rows_h, fallback = TRUE) else list(rows = i, fallback = FALSE)
  }
  net <- .mort_gcomp(X, b, is_r)
  per_h <- lapply(hosp_levels, function(h) {
    sel <- hosp_sel(is_r, md$.hosp == h)
    c(.mort_gcomp(X, b, sel$rows), fallback = sel$fallback)
  })
  names(per_h) <- hosp_levels

  ci <- function(est, lo, hi) c(est = est, lower = lo, upper = hi)
  na_set <- function(g) list(
    p_R = ci(g$p_R, NA_real_, NA_real_), p_S = ci(g$p_S, NA_real_, NA_real_),
    RR = ci(g$p_R / g$p_S, NA_real_, NA_real_), RD = ci(g$p_R - g$p_S, NA_real_, NA_real_)
  )
  logit_ci <- function(p, g) {
    se <- sqrt(drop(g %*% V %*% g)) / (p * (1 - p))
    ci(p, stats::plogis(stats::qlogis(p) - z * se), stats::plogis(stats::qlogis(p) + z * se))
  }
  delta_set <- function(g) {
    gl <- g$g1 / g$p_R - g$g0 / g$p_S
    se_l <- sqrt(drop(gl %*% V %*% gl))
    gd <- g$g1 - g$g0
    se_d <- sqrt(drop(gd %*% V %*% gd))
    rr <- g$p_R / g$p_S
    list(
      p_R = logit_ci(g$p_R, g$g1), p_S = logit_ci(g$p_S, g$g0),
      RR = ci(rr, exp(log(rr) - z * se_l), exp(log(rr) + z * se_l)),
      RD = ci(g$p_R - g$p_S, g$p_R - g$p_S - z * se_d, g$p_R - g$p_S + z * se_d)
    )
  }
  or_est <- exp(b[["R"]])
  or_ci <- ci(or_est, NA_real_, NA_real_)
  net_ci <- na_set(net)
  h_ci <- lapply(per_h, na_set)
  draws <- NULL
  n_boot_ok <- NA_integer_

  if (ci_method == "delta") {
    or_ci <- ci(or_est, exp(b[["R"]] - z * se_r), exp(b[["R"]] + z * se_r))
    net_ci <- delta_set(net)
    h_ci <- lapply(per_h, delta_set)
  } else if (ci_method == "bootstrap") {
    cl_rows <- split(seq_len(nrow(md)), md$.cluster)
    cl_hosp <- vapply(cl_rows, function(i) md$.hosp[i[1L]], character(1))
    by_h <- split(names(cl_rows), cl_hosp)
    b_or <- rep(NA_real_, n_boot)
    b_net <- matrix(NA_real_, n_boot, 2L)
    b_r <- b_s <- matrix(NA_real_, n_boot, length(hosp_levels), dimnames = list(NULL, hosp_levels))
    for (k in seq_len(n_boot)) {
      ids <- unlist(lapply(by_h, function(p) p[sample.int(length(p), length(p), replace = TRUE)]), use.names = FALSE)
      rows <- unlist(cl_rows[ids], use.names = FALSE)
      Xk <- X[rows, , drop = FALSE]
      # a rare level (e.g. a sex category) can be absent from a resample:
      # fit without the aliased columns, whose coefficients are then 0
      qk <- qr(Xk)
      kk <- if (qk$rank < ncol(Xk)) sort(qk$pivot[seq_len(qk$rank)]) else seq_len(ncol(Xk))
      if (!"R" %in% colnames(Xk)[kk]) next
      fk <- .mort_logit_fit(Xk[, kk, drop = FALSE], y[rows], firth = firth, start = b[kk])
      if (is.null(fk)) next
      bb <- stats::setNames(rep(0, ncol(Xk)), colnames(Xk))
      bb[kk] <- fk$coefficients
      rk <- md$R[rows] == 1L; hk <- md$.hosp[rows]
      if (!any(rk)) next
      g <- .mort_gcomp(Xk, bb, rk)
      b_or[k] <- exp(bb[["R"]]); b_net[k, ] <- c(g$p_R, g$p_S)
      for (h in hosp_levels) {
        sel <- hosp_sel(rk, hk == h)
        if (!any(sel$rows)) next
        gh <- .mort_gcomp(Xk, bb, sel$rows)
        b_r[k, h] <- gh$p_R; b_s[k, h] <- gh$p_S
      }
    }
    ok <- !is.na(b_or)
    n_boot_ok <- sum(ok)
    if (n_boot_ok < 2L) return(list(error = "bootstrap failed"))
    q <- function(x) unname(stats::quantile(x, c(alpha, 1 - alpha), na.rm = TRUE))
    qci <- function(est, x) { qq <- q(x); ci(est, qq[1L], qq[2L]) }
    or_ci <- qci(or_est, b_or)
    boot_set <- function(g, pr, ps) list(
      p_R = qci(g$p_R, pr), p_S = qci(g$p_S, ps),
      RR = qci(g$p_R / g$p_S, pr / ps), RD = qci(g$p_R - g$p_S, pr - ps)
    )
    net_ci <- boot_set(net, b_net[, 1L], b_net[, 2L])
    h_ci <- lapply(hosp_levels, function(h) boot_set(per_h[[h]], b_r[, h], b_s[, h]))
    names(h_ci) <- hosp_levels
    if (return_draws) {
      draws <- list(
        OR_death = b_or[ok],
        p_R = b_r[ok, , drop = FALSE], p_S = b_s[ok, , drop = FALSE],
        RR_death = b_r[ok, , drop = FALSE] / b_s[ok, , drop = FALSE],
        p_R_all = b_net[ok, 1L], p_S_all = b_net[ok, 2L],
        RR_death_all = b_net[ok, 1L] / b_net[ok, 2L]
      )
    }
  }

  rate <- function(x) if (length(x)) mean(x) else NA_real_
  rr <- data.frame(
    n_admissions = nrow(md), n_resistant = sum(is_r), n_susceptible = sum(!is_r),
    n_deaths = sum(y), n_hospitals = length(hosp_levels),
    deaths_resistant = sum(y[is_r]), deaths_susceptible = sum(y[!is_r]),
    death_rate_resistant = rate(y[is_r]), death_rate_susceptible = rate(y[!is_r]),
    OR_death = or_est, OR_lower = or_ci[["lower"]], OR_upper = or_ci[["upper"]],
    beta_logit = b[["R"]], se_logit_cluster = se_r,
    p_R = net$p_R, p_R_lower = net_ci$p_R[["lower"]], p_R_upper = net_ci$p_R[["upper"]],
    p_S = net$p_S, p_S_lower = net_ci$p_S[["lower"]], p_S_upper = net_ci$p_S[["upper"]],
    RR_death = net$p_R / net$p_S, RR_death_lower = net_ci$RR[["lower"]], RR_death_upper = net_ci$RR[["upper"]],
    risk_difference = net$p_R - net$p_S, RD_lower = net_ci$RD[["lower"]], RD_upper = net_ci$RD[["upper"]],
    RxHospital_p = rx_p,
    covariates = paste(setdiff(terms, c("R", ".hosp_f")), collapse = ", "),
    reference_hospital = ref, n_boot_ok = n_boot_ok,
    stringsAsFactors = FALSE
  )
  hospital <- do.call(rbind, lapply(hosp_levels, function(h) {
    i <- md$.hosp == h; g <- per_h[[h]]; cc <- h_ci[[h]]
    n_r <- sum(i & is_r); n_s <- sum(i & !is_r)
    data.frame(
      hospital = h, n_admissions = sum(i), n_resistant = n_r, n_susceptible = n_s,
      n_deaths = sum(y[i]), deaths_resistant = sum(y[i & is_r]), deaths_susceptible = sum(y[i & !is_r]),
      obs_rate_R = rate(y[i & is_r]), obs_rate_S = rate(y[i & !is_r]),
      pred_rate_R = rate(mu[i & is_r]), pred_rate_S = rate(mu[i & !is_r]),
      p_R = g$p_R, p_R_lower = cc$p_R[["lower"]], p_R_upper = cc$p_R[["upper"]],
      p_S = g$p_S, p_S_lower = cc$p_S[["lower"]], p_S_upper = cc$p_S[["upper"]],
      RR_death = g$p_R / g$p_S, RR_death_lower = cc$RR[["lower"]], RR_death_upper = cc$RR[["upper"]],
      risk_difference = g$p_R - g$p_S, RD_lower = cc$RD[["lower"]], RD_upper = cc$RD[["upper"]],
      low_support = n_r < flag_min || n_s < flag_min,
      zero_deaths = sum(y[i]) == 0, all_deaths = sum(y[i]) == sum(i),
      fallback_all_admissions = isTRUE(g$fallback),
      stringsAsFactors = FALSE
    )
  }))
  list(rr = rr, hospital = hospital, draws = draws)
}


# daly_assign_mortality_rr_to_profiles
#' Assign the Relative Risk of Death to Resistance Profiles
#'
#' Gives each resistance profile the relative risk of death of its dominant
#' class (the max rule): among the classes the profile is resistant to, the
#' one with the highest \code{RR_death} in the profile's own hospital. The
#' all-susceptible profile has \code{RR_death_profile = 1}.
#'
#' Profiles are the strings of R/S letters of a burden table (one row per
#' hospital x pathogen x profile), whose letters follow the class order in
#' \code{classes_col} (or \code{class_order}). Class names are matched to the
#' mortality results ignoring case and punctuation, and pathogens ignoring
#' case and spacing.
#'
#' @section Hospital-specific RR:
#' Because the mortality model shares the odds ratio, not the risk ratio,
#' \code{RR_death} differs between hospitals, so the dominant class of the
#' same profile can differ between hospitals. A profile row whose hospital
#' has no estimate for a class (e.g. the burden table's all-hospital
#' \code{"ALL"} rows, or a hospital outside the model) takes the all-hospital
#' estimate from \code{mort_fit$rr} (\code{mort_level = "network"}). A
#' resistant class with no estimate at all takes \code{fallback_rr}
#' (\code{mort_level = "fallback"}). Ties go to the first class in class
#' order.
#'
#' @param profiles Data frame of profile strings, one row per (hospital x)
#'   pathogen x profile, e.g. \code{burden_profile_estimates_by_hospital.csv}.
#' @param mort_fit The list returned by \code{daly_fit_mortality_rr()}.
#' @param pathogen_col Character. Pathogen column of \code{profiles}.
#' @param profile_col Character. Profile-string column. Default
#'   \code{"profile"}.
#' @param probability_col Character. Profile probability (R') column; copied
#'   to \code{probability}. Default \code{"mean"}.
#' @param hospital_col Character or \code{NULL}. Hospital column; \code{NULL}
#'   or absent uses the all-hospital estimates. Copied to \code{hospital}.
#' @param classes_col Character. Column holding the class order as one
#'   \code{;}-separated string. Default \code{"classes"}.
#' @param class_order \code{NULL}, a character vector or a named list of
#'   character vectors (one per pathogen); overrides \code{classes_col}.
#' @param fallback_rr Numeric. RR for a resistant class with no estimate.
#'   Default 1.
#'
#' @return Named list (one data frame per pathogen): the profile rows with
#'   \code{probability}, \code{hospital}, \code{dominant_class},
#'   \code{RR_death_profile} with \code{RR_death_lower_profile} /
#'   \code{RR_death_upper_profile}, \code{p_R_profile}, \code{p_S_profile}
#'   (risks of the dominant class) and \code{mort_level}.
#' @seealso \code{\link{daly_fit_mortality_rr}}, \code{\link{daly_calc_paf_mortality}}
#' @export
daly_assign_mortality_rr_to_profiles <- function(
  profiles,
  mort_fit,
  pathogen_col = "pathogen",
  profile_col = "profile",
  probability_col = "mean",
  hospital_col = "hospital",
  classes_col = "classes",
  class_order = NULL,
  fallback_rr = 1
) {
  if (!is.list(mort_fit) || !all(c("rr", "hospital") %in% names(mort_fit))) {
    stop("mort_fit must be the list returned by daly_fit_mortality_rr().")
  }
  prof <- as.data.frame(profiles, stringsAsFactors = FALSE)
  miss <- setdiff(c(pathogen_col, profile_col, probability_col), names(prof))
  if (length(miss)) stop(sprintf("Column(s) not found in profiles: %s", paste(miss, collapse = ", ")))
  has_classes <- !is.null(classes_col) && classes_col %in% names(prof)
  if (is.null(class_order) && !has_classes) {
    stop("The class of each profile letter is unknown: supply class_order or a '", classes_col, "' column.")
  }
  has_hosp <- !is.null(hospital_col) && hospital_col %in% names(prof)
  prof$probability <- as.numeric(prof[[probability_col]])
  prof$hospital <- if (has_hosp) as.character(prof[[hospital_col]]) else NA_character_

  ht <- as.data.frame(mort_fit$hospital)
  rt <- as.data.frame(mort_fit$rr)
  key <- function(p, c, h) paste(.name_key(p), .class_key(c), ifelse(is.na(h), "", h), sep = "\r")
  h_key <- key(ht$pathogen, ht$antibiotic_class, ht$hospital)
  r_key <- key(rt$pathogen, rt$antibiotic_class, if ("hospital" %in% names(rt)) rt$hospital else NA_character_)
  r_key_net <- key(rt$pathogen, rt$antibiotic_class, NA_character_)
  # one estimate (RR, lower, upper, p_R, p_S, level) for pathogen x class x hospital
  lookup <- function(p, c, h) {
    i <- if (!is.na(h)) match(key(p, c, h), h_key) else NA_integer_
    if (!is.na(i)) {
      return(list(rr = ht$RR_death[i], lo = ht$RR_death_lower[i], hi = ht$RR_death_upper[i],
                  pr = ht$p_R[i], ps = ht$p_S[i], level = "hospital"))
    }
    j <- if (!is.na(h)) match(key(p, c, h), r_key) else NA_integer_
    if (is.na(j)) j <- match(key(p, c, NA_character_), r_key_net)
    if (!is.na(j)) {
      return(list(rr = rt$RR_death[j], lo = rt$RR_death_lower[j], hi = rt$RR_death_upper[j],
                  pr = rt$p_R[j], ps = rt$p_S[j], level = "network"))
    }
    list(rr = fallback_rr, lo = NA_real_, hi = NA_real_, pr = NA_real_, ps = NA_real_, level = "fallback")
  }

  out <- list()
  n_ties <- 0L; n_net <- 0L; n_fb <- 0L
  for (path in unique(as.character(prof[[pathogen_col]]))) {
    df <- prof[as.character(prof[[pathogen_col]]) == path, , drop = FALSE]
    order_p <- .profile_class_order(df, path, class_order, if (has_classes) classes_col else NULL)
    n <- nrow(df)
    rr_p <- lo_p <- hi_p <- pr_p <- ps_p <- rep(NA_real_, n)
    dom <- character(n); lvl <- rep(NA_character_, n)
    for (i in seq_len(n)) {
      letters_i <- strsplit(toupper(trimws(df[[profile_col]][i])), "")[[1]]
      if (length(letters_i) != length(order_p) || !all(letters_i %in% c("R", "S"))) {
        stop(sprintf("Profile '%s' for '%s' does not match the class order (%d classes).",
                     df[[profile_col]][i], path, length(order_p)))
      }
      res_cls <- order_p[letters_i == "R"]
      if (!length(res_cls)) {
        rr_p[i] <- 1; lo_p[i] <- 1; hi_p[i] <- 1; dom[i] <- "all_susceptible"
        next
      }
      est <- lapply(res_cls, function(cc) lookup(path, cc, df$hospital[i]))
      rrs <- vapply(est, function(e) e$rr, numeric(1))
      rrs[is.na(rrs)] <- fallback_rr
      j <- which.max(rrs) # ties: first in class order
      if (sum(rrs == rrs[j]) > 1L) n_ties <- n_ties + 1L
      e <- est[[j]]
      rr_p[i] <- rrs[j]; lo_p[i] <- e$lo; hi_p[i] <- e$hi
      pr_p[i] <- e$pr; ps_p[i] <- e$ps; dom[i] <- res_cls[j]; lvl[i] <- e$level
      if (e$level == "network" && !is.na(df$hospital[i])) n_net <- n_net + 1L
      if (e$level == "fallback") n_fb <- n_fb + 1L
    }
    df$dominant_class <- dom
    df$RR_death_profile <- rr_p
    df$RR_death_lower_profile <- lo_p
    df$RR_death_upper_profile <- hi_p
    df$p_R_profile <- pr_p
    df$p_S_profile <- ps_p
    df$mort_level <- lvl
    out[[path]] <- df
    message(sprintf(
      "'%s': relative risk of death assigned to %d profile row(s) across %d hospital(s).",
      path, n, length(unique(df$hospital))
    ))
  }
  if (n_ties > 0L) {
    message(sprintf("%d profile row(s) had tied maximum RR; the first class in class order was used.", n_ties))
  }
  if (n_net > 0L) {
    message(sprintf(
      "%d profile row(s) took the all-hospital RR for their dominant class (mort_level = 'network').", n_net
    ))
  }
  if (n_fb > 0L) {
    warning(sprintf(
      "%d profile row(s) have a dominant class with no mortality estimate; RR = %s used (mort_level = 'fallback').",
      n_fb, format(fallback_rr)
    ), call. = FALSE)
  }
  out
}
