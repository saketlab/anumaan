# daly_yll.R
# YLL (Years of Life Lost) calculation functions for AMR burden estimation

daly_load_life_expectancy <- function(le_path) {
  if (!nzchar(le_path) || !file.exists(le_path)) {
    stop(sprintf("Life expectancy file not found: %s", le_path))
  }

  raw <- if (grepl("\\.csv$", le_path, ignore.case = TRUE)) {
    utils::read.csv(le_path, header = FALSE, colClasses = "character")
  } else {
    readxl::read_excel(le_path, col_names = FALSE, .name_repair = "minimal")
  }

  # Table layout (1-indexed rows) for life_expectancy_all.csv / .xlsx:
  #   Row  1       : title  ("LIFE EXPECTANCY 2019-2023 INDIA")
  #   Row  2       : header (Age category, India, state names ...)
  #   Rows  3 - 21 : Combined, 19 age bins
  #   Row  22      : "Male" section header
  #   Rows 23 - 41 : Male, 19 age bins
  #   Row  42      : "Female" section header
  #   Rows 43 - 61 : Female, 19 age bins
  # India life expectancy is always in column 2.

  age_bins <- c(
    "0-1", "1-5", "5-10", "10-15", "15-20", "20-25", "25-30",
    "30-35", "35-40", "40-45", "45-50", "50-55", "55-60",
    "60-65", "65-70", "70-75", "75-80", "80-85", "85+"
  )

  india_col <- 2L
  parse_le <- function(rows) suppressWarnings(as.numeric(raw[[india_col]][rows]))

  rbind(
    data.frame(
      sex = "Combined", age_bin = age_bins,
      life_expectancy = parse_le(3:21), stringsAsFactors = FALSE
    ),
    data.frame(
      sex = "Male", age_bin = age_bins,
      life_expectancy = parse_le(23:41), stringsAsFactors = FALSE
    ),
    data.frame(
      sex = "Female", age_bin = age_bins,
      life_expectancy = parse_le(43:61), stringsAsFactors = FALSE
    )
  )
}


# Baseline YLL by syndrome and hospital
#' Calculate the Baseline YLL by Syndrome and Hospital
#'
#' Computes the years of life lost from the deaths of each infectious
#' syndrome L at each hospital h, before any pathogen or resistance split:
#'
#' \deqn{D^x_{h,L} = D_{h,L} \times \hat p_{h,L,x}, \qquad
#'   \text{base\_YLL}_{h,L} = \sum_x D^x_{h,L}\, e^*_x}
#'
#' where \eqn{D_{h,L}} is the number of fatal admissions
#' (\code{daly_count_fatal_cases()}), \eqn{\hat p_{h,L,x}} the observed
#' proportion of those deaths in age bin x (among deaths with a known age
#' bin), and \eqn{e^*_x} the life expectancy at age bin x. With
#' \code{by_sex = TRUE} the strata are age bin x sex and the sex-specific life
#' expectancy is used; deaths of another or unknown sex use the combined
#' life expectancy.
#'
#' Because \eqn{D_{h,L}} and \eqn{\hat p} come from the same deaths,
#' \eqn{D^x_{h,L}} equals the observed deaths in bin x; deaths with a missing
#' age bin are spread over the bins in proportion (\code{n_age_missing}
#' reports how many) instead of being dropped.
#'
#' @param data Data frame with one or more rows per admission.
#' @param syndrome_col Character. Syndrome column.
#' @param syndrome_name Character vector or \code{NULL}. Syndrome(s) to
#'   include (matched ignoring case and spacing); \code{NULL} = all.
#' @param admission_col Character. Admission identifier column.
#' @param outcome_col Character. Final outcome column.
#' @param death_value Character. Value of \code{outcome_col} marking a death.
#'   Default \code{"Death"}.
#' @param age_bin_col Character. Column of age bins in the life table's
#'   labels (\code{"0-1"}, \code{"1-5"}, \code{"5-10"}, ..., \code{"85+"});
#'   recode others with \code{age_bin_map}.
#' @param facility_col Character or \code{NULL}. Hospital column; \code{NULL}
#'   pools all records.
#' @param sex_col Character or \code{NULL}. Sex column (needed for
#'   \code{by_sex = TRUE}).
#' @param by_sex Logical. Stratify by sex and use sex-specific life
#'   expectancy. Default \code{FALSE}.
#' @param male_value,female_value Character. Values of \code{sex_col} for
#'   males and females.
#' @param le_path Character. Life table file (default: the bundled India
#'   table).
#' @param age_bin_map Named character vector recoding age-bin labels to the
#'   life table's. Default \code{c("<1" = "0-1")}.
#'
#' @return A list:
#' \describe{
#'   \item{\code{total}}{One row per (hospital x) syndrome: \code{D_h_L},
#'     \code{n_age_missing} (deaths without an age bin, spread over the bins)
#'     and \code{base_YLL_h_L}.}
#'   \item{\code{by_age}}{One row per (hospital x) syndrome x age bin:
#'     \code{n_observed}, \code{p_hat}, \code{D_x}, \code{e_x} (life
#'     expectancy; with \code{by_sex}, the death-weighted mean over sexes)
#'     and \code{base_YLL}. Sums to \code{total}.}
#'   \item{\code{by_sex}}{With \code{by_sex = TRUE}: one row per (hospital x)
#'     syndrome x sex: \code{n_observed}, \code{D_s}, \code{base_YLL}. Sums to
#'     \code{total}.}
#'   \item{\code{by_age_sex}}{With \code{by_sex = TRUE}: the age bin x sex
#'     cells the totals are built from.}
#' }
#' @seealso \code{\link{daly_count_fatal_cases}}
#' @export
#' @examples
#' d <- data.frame(
#'   readmission_id = sprintf("A%d", 1:5), hospital = "H1",
#'   syndrome = "BSI", outcome = c("Death", "Death", "Death", "Discharged", "Death"),
#'   age_bin = c("40-45", "60-65", "60-65", "20-25", NA),
#'   sex = c("Male", "Female", "Male", "Male", "Female")
#' )
#' daly_calc_base_yll(d, "syndrome", NULL, "readmission_id", "outcome",
#'   age_bin_col = "age_bin", facility_col = "hospital"
#' )$total
daly_calc_base_yll <- function(data,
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
                               age_bin_map = c("<1" = "0-1")) {
  if (by_sex && is.null(sex_col)) stop("sex_col must be supplied when by_sex = TRUE.")
  required_cols <- c(syndrome_col, admission_col, outcome_col, age_bin_col, facility_col, sex_col)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf("Missing column(s) in data: %s", paste(missing_cols, collapse = ", ")))
  }

  # D_h,L: the same count as daly_count_fatal_cases()
  D <- daly_count_fatal_cases(
    data, syndrome_col, syndrome_name, admission_col, outcome_col,
    death_value = death_value, facility_col = facility_col
  )
  if (!nrow(D)) return(list(total = data.frame(), by_age = data.frame()))

  le <- daly_load_life_expectancy(le_path)
  bins <- unique(le$age_bin)

  # one row per fatal admission x syndrome: its age bin and sex
  df <- data[.name_key(data[[outcome_col]]) %in% .name_key(death_value) & !is.na(data[[outcome_col]]), , drop = FALSE]
  df <- df[!is.na(df[[syndrome_col]]) & trimws(as.character(df[[syndrome_col]])) != "", , drop = FALSE]
  if (!is.null(syndrome_name)) df <- df[.name_key(df[[syndrome_col]]) %in% .name_key(syndrome_name), , drop = FALSE]
  ab <- trimws(as.character(df[[age_bin_col]]))
  if (length(age_bin_map)) {
    hit <- ab %in% names(age_bin_map)
    ab[hit] <- unname(age_bin_map[ab[hit]])
  }
  ab[is.na(ab) | ab == ""] <- NA_character_
  unknown <- setdiff(unique(ab[!is.na(ab)]), bins)
  if (length(unknown)) {
    warning(sprintf(
      "Age bin(s) not in the life table, treated as missing: %s. Use age_bin_map to recode them.",
      paste(unknown, collapse = ", ")
    ), call. = FALSE)
    ab[ab %in% unknown] <- NA_character_
  }
  sx <- if (by_sex) {
    s <- trimws(as.character(df[[sex_col]]))
    ifelse(!is.na(s) & s == male_value, "Male", ifelse(!is.na(s) & s == female_value, "Female", "Combined"))
  } else {
    rep("Combined", nrow(df))
  }
  adm <- data.frame(
    .hosp = if (!is.null(facility_col)) as.character(df[[facility_col]]) else NA_character_,
    .syn_key = .name_key(df[[syndrome_col]]),
    .id = as.character(df[[admission_col]]),
    age_bin = ab, sex = sx, stringsAsFactors = FALSE
  )
  # an admission's age bin / sex: its first non-missing value
  adm <- adm[order(adm$.hosp, adm$.syn_key, adm$.id, is.na(adm$age_bin)), , drop = FALSE]
  adm <- adm[!duplicated(adm[, c(".hosp", ".syn_key", ".id")]), , drop = FALSE]

  D$.hosp <- if (!is.null(facility_col)) as.character(D[[facility_col]]) else NA_character_
  D$.syn_key <- .name_key(D[[syndrome_col]])
  gkey <- function(h, s) paste(h, s, sep = "\r")
  D$.g <- gkey(D$.hosp, D$.syn_key)
  adm$.g <- gkey(adm$.hosp, adm$.syn_key)

  known <- adm[!is.na(adm$age_bin), , drop = FALSE]
  cells <- stats::aggregate(list(n_observed = rep(1L, nrow(known))),
                            by = list(.g = known$.g, age_bin = known$age_bin, sex = known$sex), FUN = sum)
  n_known <- tapply(cells$n_observed, cells$.g, sum)
  n_miss <- tapply(is.na(adm$age_bin), adm$.g, sum)
  cells$p_hat <- cells$n_observed / as.numeric(n_known[cells$.g])
  cells$D_x <- D$D_h_L[match(cells$.g, D$.g)] * cells$p_hat
  cells$e_x <- le$life_expectancy[match(paste(cells$sex, cells$age_bin), paste(le$sex, le$age_bin))]
  cells$base_YLL <- cells$D_x * cells$e_x

  no_age <- setdiff(D$.g, names(n_known))
  if (length(no_age)) {
    warning(sprintf(
      "%d hospital x syndrome group(s) have no death with a known age bin; base YLL is NA for them.",
      length(no_age)
    ), call. = FALSE)
  }

  # labels back on
  lab <- D[, c(".g", facility_col, syndrome_col), drop = FALSE]
  add_lab <- function(x) {
    out <- merge(lab, x, by = ".g", sort = FALSE)
    out$.g <- NULL
    out
  }
  bin_order <- function(x) match(x, bins)

  total <- data.frame(
    .g = D$.g, D_h_L = D$D_h_L,
    n_age_missing = as.integer(ifelse(is.na(n_miss[D$.g]), 0L, n_miss[D$.g])),
    base_YLL_h_L = vapply(D$.g, function(g) {
      if (g %in% no_age) NA_real_ else sum(cells$base_YLL[cells$.g == g])
    }, numeric(1)),
    stringsAsFactors = FALSE
  )
  total <- add_lab(total)

  by_age <- stats::aggregate(cells[, c("n_observed", "p_hat", "D_x", "base_YLL")],
                             by = list(.g = cells$.g, age_bin = cells$age_bin), FUN = sum)
  by_age$e_x <- by_age$base_YLL / by_age$D_x
  by_age <- add_lab(by_age[order(by_age$.g, bin_order(by_age$age_bin)),
                           c(".g", "age_bin", "n_observed", "p_hat", "D_x", "e_x", "base_YLL")])

  out <- list(total = total, by_age = by_age)
  if (by_sex) {
    bs <- stats::aggregate(cells[, c("n_observed", "D_x", "base_YLL")],
                           by = list(.g = cells$.g, sex = cells$sex), FUN = sum)
    names(bs)[names(bs) == "D_x"] <- "D_s"
    out$by_sex <- add_lab(bs[order(bs$.g, bs$sex), , drop = FALSE])
    out$by_age_sex <- add_lab(cells[order(cells$.g, bin_order(cells$age_bin), cells$sex),
                                    c(".g", "age_bin", "sex", "n_observed", "p_hat", "D_x", "e_x", "base_YLL")])
  }
  for (k in names(out)) rownames(out[[k]]) <- NULL

  message(sprintf(
    "Baseline YLL: %d death(s), %d without an age bin (spread over the bins); total base YLL = %.1f%s.",
    sum(total$D_h_L), sum(total$n_age_missing), sum(total$base_YLL_h_L, na.rm = TRUE),
    if (by_sex) " (sex-specific life expectancy)" else ""
  ))
  out
}


# Direct YLL equations (associated / attributable)
#
# Shared machinery behind daly_calc_yll_associated() and
# daly_calc_yll_attributable(); both public functions are thin wrappers so the
# two equations cannot drift out of sync.
.daly_yll_direct <- function(
  mode,
  profiles_with_rr,
  P_Lk_fatal_tbl,
  pathogen_col,
  plk_col,
  base_yll_col,
  facility_col,
  probability_col,
  dominant_class_col,
  rr_col,
  out_col,
  mort_draws = NULL,
  profile_draws = NULL,
  conf_level = 0.95,
  by_profile = FALSE,
  return_draws = FALSE
) {
  if (!is.list(profiles_with_rr) || is.data.frame(profiles_with_rr)) {
    stop("profiles_with_rr must be the named list returned by daly_assign_mortality_rr_to_profiles().")
  }
  if (!is.data.frame(P_Lk_fatal_tbl)) {
    stop("P_Lk_fatal_tbl must be a data frame with one row per (hospital x) syndrome x pathogen.")
  }
  miss <- setdiff(c(pathogen_col, plk_col, base_yll_col), names(P_Lk_fatal_tbl))
  if (length(miss)) {
    stop(sprintf(
      paste0("Column(s) not found in P_Lk_fatal_tbl: %s. Join base_YLL_h_L (daly_calc_base_yll()) ",
             "onto the facility_level element of daly_calc_pathogen_fraction_fatal() by hospital and syndrome."),
      paste(miss, collapse = ", ")
    ))
  }
  frac_col <- if (mode == "associated") "Fraction_assoc" else "MortPAF"
  has_facility_col <- !is.null(facility_col) && facility_col %in% names(P_Lk_fatal_tbl)
  n_row <- nrow(P_Lk_fatal_tbl)
  alpha <- (1 - conf_level) / 2

  pd_split <- NULL
  if (!is.null(mort_draws) && !is.null(profile_draws)) {
    pd_hosp <- if ("hospital" %in% names(profile_draws)) as.character(profile_draws$hospital) else ""
    pd_split <- split(seq_len(nrow(profile_draws)),
                      paste(.name_key(profile_draws$pathogen), pd_hosp, sep = "\r"))
  }

  # Fraction (point and draws) per pathogen x hospital, cached: the same for
  # every syndrome of that pathogen and hospital.
  cache <- list()
  n_unmatched_pathogen <- 0L; n_unmatched_hospital <- 0L
  frac_of <- function(path, hosp) {
    key <- paste(.name_key(path), if (is.na(hosp)) "" else hosp, sep = "\r")
    if (!is.null(cache[[key]])) return(cache[[key]])
    hit <- which(.name_key(names(profiles_with_rr)) == .name_key(path))
    prof <- if (length(hit)) profiles_with_rr[[hit[1L]]] else NULL
    res <- NULL
    if (is.null(prof)) {
      res <- list(status = "no pathogen")
    } else {
      if ("hospital" %in% names(prof) && any(!is.na(prof$hospital))) {
        if (is.na(hosp)) {
          stop("profiles_with_rr has hospital-specific profiles: supply facility_col naming the hospital column of P_Lk_fatal_tbl.")
        }
        prof <- prof[!is.na(prof$hospital) & prof$hospital == hosp, , drop = FALSE]
      }
      if (!nrow(prof)) {
        res <- list(status = "no hospital")
      } else {
        need <- setdiff(c(probability_col, dominant_class_col, rr_col), names(prof))
        if (length(need)) {
          stop(sprintf("Column(s) not found in profiles_with_rr[['%s']]: %s.", path, paste(need, collapse = ", ")))
        }
        res <- .yll_fraction(mode, prof, path, hosp, probability_col, dominant_class_col, rr_col,
                             mort_draws, if (!is.null(pd_split)) {
                               idx <- pd_split[[key]]
                               if (!is.null(idx)) profile_draws[idx, , drop = FALSE] else NULL
                             } else NULL)
        res$status <- "ok"
      }
    }
    cache[[key]] <<- res
    res
  }

  frac <- rep(NA_real_, n_row)
  fr <- vector("list", n_row)
  for (i in seq_len(n_row)) {
    path <- as.character(P_Lk_fatal_tbl[[pathogen_col]][i])
    hosp <- if (has_facility_col) as.character(P_Lk_fatal_tbl[[facility_col]][i]) else NA_character_
    r <- frac_of(path, hosp)
    if (r$status == "no pathogen") { n_unmatched_pathogen <- n_unmatched_pathogen + 1L; next }
    if (r$status == "no hospital") { n_unmatched_hospital <- n_unmatched_hospital + 1L; next }
    frac[i] <- r$point
    fr[[i]] <- r
  }
  if (n_unmatched_pathogen > 0L) {
    warning(sprintf("%d row(s) in P_Lk_fatal_tbl had no matching entry in profiles_with_rr; %s set to NA.",
                    n_unmatched_pathogen, out_col), call. = FALSE)
  }
  if (n_unmatched_hospital > 0L) {
    warning(sprintf("%d row(s) in P_Lk_fatal_tbl had no profiles for their hospital; %s set to NA.",
                    n_unmatched_hospital, out_col), call. = FALSE)
  }

  out <- P_Lk_fatal_tbl
  out$YLL_k <- out[[base_yll_col]] * out[[plk_col]]
  out[[frac_col]] <- frac
  out[[out_col]] <- out$YLL_k * frac
  draw_mat <- NULL
  if (!is.null(mort_draws)) {
    lo <- hi <- rep(NA_real_, n_row); nd <- rep(0L, n_row); src <- rep(NA_character_, n_row)
    if (return_draws) {
      nb <- max(c(0L, vapply(fr, function(r) if (is.null(r)) 0L else length(r$draws), integer(1))))
      draw_mat <- matrix(NA_real_, nrow = n_row, ncol = nb)
    }
    for (i in seq_len(n_row)) {
      r <- fr[[i]]
      if (is.null(r) || !length(r$draws)) next
      y <- out$YLL_k[i] * r$draws
      if (return_draws) draw_mat[i, seq_along(y)] <- y
      lo[i] <- stats::quantile(y, alpha, na.rm = TRUE, names = FALSE)
      hi[i] <- stats::quantile(y, 1 - alpha, na.rm = TRUE, names = FALSE)
      nd[i] <- length(r$draws); src[i] <- r$source
    }
    out[[paste0(out_col, "_lower")]] <- lo
    out[[paste0(out_col, "_upper")]] <- hi
    out$n_draws <- nd
    out$uncertainty_sources <- src
    n_rr_only <- sum(src == "RR only", na.rm = TRUE)
    if (n_rr_only > 0L) {
      message(sprintf(
        "%d row(s) have no profile draws: their intervals include RR uncertainty only (profile probabilities held at their point estimates).",
        n_rr_only
      ))
    }
  }
  rownames(out) <- NULL
  message(sprintf("%s computed: %d row(s), total %s = %.4f.", out_col, n_row, out_col,
                  sum(out[[out_col]], na.rm = TRUE)))

  # Per hospital x pathogen, summed over the rows (syndromes): the fraction is
  # the same for every syndrome, so the interval is (sum of YLL_k) x the
  # fraction's draws.
  grp <- c(if (has_facility_col) facility_col, pathogen_col)
  keys <- do.call(paste, c(lapply(grp, function(g) as.character(out[[g]])), sep = "\r"))
  first <- !duplicated(keys)
  by_pk <- out[first, grp, drop = FALSE]
  by_pk$base_YLL_x_P <- as.numeric(tapply(out$YLL_k, keys, sum, na.rm = TRUE)[keys[first]])
  by_pk[[frac_col]] <- frac[first]
  by_pk[[out_col]] <- by_pk$base_YLL_x_P * by_pk[[frac_col]]
  if (!is.null(mort_draws)) {
    lo <- hi <- rep(NA_real_, nrow(by_pk))
    for (j in seq_len(nrow(by_pk))) {
      r <- fr[[which(first)[j]]]
      if (is.null(r) || !length(r$draws)) next
      y <- by_pk$base_YLL_x_P[j] * r$draws
      lo[j] <- stats::quantile(y, alpha, na.rm = TRUE, names = FALSE)
      hi[j] <- stats::quantile(y, 1 - alpha, na.rm = TRUE, names = FALSE)
    }
    by_pk[[paste0(out_col, "_lower")]] <- lo
    by_pk[[paste0(out_col, "_upper")]] <- hi
    by_pk$uncertainty_sources <- out$uncertainty_sources[first]
  }
  rownames(by_pk) <- NULL
  res <- list(total = out, by_pathogen = by_pk)
  if (return_draws) {
    if (is.null(mort_draws)) warning("return_draws = TRUE needs mort_draws; no draws returned.", call. = FALSE)
    res$draws <- draw_mat
  }
  if (!by_profile) return(res)

  # Per resistant profile: rows sum to the row's total
  prof_list <- lapply(seq_len(n_row), function(i) {
    r <- fr[[i]]
    if (is.null(r) || is.null(r$per_profile)) return(NULL)
    pp <- r$per_profile
    pr <- data.frame(out[rep(i, nrow(pp)), c(names(P_Lk_fatal_tbl), "YLL_k"), drop = FALSE], pp,
                     stringsAsFactors = FALSE, check.names = FALSE)
    pr[[out_col]] <- pr$YLL_k * pp$share
    if (!is.null(mort_draws)) {
      lo <- hi <- rep(NA_real_, nrow(pp))
      if (!is.null(r$by_profile)) {
        y <- out$YLL_k[i] * r$by_profile
        lo <- apply(y, 2, stats::quantile, alpha, na.rm = TRUE, names = FALSE)
        hi <- apply(y, 2, stats::quantile, 1 - alpha, na.rm = TRUE, names = FALSE)
      }
      pr[[paste0(out_col, "_lower")]] <- lo
      pr[[paste0(out_col, "_upper")]] <- hi
      pr$uncertainty_sources <- r$source
    }
    pr
  })
  prof_tbl <- do.call(rbind, prof_list)
  if (is.null(prof_tbl)) prof_tbl <- data.frame()
  rownames(prof_tbl) <- NULL
  res$by_profile <- prof_tbl
  res
}

# Fraction of a pathogen's deaths associated with resistance
#   sum R' RR / ((1 - sum R') + sum R' RR)
# or attributable to it (MortPAF)
#   sum R' (RR - 1) / ((1 - sum R') + sum R' RR)
# (sums over resistant profiles), at the point estimates and per paired draw:
# mortality bootstrap draw b (RR of each profile's dominant class, held at its
# point-estimate assignment) with profile posterior draw b.
.yll_fraction <- function(mode, prof, path, hosp, probability_col, dominant_class_col,
                          rr_col, mort_draws, profile_draws) {
  pcol <- intersect(c("profile_delta", "profile"), names(prof))[1L]
  is_res <- !is.na(prof[[dominant_class_col]]) & prof[[dominant_class_col]] != "all_susceptible"
  resist <- prof[is_res, , drop = FALSE]
  p <- as.numeric(resist[[probability_col]]); rr <- as.numeric(resist[[rr_col]])
  den <- (1 - sum(p, na.rm = TRUE)) * 1 + sum(p * rr, na.rm = TRUE)
  num_vec <- if (mode == "associated") p * rr else p * (rr - 1)
  share <- num_vec / den
  per_profile <- if (nrow(resist)) {
    data.frame(
      profile = if (is.na(pcol)) as.character(seq_len(nrow(resist))) else as.character(resist[[pcol]]),
      dominant_class = as.character(resist[[dominant_class_col]]),
      R_prime = p, RR_death = rr, denominator = den, share = share,
      stringsAsFactors = FALSE
    )
  } else NULL
  out <- list(point = sum(share, na.rm = TRUE), per_profile = per_profile,
              draws = numeric(), by_profile = NULL, source = NA_character_)
  if (is.null(mort_draws) || !nrow(resist)) return(out)

  # RR draws of each dominant class: the hospital's column, or the
  # all-hospital draws for rows assigned at network level / without a hospital
  key_parts <- strsplit(names(mort_draws), " | ", fixed = TRUE)
  find <- function(cls) {
    for (k in seq_along(key_parts)) {
      kp <- key_parts[[k]]
      if (.name_key(kp[1L]) == .name_key(path) && .class_key(kp[2L]) == .class_key(cls) &&
        (length(kp) < 3L || (!is.na(hosp) && kp[3L] == hosp))) {
        return(mort_draws[[k]])
      }
    }
    NULL
  }
  level <- if ("mort_level" %in% names(resist)) as.character(resist$mort_level) else rep("hospital", nrow(resist))
  rr_draw <- lapply(seq_len(nrow(resist)), function(j) {
    d <- find(resist[[dominant_class_col]][j])
    if (is.null(d)) return(NULL)
    if (level[j] %in% c("hospital") && !is.na(hosp) && hosp %in% colnames(d$RR_death)) {
      return(d$RR_death[, hosp])
    }
    d$RR_death_all
  })
  if (any(vapply(rr_draw, is.null, logical(1)))) {
    warning(sprintf("'%s'%s: mortality draws missing for a dominant class; no interval computed.",
                    path, if (is.na(hosp)) "" else sprintf(" / %s", hosp)), call. = FALSE)
    return(out)
  }
  B <- min(lengths(rr_draw))
  src <- "RR only"
  P <- NULL
  if (!is.null(profile_draws) && nrow(profile_draws) > 0L && !is.na(pcol)) {
    draws_id <- sort(unique(profile_draws$draw))
    B <- min(B, length(draws_id))
    d_use <- draws_id[seq_len(B)]
    P <- matrix(NA_real_, nrow = B, ncol = nrow(resist))
    ri <- match(as.character(profile_draws$profile), as.character(resist[[pcol]]))
    bi <- match(profile_draws$draw, d_use)
    ok <- !is.na(ri) & !is.na(bi)
    P[cbind(bi[ok], ri[ok])] <- profile_draws$probability[ok]
    P[is.na(P)] <- 0
    src <- "RR + profile"
  }
  if (is.null(P)) P <- matrix(rep(p, each = B), nrow = B)
  RR <- matrix(vapply(rr_draw, function(x) x[seq_len(B)], numeric(B)), nrow = B)
  den_b <- (1 - rowSums(P)) + rowSums(P * RR)
  num_b <- if (mode == "associated") P * RR else P * (RR - 1)
  contrib <- num_b / den_b
  out$draws <- rowSums(contrib)
  out$by_profile <- contrib
  out$source <- src
  out
}

#' Compute YLL Associated with Resistance
#'
#' Years of life lost from deaths with a resistant infection, per hospital h,
#' syndrome L and pathogen k:
#'
#' \deqn{YLL^{assoc}_{h,L,k} = \text{base\_YLL}_{h,L} \times P_{h,L,k}
#'   \times \text{Fraction}^{assoc}_{h,k}, \qquad
#'   \text{Fraction}^{assoc}_{h,k} =
#'   \frac{\sum_\delta R'_{h,k,\delta}\, RR_{h,k,d^*(\delta)}}
#'        {(1 - \sum_\delta R'_{h,k,\delta}) \times 1 +
#'         \sum_\delta R'_{h,k,\delta}\, RR_{h,k,d^*(\delta)}}}
#'
#' with sums over the resistant profiles \eqn{\delta}. \code{base_YLL} comes
#' from \code{daly_calc_base_yll()}, \eqn{P_{h,L,k}} from
#' \code{daly_calc_pathogen_fraction_fatal()}, and \eqn{R'} and \eqn{RR} (the
#' relative risk of death of the profile's dominant class) from
#' \code{daly_assign_mortality_rr_to_profiles()}. Summed over syndromes,
#' \eqn{YLL_{h,k} = \sum_L \text{base\_YLL}_{h,L} P_{h,L,k}} times the
#' fraction (\code{by_pathogen}). Pathogen-specific YLL overlap when deaths
#' have several pathogens and must not be summed across pathogens.
#'
#' @section Intervals:
#' With \code{mort_draws} (the \code{draws} element of
#' \code{daly_fit_mortality_rr(..., ci_method = "bootstrap", return_draws =
#' TRUE)}) the fraction is recomputed for every bootstrap draw, with each
#' profile's dominant class held at its point-estimate assignment; with
#' \code{profile_draws} (columns \code{pathogen}, \code{hospital},
#' \code{profile}, \code{draw}, \code{probability}) the profile
#' probabilities of draw b are paired with mortality draw b. Percentile
#' intervals follow. Without \code{profile_draws}, profile probabilities are
#' held at their point estimates (\code{uncertainty_sources = "RR only"}).
#' \code{base_YLL} and \eqn{P} are observed counts and carry no uncertainty.
#'
#' @param profiles_with_rr Named list (one data frame per pathogen) from
#'   \code{daly_assign_mortality_rr_to_profiles()}.
#' @param P_Lk_fatal_tbl Data frame with one row per (hospital x) syndrome x
#'   pathogen holding \code{plk_col} and \code{base_yll_col}, e.g. the
#'   \code{facility_level} element of \code{daly_calc_pathogen_fraction_fatal()}
#'   joined with \code{base_YLL_h_L} from \code{daly_calc_base_yll()}.
#' @param pathogen_col Character. Pathogen column. Default \code{"pathogen"}.
#' @param plk_col Character. Fatal pathogen fraction column. Default
#'   \code{"P_Lk_fatal"}.
#' @param base_yll_col Character. Baseline YLL column. Default
#'   \code{"base_YLL_h_L"}.
#' @param facility_col Character or \code{NULL}. Hospital column of
#'   \code{P_Lk_fatal_tbl}; needed for hospital-specific profiles.
#' @param probability_col,dominant_class_col,rr_col Character. Profile
#'   probability, dominant class and RR columns of \code{profiles_with_rr}.
#' @param mort_draws \code{NULL} or the mortality bootstrap draws (see
#'   "Intervals").
#' @param profile_draws \code{NULL} or a data frame of profile-probability
#'   draws (see "Intervals").
#' @param conf_level Numeric. Confidence level. Default 0.95.
#' @param by_profile Logical. Also return YLL per resistant profile.
#' @param return_draws Logical. Also return \code{draws}: a matrix of the YLL
#'   of every paired draw, one row per row of \code{total} and one column per
#'   draw (column b uses mortality draw b and profile draw b). Needs
#'   \code{mort_draws}. Used by \code{daly_calc_daly()}.
#'
#' @return A list: \code{total} (\code{P_Lk_fatal_tbl} with \code{YLL_k} =
#'   base YLL x P, the fraction and \code{YLL_associated}, with
#'   \code{_lower}/\code{_upper}, \code{n_draws} and
#'   \code{uncertainty_sources} when draws are given); \code{by_pathogen}
#'   (summed over syndromes per hospital x pathogen); and with
#'   \code{by_profile = TRUE}, \code{by_profile} (one row per row x resistant
#'   profile: \code{R_prime}, \code{RR_death}, \code{share} of the pathogen's
#'   deaths and the profile's YLL; rows sum to the row's total).
#' @seealso \code{\link{daly_calc_yll_attributable}}, \code{\link{daly_calc_base_yll}},
#'   \code{\link{daly_calc_resistance_prevalence_fatal}}
#' @export
daly_calc_yll_associated <- function(
  profiles_with_rr,
  P_Lk_fatal_tbl,
  pathogen_col = "pathogen",
  plk_col = "P_Lk_fatal",
  base_yll_col = "base_YLL_h_L",
  facility_col = NULL,
  probability_col = "probability",
  dominant_class_col = "dominant_class",
  rr_col = "RR_death_profile",
  mort_draws = NULL,
  profile_draws = NULL,
  conf_level = 0.95,
  by_profile = FALSE,
  return_draws = FALSE
) {
  .daly_yll_direct(
    mode = "associated", profiles_with_rr = profiles_with_rr, P_Lk_fatal_tbl = P_Lk_fatal_tbl,
    pathogen_col = pathogen_col, plk_col = plk_col, base_yll_col = base_yll_col,
    facility_col = facility_col, probability_col = probability_col,
    dominant_class_col = dominant_class_col, rr_col = rr_col, out_col = "YLL_associated",
    mort_draws = mort_draws, profile_draws = profile_draws, conf_level = conf_level,
    by_profile = by_profile, return_draws = return_draws
  )
}

#' Compute YLL Attributable to Resistance
#'
#' Years of life lost from deaths that would not have occurred had every
#' infection been susceptible, per hospital h, syndrome L and pathogen k:
#'
#' \deqn{YLL^{attrib}_{h,L,k} = \text{base\_YLL}_{h,L} \times P_{h,L,k}
#'   \times \text{MortPAF}_{h,k}, \qquad
#'   \text{MortPAF}_{h,k} =
#'   \frac{\sum_\delta R'_{h,k,\delta}\,(RR_{h,k,d^*(\delta)} - 1)}
#'        {1 + \sum_\delta R'_{h,k,\delta}\,(RR_{h,k,d^*(\delta)} - 1)}}
#'
#' The denominator equals that of \code{daly_calc_yll_associated()}, so
#' attributable YLL never exceed associated YLL when every RR is at least 1.
#' Inputs, intervals and outputs are as in \code{daly_calc_yll_associated()}.
#'
#' @inheritParams daly_calc_yll_associated
#' @return As \code{daly_calc_yll_associated()}, with \code{MortPAF} and
#'   \code{YLL_attributable}.
#' @seealso \code{\link{daly_calc_paf_mortality}}
#' @export
daly_calc_yll_attributable <- function(
  profiles_with_rr,
  P_Lk_fatal_tbl,
  pathogen_col = "pathogen",
  plk_col = "P_Lk_fatal",
  base_yll_col = "base_YLL_h_L",
  facility_col = NULL,
  probability_col = "probability",
  dominant_class_col = "dominant_class",
  rr_col = "RR_death_profile",
  mort_draws = NULL,
  profile_draws = NULL,
  conf_level = 0.95,
  by_profile = FALSE,
  return_draws = FALSE
) {
  .daly_yll_direct(
    mode = "attributable", profiles_with_rr = profiles_with_rr, P_Lk_fatal_tbl = P_Lk_fatal_tbl,
    pathogen_col = pathogen_col, plk_col = plk_col, base_yll_col = base_yll_col,
    facility_col = facility_col, probability_col = probability_col,
    dominant_class_col = dominant_class_col, rr_col = rr_col, out_col = "YLL_attributable",
    mort_draws = mort_draws, profile_draws = profile_draws, conf_level = conf_level,
    by_profile = by_profile, return_draws = return_draws
  )
}


# PAF Mortality
#' Compute the Mortality Population Attributable Fraction per Resistance Profile
#'
#' Multi-category Levin formula with the relative risk of death of each
#' profile's dominant class, per hospital:
#'
#' \deqn{\text{PAF}_{h,k,\delta} =
#'   \frac{R'_{h,k,\delta}\,(RR_{h,k,d^*(\delta)} - 1)}
#'        {1 + \sum_{\delta'} R'_{h,k,\delta'}\,(RR_{h,k,d^*(\delta')} - 1)},
#'   \qquad
#'   \text{MortPAF}_{h,k} = \sum_\delta \text{PAF}_{h,k,\delta}}
#'
#' where \eqn{R'_{h,k,\delta}} is the share of profile \eqn{\delta} among
#' pathogen k's infections in hospital h (summing to 1 within the hospital)
#' and \eqn{RR_{h,k,d^*(\delta)}} the relative risk of death of its dominant
#' class. The all-susceptible profile has RR = 1 and contributes 0.
#' \code{MortPAF} is the fraction of pathogen k's deaths in hospital h that
#' would not have occurred had every infection been susceptible.
#'
#' Profiles are grouped by \code{hospital_col}; without that column (or when
#' it is entirely missing) all rows of a pathogen form one group. The
#' probabilities of each group should sum to 1; a group that does not is
#' reported in a warning and used as given.
#'
#' \strong{Usage pipeline:}
#' \preformatted{
#'   mort <- daly_fit_mortality_rr(data, ...)
#'   prof <- daly_assign_mortality_rr_to_profiles(burden_table, mort)
#'   paf  <- daly_calc_paf_mortality(prof)
#' }
#'
#' @param profiles_with_rr Named list (one data frame per pathogen) from
#'   \code{daly_assign_mortality_rr_to_profiles()}.
#' @param probability_col Character. Profile probability (R') column.
#'   Default \code{"probability"}.
#' @param rr_profile_col Character. Profile-level RR column. Default
#'   \code{"RR_death_profile"}.
#' @param profile_col Character. Profile label column. Default
#'   \code{"profile"}.
#' @param hospital_col Character or \code{NULL}. Hospital column used to
#'   group profiles. Default \code{"hospital"}.
#'
#' @return Named list (one entry per pathogen) containing:
#'   \itemize{
#'     \item \code{per_profile}: the profiles with \code{numerator_mort}
#'       (\eqn{R'(RR - 1)}), \code{denominator_mort} (the group's
#'       \eqn{1 + \sum R'(RR - 1)}) and \code{PAF_mortality}.
#'     \item \code{by_hospital}: one row per hospital with
#'       \code{sum_probability}, \code{denominator_mort} and
#'       \code{PAF_k_mort}.
#'     \item \code{PAF_k_mort}, \code{denominator_mort}: the values for a
#'       single group; \code{NA} when there are several hospitals (use
#'       \code{by_hospital}).
#'   }
#' @export
daly_calc_paf_mortality <- function(
  profiles_with_rr,
  probability_col = "probability",
  rr_profile_col = "RR_death_profile",
  profile_col = "profile",
  hospital_col = "hospital"
) {
  if (!is.list(profiles_with_rr) || is.data.frame(profiles_with_rr)) {
    stop("profiles_with_rr must be the named list returned by daly_assign_mortality_rr_to_profiles().")
  }

  out <- list()

  for (path in names(profiles_with_rr)) {
    df <- as.data.frame(profiles_with_rr[[path]])

    for (col in c(probability_col, rr_profile_col, profile_col)) {
      if (!col %in% names(df)) {
        stop(sprintf(
          "Column '%s' not found in profiles for '%s'.",
          col, path
        ))
      }
    }

    grp <- if (!is.null(hospital_col) && hospital_col %in% names(df) &&
      !all(is.na(df[[hospital_col]]))) {
      as.character(df[[hospital_col]])
    } else {
      rep(NA_character_, nrow(df))
    }
    gkey <- ifelse(is.na(grp), "\r", grp)

    p <- as.numeric(df[[probability_col]]) # R'_h,k,delta (sums to 1 per hospital)
    rr <- as.numeric(df[[rr_profile_col]]) # RR of the dominant class (1 for all-susceptible)
    num <- p * (rr - 1.0)
    denom_g <- tapply(num, gkey, function(x) 1.0 + sum(x, na.rm = TRUE))
    psum_g <- tapply(p, gkey, sum, na.rm = TRUE)
    denom <- unname(denom_g[gkey])

    bad_sum <- names(psum_g)[abs(psum_g - 1) > 1e-6]
    if (length(bad_sum)) {
      warning(sprintf(
        "'%s': profile probabilities do not sum to 1 for %d hospital(s) (%s); used as given.",
        path, length(bad_sum), paste(ifelse(bad_sum == "\r", "all rows", bad_sum), collapse = ", ")
      ), call. = FALSE)
    }
    bad_den <- names(denom_g)[!is.finite(denom_g) | denom_g <= 0]
    if (length(bad_den)) {
      warning(sprintf(
        "'%s': PAF_mortality denominator <= 0 or missing for %d hospital(s); those PAFs are NA.",
        path, length(bad_den)
      ), call. = FALSE)
      denom[gkey %in% bad_den] <- NA_real_
      if (length(bad_den) == length(denom_g)) next
    }

    paf_vec <- num / denom
    df$numerator_mort <- round(num, 6L)
    df$denominator_mort <- round(denom, 6L)
    df$PAF_mortality <- round(paf_vec, 6L)

    keys <- names(denom_g)
    by_h <- data.frame(
      hospital = ifelse(keys == "\r", NA_character_, keys),
      sum_probability = round(as.numeric(psum_g[keys]), 6L),
      denominator_mort = round(ifelse(keys %in% bad_den, NA_real_, as.numeric(denom_g[keys])), 6L),
      PAF_k_mort = round(vapply(keys, function(k) {
        if (k %in% bad_den) NA_real_ else sum(paf_vec[gkey == k], na.rm = TRUE)
      }, numeric(1)), 6L),
      stringsAsFactors = FALSE
    )
    rownames(by_h) <- NULL
    single <- nrow(by_h) == 1L

    out[[path]] <- list(
      per_profile      = df,
      by_hospital      = by_h,
      PAF_k_mort       = if (single) by_h$PAF_k_mort else NA_real_,
      denominator_mort = if (single) by_h$denominator_mort else NA_real_
    )

    message(sprintf(
      "'%s': MortPAF computed for %d hospital group(s)%s.",
      path, nrow(by_h),
      if (single) sprintf(" (PAF = %.4f, denominator = %.4f)", by_h$PAF_k_mort, by_h$denominator_mort) else
        sprintf(" (PAF range %.4f-%.4f)", min(by_h$PAF_k_mort, na.rm = TRUE), max(by_h$PAF_k_mort, na.rm = TRUE))
    ))
  }

  return(out)
}


#' Compute Hospital-Level DALY Breakdown
#'
#' Distributes pooled YLL/YLD totals to individual hospitals proportionally
#' by deaths and discharges, and computes per-1 000 rates. Relocated here
#' from \code{prep_daly_plots.R} on 2026-10-27 (pure DALY arithmetic, not
#' preprocessing); kept alongside \code{daly_calc_yll_attributable()} /
#' \code{daly_calc_yll_associated()} since the \code{yll_*} totals it takes
#' are their output, though it combines them with the \code{yld_*} totals
#' (produced in \code{daly_yld.R}) into hospital-level DALY.
#'
#' @param hospital_counts Data frame with columns: \code{center_name},
#'   \code{deaths_h}, \code{discharged_h}, \code{cases_h}.
#' @param total_deaths Numeric. Pooled total deaths across all hospitals.
#' @param total_discharged Numeric. Pooled total discharges.
#' @param yll_base Numeric. Total baseline YLL.
#' @param yll_associated Numeric. Total YLL associated with resistance.
#' @param yll_attributable Numeric. Total YLL attributable to resistance.
#' @param yld_base Numeric. Total baseline YLD.
#' @param yld_associated Numeric. Total YLD associated.
#' @param yld_attributable Numeric. Total YLD attributable.
#'
#' @return Data frame with hospital-level YLL, YLD, DALY (absolute and
#'   per 1 000 cases) columns.
#' @export
compute_hospital_daly <- function(hospital_counts,
                                  total_deaths,
                                  total_discharged,
                                  yll_base,
                                  yll_associated,
                                  yll_attributable,
                                  yld_base,
                                  yld_associated,
                                  yld_attributable) {
  hospital_counts %>%
    dplyr::mutate(
      .death_frac = deaths_h / total_deaths,
      .disch_frac = discharged_h / total_discharged,
      .per_1k = 1000 / cases_h,
      # Absolute
      YLL_base = yll_base * .data$.death_frac,
      YLD_base = yld_base * .data$.disch_frac,
      YLL_associated = yll_associated * .data$.death_frac,
      YLD_associated = yld_associated * .data$.disch_frac,
      DALY_associated = .data$YLL_associated + .data$YLD_associated,
      YLL_attributable = yll_attributable * .data$.death_frac,
      YLD_attributable = yld_attributable * .data$.disch_frac,
      DALY_attributable = .data$YLL_attributable + .data$YLD_attributable,
      # Per 1 000 cases
      YLL_base_per_1000 = .data$YLL_base * .data$.per_1k,
      YLD_base_per_1000 = .data$YLD_base * .data$.per_1k,
      YLL_assoc_per_1000 = .data$YLL_associated * .data$.per_1k,
      YLD_assoc_per_1000 = .data$YLD_associated * .data$.per_1k,
      DALY_assoc_per_1000 = .data$DALY_associated * .data$.per_1k,
      YLL_attr_per_1000 = .data$YLL_attributable * .data$.per_1k,
      YLD_attr_per_1000 = .data$YLD_attributable * .data$.per_1k,
      DALY_attr_per_1000 = .data$DALY_attributable * .data$.per_1k
    ) %>%
    dplyr::select(-".death_frac", -".disch_frac", -".per_1k") %>%
    dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ round(.x, 4)))
}
