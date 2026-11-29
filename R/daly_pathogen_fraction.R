# daly_pathogen_fraction.R
# Pathogen fraction and CFR calculations for DALY burden estimation

#' Calculate non-fatal pathogen distribution (P'_\{Lk\})
#'
#' Computes, for an infectious syndrome L, the share of non-fatal
#' (discharged) cases associated with each pathogen k, per hospital and pooled:
#'
#' \deqn{P'_{h,L,k} = \frac{N^{NF}_{h,L,k}}{N^{NF}_{h,L}}}
#'
#' (columns \code{N_NF_hLK} and \code{N_NF_hL} of \code{facility_level}).
#'
#' @section Cases with more than one pathogen (\code{polymicrobial_weight}):
#' \describe{
#'   \item{\code{"full"} (default)}{Each case counts fully for every pathogen
#'     it has: \eqn{N^{NF}_{h,L,k}} is the number of distinct discharged cases
#'     with pathogen k, and \eqn{N^{NF}_{h,L}} is the number of distinct
#'     discharged cases with syndrome L in hospital h (counted before any
#'     pathogen, GLASS or blank-pathogen filtering); it equals \code{I_h_L}
#'     from \code{daly_count_non_fatal_incident_cases()} for the same data. This
#'     matches pathogen-specific models in which a case with several pathogens
#'     enters each pathogen's model. Fractions sum to more than 1 when cases
#'     have several pathogens, so pathogen-specific burdens computed from them
#'     overlap and must not be summed across pathogens.}
#'   \item{\code{"split"}}{Each case has total weight 1, split equally across
#'     its \eqn{m} pathogens (weight \eqn{1/m}); \eqn{N^{NF}_{h,L}} is the
#'     number of cases retained after filtering. Fractions sum to 1, so
#'     pathogen-specific burdens add up to the syndrome total.}
#' }
#'
#' Use an admission identifier as \code{patient_col} (e.g.
#' \code{"readmission_id"}) to count admissions, so the denominator matches
#' \eqn{I_{h,L}}. Rows with a blank or missing pathogen are dropped from the
#' numerator (reported in a message). The GLASS filter, when \code{glass_ref}
#' is given, applies to rows flagged in \code{polymicrobial_col} only; with a
#' reference table and no \code{specimen_name}, all pathogens in the table are
#' valid. \code{pathogen_name} restricts the pathogens returned but, with
#' \code{"full"}, not the denominator.
#'
#' @inheritParams daly_calc_pathogen_fraction_fatal
#' @param patient_col Character. Case identifier column. Use an admission ID
#'   to count admissions.
#' @param polymicrobial_col Character or \code{NULL}. Column flagging
#'   polymicrobial rows (1/0); needed only for the GLASS filter.
#' @param discharged_value Character. Value of \code{outcome_col} indicating a
#'   non-fatal (discharged) outcome. Default \code{"Discharged"}.
#' @param polymicrobial_weight One of \code{"full"} (default) or
#'   \code{"split"}. See "Cases with more than one pathogen".
#'
#' @return A list with \code{P_Lk_prime} (pooled over hospitals:
#'   \code{pathogen_col}, \code{N_NF_LK}, \code{N_NF_L}, \code{P_Lk_prime})
#'   and, when \code{facility_col} is supplied without \code{facility_name},
#'   \code{facility_level}: one row per hospital x pathogen with
#'   \code{N_NF_hLK} (numerator), \code{N_NF_hL} (the hospital's
#'   denominator) and \code{P_Lk_prime}. Pooled fractions are sums of
#'   numerators over sums of denominators.
#'
#' @export
#' @examples
#' fac <- data.frame(
#'   patient_id = c("P01", "P02", "P03", "P04", "P04", "P05", "P06"),
#'   syndrome = "BSI", poly = c(0, 0, 0, 1, 1, 0, 0),
#'   organism = c(
#'     "E. coli", "E. coli", "E. coli", "K. pneumoniae", "E. coli",
#'     "K. pneumoniae", "S. aureus"
#'   ),
#'   outcome = c(
#'     "Discharged", "Discharged", "Death", "Discharged", "Discharged",
#'     "Discharged", "Death"
#'   )
#' )
#' # P04 has two pathogens: counted fully for each
#' daly_calc_pathogen_fraction_nonfatal(fac, "syndrome", "BSI",
#'   polymicrobial_col = "poly", patient_col = "patient_id",
#'   pathogen_col = "organism", outcome_col = "outcome"
#' )
daly_calc_pathogen_fraction_nonfatal <- function(data,
                                                 syndrome_col,
                                                 syndrome_name,
                                                 specimen_col = NULL,
                                                 specimen_name = NULL,
                                                 polymicrobial_col = NULL,
                                                 patient_col,
                                                 pathogen_col,
                                                 outcome_col,
                                                 discharged_value = "Discharged",
                                                 glass_ref = NULL,
                                                 facility_col = NULL,
                                                 facility_name = NULL,
                                                 pathogen_name = NULL,
                                                 polymicrobial_weight = c("full", "split")) {
  .pathogen_fraction(
    data, syndrome_col, syndrome_name, specimen_col, specimen_name, polymicrobial_col,
    patient_col, pathogen_col, outcome_col, outcome_value = discharged_value, glass_ref,
    facility_col, facility_name, pathogen_name, polymicrobial_weight,
    count = "NF", fraction_col = "P_Lk_prime", label = "non-fatal", title = "P'LK"
  )
}

# Shared computation of the non-fatal (P'_LK) and fatal (P_LK) pathogen
# fractions: cases with `outcome_value`; counts named N_<count>_LK / N_<count>_L
# (pooled) and N_<count>_hLK / N_<count>_hL (per hospital); fraction column
# `fraction_col`.
.pathogen_fraction <- function(data, syndrome_col, syndrome_name, specimen_col, specimen_name,
                               polymicrobial_col, patient_col, pathogen_col, outcome_col,
                               outcome_value, glass_ref, facility_col, facility_name,
                               pathogen_name, polymicrobial_weight, count, fraction_col,
                               label, title) {
  polymicrobial_weight <- match.arg(polymicrobial_weight, c("full", "split"))
  n_lk <- paste0("N_", count, "_LK"); n_l <- paste0("N_", count, "_L")
  n_hlk <- paste0("N_", count, "_hLK"); n_hl <- paste0("N_", count, "_hL")

  # Input validation
  if (xor(is.null(specimen_col), is.null(specimen_name))) {
    stop("specimen_col and specimen_name must both be provided or both be NULL.")
  }
  if (!is.null(glass_ref) && is.null(polymicrobial_col)) {
    stop("polymicrobial_col must be provided when glass_ref is used.")
  }
  required_cols <- c(
    syndrome_col, specimen_col, polymicrobial_col,
    patient_col, pathogen_col, outcome_col, facility_col
  )
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Missing column(s) in data: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }
  if (!is.null(facility_name) && is.null(facility_col)) {
    stop("facility_col must be provided when facility_name is specified.")
  }

  # Step 1: syndrome + outcome (+ specimen, + facility)
  df <- data[.name_key(data[[syndrome_col]]) == .name_key(syndrome_name) &
    .name_key(data[[outcome_col]]) %in% .name_key(outcome_value), , drop = FALSE]
  if (!is.null(specimen_col)) {
    df <- df[!is.na(df[[specimen_col]]) & df[[specimen_col]] == specimen_name, , drop = FALSE]
  }
  if (nrow(df) == 0) {
    stop(sprintf("No %s records remain after syndrome/specimen filtering.", label))
  }
  if (!is.null(facility_name)) {
    df <- df[!is.na(df[[facility_col]]) & df[[facility_col]] == facility_name, , drop = FALSE]
    if (nrow(df) == 0) {
      stop(sprintf("No records found for facility '%s'.", facility_name))
    }
  }
  fac_grp <- if (!is.null(facility_col)) facility_col else character(0)

  # Denominator for "full": every case of the syndrome with this outcome
  N_L_all <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(fac_grp))) %>%
    dplyr::summarise(.N_L = dplyr::n_distinct(.data[[patient_col]]), .groups = "drop")

  # Step 2: blank pathogens never count as a pathogen
  blank <- is.na(df[[pathogen_col]]) | trimws(as.character(df[[pathogen_col]])) == ""
  if (any(blank)) {
    message(sprintf("Dropped %d row(s) with a blank or missing %s.", sum(blank), pathogen_col))
    df <- df[!blank, , drop = FALSE]
  }

  # Step 3: GLASS filter -- polymicrobial rows only
  if (!is.null(glass_ref)) {
    valid_pathogens <- if (is.data.frame(glass_ref)) {
      if (!is.null(specimen_name)) {
        glass_ref[["pathogen"]][glass_ref[["specimen"]] == specimen_name]
      } else {
        unique(glass_ref[["pathogen"]])
      }
    } else {
      glass_ref
    }
    is_poly <- !is.na(df[[polymicrobial_col]]) & as.character(df[[polymicrobial_col]]) %in% c("1", "TRUE")
    drop_glass <- is_poly & !(.name_key(df[[pathogen_col]]) %in% .name_key(valid_pathogens))
    if (any(drop_glass)) {
      message(sprintf(
        "GLASS filter: removed %d row(s) from polymicrobial cases (pathogen not on the GLASS list%s).",
        sum(drop_glass), if (!is.null(specimen_name)) sprintf(" for '%s'", specimen_name) else ""
      ))
    }
    df <- df[!drop_glass, , drop = FALSE]
  }

  # Step 4: optional pathogen restriction
  if (!is.null(pathogen_name)) {
    df <- df[.name_key(df[[pathogen_col]]) %in% .name_key(pathogen_name), , drop = FALSE]
    if (nrow(df) == 0) {
      stop(sprintf("No records found for pathogen(s): %s", paste(pathogen_name, collapse = ", ")))
    }
    message(sprintf("Pathogen filter applied: %s", paste(pathogen_name, collapse = ", ")))
  }
  if (nrow(df) == 0) stop("No records remain after pathogen filtering.")

  # Step 5: one row per (facility x) case x pathogen
  group_cols <- c(fac_grp, patient_col)
  patient_pathogen <- df %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(c(group_cols, pathogen_col))))

  if (polymicrobial_weight == "full") {
    patient_pathogen$weight <- 1
    N_L <- N_L_all
  } else {
    patient_pathogen <- patient_pathogen %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
      dplyr::mutate(weight = 1 / dplyr::n_distinct(.data[[pathogen_col]])) %>%
      dplyr::ungroup()
    N_L <- df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(fac_grp))) %>%
      dplyr::summarise(.N_L = dplyr::n_distinct(.data[[patient_col]]), .groups = "drop")
  }

  # Step 6: numerator per (facility x) pathogen
  N_LK <- patient_pathogen %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(c(fac_grp, pathogen_col)))) %>%
    dplyr::summarise(.N_LK = sum(.data[["weight"]]), .groups = "drop")

  # Step 7: fraction
  if (!is.null(facility_col)) {
    facility_level <- dplyr::left_join(N_LK, N_L, by = facility_col)
    facility_level[[fraction_col]] <- facility_level$.N_LK / facility_level$.N_L
    names(facility_level)[match(c(".N_LK", ".N_L"), names(facility_level))] <- c(n_hlk, n_hl)
    pooled <- N_LK %>%
      dplyr::group_by(.data[[pathogen_col]]) %>%
      dplyr::summarise(.N_LK = sum(.data[[".N_LK"]]), .groups = "drop") %>%
      as.data.frame()
    pooled$.N_L <- sum(N_L$.N_L)
    pooled[[fraction_col]] <- pooled$.N_LK / pooled$.N_L
    names(pooled)[match(c(".N_LK", ".N_L"), names(pooled))] <- c(n_lk, n_l)
    message(sprintf(
      "%s computed (%s weighting): %d pathogen(s) across %d facility/facilities; pooled %s also returned.",
      title, polymicrobial_weight, dplyr::n_distinct(N_LK[[pathogen_col]]), dplyr::n_distinct(N_LK[[facility_col]]), title
    ))
    out <- list(as.data.frame(pooled), as.data.frame(facility_level))
    names(out) <- c(fraction_col, "facility_level")
    return(out)
  }
  result <- as.data.frame(N_LK)
  result$.N_L <- sum(N_L$.N_L)
  result[[fraction_col]] <- result$.N_LK / result$.N_L
  names(result)[match(c(".N_LK", ".N_L"), names(result))] <- c(n_lk, n_l)
  message(sprintf(
    "%s computed (%s weighting): %d pathogen(s), %s = %d case(s).",
    title, polymicrobial_weight, nrow(result), n_l, sum(N_L$.N_L)
  ))
  out <- list(result)
  names(out) <- fraction_col
  out
}


# P_LK : Fatal pathogen distribution
#' Calculate fatal pathogen distribution (P_\{Lk\})
#'
#' Computes, for an infectious syndrome L, the share of fatal cases (deaths)
#' associated with each pathogen k, per hospital and pooled:
#'
#' \deqn{P_{h,L,k} = \frac{N^{F}_{h,L,k}}{N^{F}_{h,L}}}
#'
#' (columns \code{N_F_hLK} and \code{N_F_hL} of \code{facility_level}). It is
#' the fatal counterpart of \code{daly_calc_pathogen_fraction_nonfatal()} and
#' follows the same rules; it splits the baseline YLL by pathogen
#' (\eqn{YLL_{h,k} = \sum_L \text{base\_YLL}_{h,L} \times P_{h,L,k}}).
#'
#' @section Cases with more than one pathogen (\code{polymicrobial_weight}):
#' \describe{
#'   \item{\code{"full"} (default)}{Each death counts fully for every pathogen
#'     it has: \eqn{N^{F}_{h,L,k}} is the number of distinct fatal cases with
#'     pathogen k, and \eqn{N^{F}_{h,L}} the number of distinct fatal cases
#'     with syndrome L in hospital h (counted before any pathogen, GLASS or
#'     blank-pathogen filtering); it equals \code{D_h_L} from
#'     \code{daly_count_fatal_cases()} for the same data. Fractions sum to
#'     more than 1 when deaths have several pathogens, so pathogen-specific
#'     YLL overlap and must not be summed across pathogens.}
#'   \item{\code{"split"}}{Each death has total weight 1, split equally across
#'     its \eqn{m} pathogens (weight \eqn{1/m}); \eqn{N^{F}_{h,L}} is the
#'     number of deaths retained after filtering. Fractions sum to 1. (The
#'     behaviour before version 0.1.0.9049.)}
#' }
#'
#' Use an admission identifier as \code{patient_col} (e.g.
#' \code{"readmission_id"}) to count admissions, so the denominator matches
#' \eqn{D_{h,L}}. Rows with a blank or missing pathogen are dropped from the
#' numerator (reported in a message). The GLASS filter, when \code{glass_ref}
#' is given, applies to rows flagged in \code{polymicrobial_col} only.
#' \code{pathogen_name} restricts the pathogens returned but, with
#' \code{"full"}, not the denominator.
#'
#' @param data            Data frame of facility-level microbiology records.
#' @param syndrome_col    Character. Column containing infectious syndrome labels (L).
#' @param syndrome_name   Character. Syndrome to analyse.
#' @param specimen_col    Character or NULL. Column containing specimen type.
#'   If \code{NULL}, no specimen filter is applied.
#' @param specimen_name   Character or NULL. Specimen to restrict to (e.g.,
#'   \code{"Blood"}). Required when \code{specimen_col} is provided.
#' @param polymicrobial_col Character or \code{NULL}. Column flagging
#'   polymicrobial rows (1/0); needed only for the GLASS filter.
#' @param patient_col     Character. Case identifier column. Use an admission
#'   ID to count admissions.
#' @param pathogen_col    Character. Pathogen (organism) column (k).
#' @param outcome_col     Character. Final outcome column.
#' @param death_value     Character. Value indicating a fatal outcome.
#'   Default \code{"Death"}.
#' @param glass_ref       Character vector of valid pathogen names, or a data
#'   frame with columns \code{specimen} and \code{pathogen}. Applied to
#'   polymicrobial rows only. When \code{specimen_name} is \code{NULL} and
#'   \code{glass_ref} is a data frame, all pathogens in the reference are used.
#'   \code{NULL} skips GLASS filtering.
#' @param facility_col    Character or NULL. Facility identifier column. When
#'   provided without \code{facility_name}, returns both facility-level and
#'   pooled fractions.
#' @param facility_name   Character or NULL. Restricts to a single facility.
#' @param pathogen_name   Character vector or NULL. Filter to specific pathogen(s).
#' @param polymicrobial_weight One of \code{"full"} (default) or
#'   \code{"split"}. See "Cases with more than one pathogen".
#'
#' @return A list with \code{P_Lk_fatal} (pooled over hospitals:
#'   \code{pathogen_col}, \code{N_F_LK}, \code{N_F_L}, \code{P_Lk_fatal})
#'   and, when \code{facility_col} is supplied without \code{facility_name},
#'   \code{facility_level}: one row per hospital x pathogen with
#'   \code{N_F_hLK} (numerator), \code{N_F_hL} (the hospital's denominator)
#'   and \code{P_Lk_fatal}. Pooled fractions are sums of numerators over sums
#'   of denominators.
#'
#' @export
daly_calc_pathogen_fraction_fatal <- function(data,
                                              syndrome_col,
                                              syndrome_name,
                                              specimen_col = NULL,
                                              specimen_name = NULL,
                                              polymicrobial_col = NULL,
                                              patient_col,
                                              pathogen_col,
                                              outcome_col,
                                              death_value = "Death",
                                              glass_ref = NULL,
                                              facility_col = NULL,
                                              facility_name = NULL,
                                              pathogen_name = NULL,
                                              polymicrobial_weight = c("full", "split")) {
  .pathogen_fraction(
    data, syndrome_col, syndrome_name, specimen_col, specimen_name, polymicrobial_col,
    patient_col, pathogen_col, outcome_col, outcome_value = death_value, glass_ref,
    facility_col, facility_name, pathogen_name, polymicrobial_weight,
    count = "F", fraction_col = "P_Lk_fatal", label = "fatal", title = "P_LK (fatal)"
  )
}


# CFR_LK : Case fatality ratio by syndrome and pathogen
#' Calculate case fatality ratio by syndrome and pathogen (CFR_\{Lk\})
#'
#' Computes the case fatality ratio (CFR) for each pathogen (k) within a
#' specified infectious syndrome (L) using facility-level microbiology data.
#'
#' The unit of analysis is the \strong{patient}. Each patient contributes
#' total weight 1, distributed equally across their valid pathogens via a
#' fractional weight \eqn{1/m_r} (where \eqn{m_r} is the number of distinct
#' valid pathogens for patient r). This ensures polymicrobial patients are
#' not double-counted.
#'
#' For \strong{polymicrobial patients} (\code{polymicrobial_col == 1}), only
#' pathogens listed in the GLASS reference (\code{glass_ref}) for the given
#' specimen type are retained before weighting. Monomicrobial patients
#' (\code{polymicrobial_col == 0}) are never filtered.
#'
#' When \code{facility_col} is supplied and \code{facility_name} is NULL,
#' both per-facility and pooled CFR are returned. The pooled CFR sums
#' weighted deaths and totals across facilities before dividing.
#'
#' @param data             Data frame of facility-level microbiology records.
#' @param syndrome_col     Character. Column containing infectious syndrome labels (L).
#' @param syndrome_name    Character. Syndrome to analyse.
#' @param specimen_col     Character. Column containing specimen type.
#' @param specimen_name    Character. Specimen to restrict to (e.g., \code{"Blood"}).
#' @param polymicrobial_col Character. Column flagging polymicrobial patients
#'   (1 = polymicrobial, 0 = monomicrobial).
#' @param patient_col      Character. Unique patient identifier column.
#' @param pathogen_col     Character. Pathogen (organism) column (k).
#' @param outcome_col      Character. Final patient outcome column.
#' @param death_value      Character. Value indicating death. Default \code{"Died"}.
#' @param glass_ref        Character vector of valid pathogen names, or a data
#'   frame with columns \code{specimen} and \code{pathogen}. Applied to
#'   polymicrobial patients only. \code{NULL} skips GLASS filtering.
#' @param facility_col     Character or NULL. Facility identifier column.
#' @param facility_name    Character or NULL. Restricts to a single facility.
#' @param pathogen_name    Character vector or NULL. Filter to specific pathogen(s).
#'
#' @return A list:
#'   \describe{
#'     \item{cfr_table}{Pooled CFR: \code{pathogen_col}, \code{weighted_deaths},
#'       \code{weighted_total}, \code{CFR_LK}.}
#'     \item{facility_level}{Per-facility CFR (only when \code{facility_col} is
#'       supplied and \code{facility_name} is NULL).}
#'   }
#'
#' @export

daly_calc_case_fatality <- function(data,
                                    syndrome_col,
                                    syndrome_name,
                                    specimen_col,
                                    specimen_name,
                                    polymicrobial_col,
                                    patient_col,
                                    pathogen_col,
                                    outcome_col,
                                    death_value = "Died",
                                    glass_ref = NULL,
                                    facility_col = NULL,
                                    facility_name = NULL,
                                    pathogen_name = NULL) {
  # Input validation
  required_cols <- c(
    syndrome_col, specimen_col, polymicrobial_col,
    patient_col, pathogen_col, outcome_col
  )
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Missing column(s) in data: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }
  if (!is.null(facility_name) && is.null(facility_col)) {
    stop("facility_col must be provided when facility_name is specified.")
  }

  # Step 1: Filter syndrome + specimen
  df <- data %>%
    dplyr::filter(
      .name_key(.data[[syndrome_col]]) == .name_key(syndrome_name),
      .data[[specimen_col]] == specimen_name
    )
  if (nrow(df) == 0) {
    stop("No records remain after syndrome/specimen filtering.")
  }

  # Step 2: Optional single-facility restriction
  if (!is.null(facility_name)) {
    df <- df %>% dplyr::filter(.data[[facility_col]] == facility_name)
    if (nrow(df) == 0) {
      stop(sprintf("No records found for facility '%s'.", facility_name))
    }
  }

  # Step 3: Optional pathogen filter
  if (!is.null(pathogen_name)) {
    df <- df %>% dplyr::filter(.name_key(.data[[pathogen_col]]) %in% .name_key(pathogen_name))
    if (nrow(df) == 0) {
      stop(sprintf(
        "No records found for pathogen(s): %s",
        paste(pathogen_name, collapse = ", ")
      ))
    }
    message(sprintf(
      "Pathogen filter applied: %s",
      paste(pathogen_name, collapse = ", ")
    ))
  }

  # Step 4: GLASS filter -- polymicrobial patients only
  if (!is.null(glass_ref)) {
    if (is.data.frame(glass_ref)) {
      valid_pathogens <- glass_ref %>%
        dplyr::filter(.data[["specimen"]] == specimen_name) %>%
        dplyr::pull(.data[["pathogen"]])
    } else {
      valid_pathogens <- glass_ref
    }

    df_mono <- df %>% dplyr::filter(.data[[polymicrobial_col]] == 0)
    df_poly <- df %>%
      dplyr::filter(.data[[polymicrobial_col]] == 1) %>%
      dplyr::filter(.data[[pathogen_col]] %in% valid_pathogens)

    n_removed <- sum(df[[polymicrobial_col]] == 1) - nrow(df_poly)
    if (n_removed > 0) {
      message(sprintf(
        "GLASS filter: removed %d row(s) from polymicrobial patients (pathogen not on GLASS list for '%s').",
        n_removed, specimen_name
      ))
    }
    df <- dplyr::bind_rows(df_mono, df_poly)
    if (nrow(df) == 0) {
      stop("No records remain after GLASS reference filtering.")
    }
  }

  # Step 5: Patient-level fractional weight 1/m_r
  group_cols <- if (!is.null(facility_col)) c(facility_col, patient_col) else patient_col

  df <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::mutate(
      m_r = dplyr::n_distinct(.data[[pathogen_col]]),
      weight = 1 / m_r,
      fatal = .data[[outcome_col]] == death_value
    ) %>%
    dplyr::ungroup()

  # Step 6: Weighted deaths + totals per (facility, pathogen)
  agg_cols <- if (!is.null(facility_col)) c(facility_col, pathogen_col) else pathogen_col

  cfr_raw <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(agg_cols))) %>%
    dplyr::summarise(
      weighted_deaths = sum(weight * fatal, na.rm = TRUE),
      weighted_total = sum(weight, na.rm = TRUE),
      CFR_LK = dplyr::if_else(
        weighted_total > 0,
        weighted_deaths / weighted_total,
        NA_real_
      ),
      .groups = "drop"
    )

  # Step 7: Pooled across facilities (if applicable)
  if (!is.null(facility_col) && is.null(facility_name)) {
    pooled <- cfr_raw %>%
      dplyr::group_by(.data[[pathogen_col]]) %>%
      dplyr::summarise(
        weighted_deaths = sum(weighted_deaths),
        weighted_total = sum(weighted_total),
        CFR_LK = dplyr::if_else(
          weighted_total > 0,
          weighted_deaths / weighted_total,
          NA_real_
        ),
        .groups = "drop"
      )

    message(sprintf(
      "CFR_LK computed: %d pathogen(s) across %d facility/facilities; pooled CFR also returned.",
      dplyr::n_distinct(df[[pathogen_col]]),
      dplyr::n_distinct(df[[facility_col]])
    ))
    return(list(cfr_table = pooled, facility_level = cfr_raw))
  }

  message(sprintf(
    "CFR_LK computed: %d pathogen(s).",
    dplyr::n_distinct(df[[pathogen_col]])
  ))
  return(list(cfr_table = cfr_raw))
}


# Top N pathogens
#' Identify top N pathogens by occurrence
#'
#' Ranks pathogens by the number of records (rows) in the dataset, optionally
#' filtered to a specific syndrome, specimen, facility, or outcome. Returns
#' the top N pathogens overall or broken down per facility.
#'
#' Use this to decide which pathogens to focus on before calling
#' \code{calculate_P_Lk_prime_BSI()}, \code{calculate_cfr_lk()}, or
#' \code{calculate_YLD()}.
#'
#' @param data          Data frame of facility-level records.
#' @param pathogen_col  Character. Pathogen column.
#' @param n             Integer. Number of top pathogens to return. Default 5.
#' @param syndrome_col  Character or NULL. Filter to this syndrome column.
#' @param syndrome_name Character or NULL. Syndrome value to filter to.
#' @param specimen_col  Character or NULL. Filter to this specimen column.
#' @param specimen_name Character or NULL. Specimen value to filter to.
#' @param outcome_col   Character or NULL. Filter to this outcome column.
#' @param outcome_name  Character or NULL. Outcome value to filter to
#'   (e.g., \code{"Died"} or \code{"Discharged"}).
#' @param facility_col  Character or NULL. Facility identifier column.
#'   When provided without \code{facility_name}, returns top N per facility.
#' @param facility_name Character or NULL. If provided, restricts to that
#'   facility only before ranking.
#'
#' @return Data frame with columns: \code{pathogen_col}, \code{n_records},
#'   \code{rank} (1 = most common), and \code{facility_col} if supplied.
#' @export

daly_get_top_pathogens <- function(data,
                                   pathogen_col,
                                   n = 5L,
                                   syndrome_col = NULL,
                                   syndrome_name = NULL,
                                   specimen_col = NULL,
                                   specimen_name = NULL,
                                   outcome_col = NULL,
                                   outcome_name = NULL,
                                   facility_col = NULL,
                                   facility_name = NULL) {
  # Input validation
  if (!pathogen_col %in% names(data)) {
    stop(sprintf("pathogen_col '%s' not found in data.", pathogen_col))
  }
  if (!is.null(facility_name) && is.null(facility_col)) {
    stop("facility_col must be provided when facility_name is specified.")
  }

  df <- data

  # Optional filters
  if (!is.null(syndrome_col) && !is.null(syndrome_name)) {
    df <- df %>% dplyr::filter(.name_key(.data[[syndrome_col]]) == .name_key(syndrome_name))
  }
  if (!is.null(specimen_col) && !is.null(specimen_name)) {
    df <- df %>% dplyr::filter(.data[[specimen_col]] == specimen_name)
  }
  if (!is.null(outcome_col) && !is.null(outcome_name)) {
    df <- df %>% dplyr::filter(.data[[outcome_col]] == outcome_name)
  }
  if (!is.null(facility_name)) {
    df <- df %>% dplyr::filter(.data[[facility_col]] == facility_name)
  }

  if (nrow(df) == 0) {
    warning("No records remain after applying filters.")
    return(data.frame())
  }

  # Count and rank per facility (if requested) or overall
  group_vars <- if (!is.null(facility_col)) {
    c(facility_col, pathogen_col)
  } else {
    pathogen_col
  }

  ranked <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(n_records = dplyr::n(), .groups = "drop")

  if (!is.null(facility_col)) {
    ranked <- ranked %>%
      dplyr::group_by(.data[[facility_col]]) %>%
      dplyr::mutate(rank = dplyr::min_rank(dplyr::desc(n_records))) %>%
      dplyr::filter(rank <= n) %>%
      dplyr::arrange(.data[[facility_col]], rank) %>%
      dplyr::ungroup()
  } else {
    ranked <- ranked %>%
      dplyr::mutate(rank = dplyr::min_rank(dplyr::desc(n_records))) %>%
      dplyr::filter(rank <= n) %>%
      dplyr::arrange(rank)
  }

  message(sprintf(
    "Top %d pathogen(s)%s returned.",
    n,
    if (!is.null(facility_col) && is.null(facility_name)) {
      sprintf(" per facility (%d facilities)", dplyr::n_distinct(df[[facility_col]]))
    } else {
      ""
    }
  ))

  return(ranked)
}
# YLD per pathogen
#' Calculate YLD per pathogen
#'
#' Computes Years Lived with Disability (YLD) attributable to each pathogen K
#' within syndrome L:
#'
#' \deqn{YLD_K = \text{Incidence}_L \times P'_{LK} \times \text{DW\_sepsis}}
#'
#' The YLD weight per incident case is drawn from a GBD-derived reference table
#' stratified by Indian state (\code{yld_ref}) when \code{DW_sepsis} is not
#' provided. If \code{DW_sepsis} is provided directly, that scalar is used for
#' all rows and \code{yld_ref} is ignored.
#'
#' \strong{Facility-level mode} (when \code{facility_col} is supplied and
#' \code{facility_name} is NULL): \code{P_Lk_prime_tbl} must contain a
#' \code{facility_col} column (i.e., the \code{facility_level} element from
#' \code{calculate_P_Lk_prime()}). \code{incidence_data} must be a data frame
#' with \code{facility_col} and an incidence count column. A
#' \code{facility_state_map} data frame linking each facility to its state is
#' required only when \code{DW_sepsis} is not supplied.
#'
#' \strong{Pooled / no-facility mode}: \code{incidence_data} is a single
#' numeric scalar and \code{P_Lk_prime_tbl} has no facility column.
#' \code{state_name} selects the YLD weight; defaults to "India" if NULL.
#'
#' @param incidence_data  Numeric scalar (pooled) or data frame with
#'   \code{facility_col} + \code{incidence_col} columns (facility-level).
#' @param P_Lk_prime_tbl  Data frame from \code{calculate_P_Lk_prime()}.
#'   Use the \code{P_Lk_prime} element for pooled mode or the
#'   \code{facility_level} element for facility-level mode.
#' @param yld_ref         Data frame with columns \code{location_name} and
#'   \code{DW_sepsis}. Loaded from
#'   \file{inst/extdata/Proxy_YLD_per_case.csv}. Optional if
#'   \code{DW_sepsis} is provided.
#' @param DW_sepsis Numeric scalar or NULL. If provided, this value is used
#'   directly for all rows and \code{yld_ref} is ignored.
#' @param avg_los_years Numeric scalar or NULL. Overall average length of stay
#'   in years across all patients (resistant and susceptible combined), used to
#'   convert DW to a duration-weighted value:
#'   \code{effective_DW = DW_sepsis * avg_los_years}.
#'   If NULL, DW_sepsis is used as-is (caller is responsible for duration weighting).
#' @param state_name      Character or NULL. State for YLD weight in pooled
#'   mode. NULL uses the India row. Ignored in facility-level mode when
#'   \code{DW_sepsis} is provided.
#' @param facility_col    Character or NULL. Facility identifier column.
#' @param facility_name   Character or NULL. Restrict to one facility only.
#' @param facility_state_map Data frame with \code{facility_col} and
#'   \code{state_col} columns, mapping each facility to its state.
#'   Required in facility-level mode only when \code{DW_sepsis} is not provided.
#' @param state_col       Character. Column in \code{facility_state_map}
#'   containing state names that match \code{yld_ref$location_name}.
#'   Default \code{"state"}.
#' @param pathogen_col    Character. Pathogen column in \code{P_Lk_prime_tbl}.
#'   Default \code{"pathogen"}.
#' @param pathogen_name   Character vector or NULL. If provided, restricts
#'   output to those pathogen(s) only.
#' @param plk_col         Character. P'LK column in \code{P_Lk_prime_tbl}.
#'   Default \code{"P_Lk_prime"}.
#' @param incidence_col   Character. Incidence column when
#'   \code{incidence_data} is a data frame. Default \code{"n_cases"}.
#'
#' @return Data frame with columns: \code{pathogen_col}, \code{P_Lk_prime},
#'   \code{incidence_L}, \code{DW_sepsis}, \code{YLD},
#'   and \code{facility_col} / \code{state_col} when in facility-level mode.
#' @export
