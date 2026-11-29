# DALY = YLL + YLD, associated with and attributable to resistance

#' Combine YLL and YLD into DALYs
#'
#' Adds years of life lost and years lived with disability, for burden
#' associated with and attributable to resistance, per group (e.g. hospital x
#' syndrome x pathogen):
#'
#' \deqn{DALY^{assoc} = YLL^{assoc} + YLD^{assoc}, \qquad
#'   DALY^{attrib} = YLL^{attrib} + YLD^{attrib}}
#'
#' @section Groups present on one side only:
#' A group in \code{yll} but not in \code{yld} (or the reverse) has no cases
#' of that kind -- e.g. a pathogen with deaths but no discharged cases in a
#' hospital -- so the missing component counts as 0 (\code{has_yld} /
#' \code{has_yll} report it). A group present on a side with a missing value
#' (e.g. no profiles for that hospital) gets a missing DALY.
#'
#' @section Intervals:
#' With \code{yld_draws} and \code{yll_draws} (the \code{draws} element of
#' \code{daly_calc_yld_*(..., return_draws = TRUE)} and
#' \code{daly_calc_yll_*(..., return_draws = TRUE)}), the DALY of draw b is
#' YLD draw b + YLL draw b and percentile intervals are taken over draws. The
#' YLD and YLL draws of the same index share the profile posterior draw b
#' when both used the same profile draws; their LOS and mortality bootstrap
#' draws are independent. A side without draws is held at its point value
#' (reported in \code{uncertainty_sources}).
#'
#' @param yld Data frame with the \code{by} columns, \code{YLD_associated} and
#'   \code{YLD_attributable}, one row per group (e.g. the \code{total} tables
#'   of \code{daly_calc_yld_associated()} and \code{daly_calc_yld_attributable()}
#'   merged).
#' @param yll Data frame with the \code{by} columns, \code{YLL_associated} and
#'   \code{YLL_attributable}, one row per group.
#' @param by Character vector. Columns identifying a group in both tables.
#' @param yld_draws,yll_draws \code{NULL} or a list with matrices
#'   \code{associated} and \code{attributable}: one row per row of \code{yld}
#'   (\code{yll}) in the same order and one column per draw.
#' @param conf_level Numeric. Confidence level. Default 0.95.
#'
#' @return Data frame, one row per group: the YLD and YLL of both kinds,
#'   \code{DALY_associated} and \code{DALY_attributable} (with
#'   \code{_lower}/\code{_upper} when draws are given), \code{YLL_share_associated}
#'   and \code{YLL_share_attributable} (YLL / DALY), \code{has_yld},
#'   \code{has_yll}, \code{n_draws} and \code{uncertainty_sources}.
#' @seealso \code{\link{daly_calc_yld_associated}}, \code{\link{daly_calc_yll_associated}}
#' @export
#' @examples
#' yld <- data.frame(h = c("H1", "H2"), YLD_associated = c(0.5, 0.2), YLD_attributable = c(0.1, 0.05))
#' yll <- data.frame(h = c("H1", "H3"), YLL_associated = c(40, 10), YLL_attributable = c(15, 3))
#' daly_calc_daly(yld, yll, by = "h")
daly_calc_daly <- function(yld, yll, by, yld_draws = NULL, yll_draws = NULL, conf_level = 0.95) {
  kinds <- c("associated", "attributable")
  need_d <- c(by, paste0("YLD_", kinds)); need_l <- c(by, paste0("YLL_", kinds))
  miss <- c(setdiff(need_d, names(yld)), setdiff(need_l, names(yll)))
  if (length(miss)) stop(sprintf("Missing column(s): %s", paste(unique(miss), collapse = ", ")))
  yld <- as.data.frame(yld); yll <- as.data.frame(yll)
  key <- function(x) do.call(paste, c(lapply(by, function(b) as.character(x[[b]])), sep = "\r"))
  kd <- key(yld); kl <- key(yll)
  if (anyDuplicated(kd) || anyDuplicated(kl)) stop("yld and yll must have one row per group of `by`.")
  check_draws <- function(dr, n, what) {
    if (is.null(dr)) return(NULL)
    if (!all(kinds %in% names(dr))) stop(sprintf("%s must be a list with 'associated' and 'attributable'.", what))
    for (k in kinds) {
      if (!is.matrix(dr[[k]]) || nrow(dr[[k]]) != n) {
        stop(sprintf("%s$%s must be a matrix with one row per row of the table (%d).", what, k, n))
      }
    }
    dr
  }
  yld_draws <- check_draws(yld_draws, nrow(yld), "yld_draws")
  yll_draws <- check_draws(yll_draws, nrow(yll), "yll_draws")

  all_keys <- unique(c(kl, kd))
  first <- function(k) {
    i <- match(k, kl)
    if (!is.na(i)) return(yll[i, by, drop = FALSE])
    yld[match(k, kd), by, drop = FALSE]
  }
  out <- do.call(rbind, lapply(all_keys, first))
  rownames(out) <- NULL
  id <- match(all_keys, kd); il <- match(all_keys, kl)
  out$has_yld <- !is.na(id)
  out$has_yll <- !is.na(il)

  B <- min(c(if (!is.null(yld_draws)) ncol(yld_draws$associated), if (!is.null(yll_draws)) ncol(yll_draws$associated), Inf))
  any_draws <- is.finite(B) && B > 0
  alpha <- (1 - conf_level) / 2
  for (k in kinds) {
    vd <- ifelse(out$has_yld, yld[[paste0("YLD_", k)]][id], 0)
    vl <- ifelse(out$has_yll, yll[[paste0("YLL_", k)]][il], 0)
    out[[paste0("YLD_", k)]] <- vd
    out[[paste0("YLL_", k)]] <- vl
    dcol <- paste0("DALY_", k)
    out[[dcol]] <- vd + vl
    out[[paste0("YLL_share_", k)]] <- ifelse(out[[dcol]] != 0, vl / out[[dcol]], NA_real_)
    if (any_draws) {
      side <- function(dr, idx, present, point) {
        m <- matrix(0, nrow = length(idx), ncol = B)
        if (is.null(dr)) {
          m[present, ] <- point[present]
          return(m)
        }
        m[present, ] <- dr[[k]][idx[present], seq_len(B), drop = FALSE]
        m
      }
      dm <- side(yld_draws, id, out$has_yld, vd) + side(yll_draws, il, out$has_yll, vl)
      ok <- rowSums(is.na(dm)) == 0 & !is.na(out[[dcol]])
      lo <- hi <- rep(NA_real_, nrow(out))
      if (any(ok)) {
        lo[ok] <- apply(dm[ok, , drop = FALSE], 1, stats::quantile, alpha, names = FALSE)
        hi[ok] <- apply(dm[ok, , drop = FALSE], 1, stats::quantile, 1 - alpha, names = FALSE)
      }
      out[[paste0(dcol, "_lower")]] <- lo
      out[[paste0(dcol, "_upper")]] <- hi
    }
  }
  out$n_draws <- if (any_draws) B else 0L
  out$uncertainty_sources <- if (!any_draws) NA_character_ else
    paste(c(if (!is.null(yld_draws)) "YLD draws" else "YLD point", if (!is.null(yll_draws)) "YLL draws" else "YLL point"),
          collapse = " + ")
  message(sprintf(
    "DALY computed: %d group(s); total DALY associated = %.2f, attributable = %.2f (YLL share %.1f%%).",
    nrow(out), sum(out$DALY_associated, na.rm = TRUE), sum(out$DALY_attributable, na.rm = TRUE),
    100 * sum(out$YLL_associated, na.rm = TRUE) / sum(out$DALY_associated, na.rm = TRUE)
  ))
  out
}
