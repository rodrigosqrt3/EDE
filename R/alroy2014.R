#' Alroy (2014) "creeping-shadow-of-a-doubt" posterior probability of
#' extinction
#'
#' Posterior probability that a species is extinct, interval by interval after
#' its last sighting, by the iterative Bayesian method of Alroy (2014). The
#' record is a series of time units (years, say) in each of which the species
#' was either sighted (a presence) or not (an absence). The prior probability
#' of going extinct in one unit, `E`, comes from the length of the observed
#' range, by assuming that extinction is an exponential decay process with a
#' 50% chance that the species has gone extinct by the end of the range; the
#' sampling probability `ps` is the frequency of sightings within the range.
#' Bayes' theorem then gives the posterior `e[1]` for the first unit after the
#' last sighting, which is carried to the next unit as the prior, where
#' extinction might instead have happened:
#' `e[t] = (e[t-1] + (1 - e[t-1]) E) / ((e[t-1] + (1 - e[t-1]) E) +
#' (1 - e[t-1]) (1 - E) (1 - ps))` (equations 3 and 4 of the paper), starting
#' from `e[0] = 0` at the last sighting. The values are Alroy's "shadow values".
#'
#' The range `r` is the number of time units from `base` (by default the first
#' sighting) to the last sighting, both included, and the sighting
#' probability uses the `np` units with sightings and the `na` units without
#' them between the first and the last sighting, `ps = (np - 2) / (np - 2 +
#' na)` (the first and last presences are required to exist). With
#' `adjust_range = TRUE` the range is replaced by `(np + 1) / (np - 1) * r`, the
#' correction of Strauss & Sadler (1989) used in the simulations of the paper.
#' The paper's remarks on how to choose the range apply: the species may be
#' older than the record (`truncated = TRUE` uses `ps = (np - 1) / (np - 1 +
#' na)`), and for a recent extinction the range should start at the first date
#' at which extinction was plausible rather than at the first sighting, which
#' `base` allows; results sensitive to that choice should be treated with
#' caution. With `run_based = TRUE` the sighting probability is conditioned on
#' the state of the preceding unit, `ps` given a presence for the first unit and
#' given an absence afterwards (the "run-based" version of the paper, which it
#' recommends when the sample is large enough).
#'
#' Following the paper, the best estimate of the extinction time is the first
#' unit at which the shadow value reaches 0.5, and credible limits are the
#' first units at which it exceeds `1 - alpha` (one-sided) or `alpha / 2` and
#' `1 - alpha / 2` (two-sided). A species with fewer than three units with
#' sightings cannot be analysed.
#'
#' The variants in the paper's list of details are available:
#' * `dummy_presence = TRUE` subtracts a dummy presence from the numerator of
#'   `ps`, `(np - 3) / (np - 2 + na)` (or `(np - 2) / (np - 1 + na)` with
#'   `truncated = TRUE`), which the paper recommends for ranges of only a few
#'   units, where `ps = 1` would otherwise be likely (its detail 6).
#' * `copernican = TRUE` doubles the range used for the prior, for an
#'   observation period thought to be placed at random within the true range
#'   (its detail 2; the paper's simulations do not use it).
#' * `effort` gives the number of sampling events in each time unit (sightings
#'   of the focal species or of "sampling controls", species with analogous
#'   sampling properties), so that a unit without any sampling counts as no
#'   evidence (its details 7 and 8). `ps` is then the proportion of the
#'   sampling events between the first and the last sighting that yielded the
#'   focal species (with the same `- 2` or `- 1` terms, `np` and `na` now
#'   counting events), and a unit with `n[t]` events is missed with
#'   probability `(1 - ps)^n[t]` instead of `1 - ps`. The paper says that
#'   `1 - (1 - ps)^n[t]` is substituted for `1 - ps`; that expression is the
#'   probability of at least one sighting, so the function follows the
#'   preceding sentence of the paper, where `(1 - ps)^n[t]` is the probability
#'   of failing to find the species. The range used for the prior still counts
#'   time units.
#' * `rate = "ml"` or `"posterior"` estimates `E` by the paper's Alternative
#'   Method instead of from the range: each unit after the first sighting has
#'   probability `(1 - E)^t ps` if it is a presence and `(1 - E)^t (1 - ps)` if
#'   it is an absence within the range, and an absence after the last sighting
#'   has probability `1 - (1 - E)^t + (1 - E)^t (1 - ps)` (equation 5), where
#'   `t` counts the units since the first sighting (plus the range `r` when
#'   `truncated = TRUE`, as the paper suggests). The product over the units up
#'   to `test_year` is maximised (`"ml"`), or averaged over `E` with a uniform
#'   prior (`"posterior"`, the posterior mean), and `E` is then used in
#'   equation 4. `base`, `adjust_range` and `copernican` do not enter this
#'   estimate, and it cannot be combined with `effort` or `run_based`, which
#'   the paper does not discuss for it. The absences after the last sighting
#'   enter the likelihood, so the estimate of `E` depends strongly on
#'   `test_year`: with few such absences the maximum is at or near `E = 0`
#'   (the survival term `(1 - E)^t` of every unit in the range outweighs
#'   them), and with many it approaches the range-based value. The paper does
#'   not evaluate this method in its simulations.
#'
#' @param sd A [sighting_data] object whose times are whole numbers (time
#'   units); a unit is a presence if its count is positive.
#' @param test_year Latest time unit for which a shadow value is computed, a
#'   whole number later than the last sighting.
#' @param alpha Significance level, in (0, 1), for the credible limits.
#' @param interval `"one-sided"` for an upper credible limit, or `"two-sided"`
#'   for an equal-tailed credible interval.
#' @param base First time unit at which extinction was plausible; defaults to
#'   the first sighting and cannot be later than it.
#' @param adjust_range Correct the range for sighting failures
#'   (`(np + 1) / (np - 1) * r`).
#' @param truncated If `TRUE`, the first sighting is not the first appearance of
#'   the species, which changes the sampling probability (see above).
#' @param run_based Use the sampling probabilities conditioned on the preceding
#'   unit.
#' @param dummy_presence Subtract a dummy presence from the numerator of `ps`.
#' @param copernican Double the range used to compute the prior `E`.
#' @param effort Optional number of sampling events in each time unit, a
#'   vector of non-negative whole numbers with one value for every unit from
#'   the first sighting to `test_year`, in order. Each value must be at least
#'   the number of sightings of the focal species in that unit (`sd$count`).
#' @param rate How `E` is obtained: `"range"` (default) from the observed
#'   range, `"ml"` by maximum likelihood, or `"posterior"` as the posterior
#'   mean under a uniform prior.
#' @param data_out If `TRUE`, return the shadow values as a data frame instead
#'   of the estimate.
#'
#' @return An [ede_estimate] object with `estimate` the first time unit at which
#'   the shadow value is at least 0.5 and the credible limits in `lower` and
#'   `upper` (`NA`, with a warning, when not reached by `test_year`), and the
#'   components `shadow` (a data frame with `time` and `e`), `E`, `ps`, `r`,
#'   `n_presence` and `n_absence` (time units, or sampling events when `effort`
#'   is given). With `data_out = TRUE` the data frame of shadow values.
#'
#' @references
#' Alroy, J. (2014). A simple Bayesian method of inferring extinction.
#'   Paleobiology, 40(4), 584-607. doi:10.1666/13074
#'
#' Strauss, D., & Sadler, P. M. (1989). Classical confidence intervals and
#'   Bayesian probability estimates for ends of local taxon ranges.
#'   Mathematical Geology, 21(4), 411-427.
#'
#' @seealso [weiss_marshall1999()] and [strauss1989_bayes()] for other Bayesian
#'   estimates of the end of a range.
#'
#' @examples
#' # a species seen in 14 of 50 units (about once every four), then not seen
#' times <- c(0, 4, 7, 11, 15, 18, 22, 26, 29, 33, 37, 41, 45, 49)
#' sd <- sighting_data(data.frame(time = times, count = 1))
#' alroy2014(sd, test_year = 80)
#' head(alroy2014(sd, test_year = 80, data_out = TRUE))
#' alroy2014(sd, test_year = 80, run_based = TRUE, interval = "two-sided")
#'
#' # E by maximum likelihood (the paper's Alternative Method); it depends on
#' # how long the absences after the last sighting run
#' alroy2014(sd, test_year = 200, rate = "ml")$E
#' alroy2014(sd, test_year = 200)$E
#'
#' # sampling controls: three sampling events in every unit, so that each
#' # unit after the last sighting is stronger evidence of extinction
#' alroy2014(sd, test_year = 80, effort = rep(3, 81))
#'
#' @export
alroy2014 <- function(sd, test_year, alpha = 0.05,
                      interval = c("one-sided", "two-sided"), base = NULL,
                      adjust_range = TRUE, truncated = FALSE,
                      run_based = FALSE, dummy_presence = FALSE,
                      copernican = FALSE, effort = NULL,
                      rate = c("range", "ml", "posterior"),
                      data_out = FALSE) {
  stopifnot(inherits(sd, "sighting_data"))
  check_alpha(alpha)
  interval <- match.arg(interval)
  rate <- match.arg(rate)
  pos <- sd$count > 0
  if (!any(pos)) stop("no sightings with count > 0.", call. = FALSE)
  tp <- sd$time[pos]
  if (any(tp != round(tp))) {
    stop("`sd$time` must be whole numbers (time units).", call. = FALSE)
  }
  first <- min(tp)
  last <- max(tp)
  check_test_year(test_year, last)
  if (test_year != round(test_year)) {
    stop("`test_year` must be a whole number.", call. = FALSE)
  }
  present <- unique(tp)
  np <- length(present)
  if (np < 3L) {
    stop("Alroy (2014) needs at least 3 time units with sightings.",
         call. = FALSE)
  }
  if (is.null(base)) base <- first
  if (!is.numeric(base) || length(base) != 1L || is.na(base) ||
      base != round(base) || base > first) {
    stop("`base` must be a whole number not later than the first sighting.",
         call. = FALSE)
  }

  if (!is.null(effort) && isTRUE(run_based)) {
    stop("`effort` cannot be combined with `run_based = TRUE`.", call. = FALSE)
  }
  if (rate != "range" && (!is.null(effort) || isTRUE(run_based))) {
    stop("`rate = \"", rate, "\"` cannot be combined with `effort` or ",
         "`run_based = TRUE`.", call. = FALSE)
  }

  grid <- first:last
  x <- grid %in% present
  n_t <- NULL
  if (is.null(effort)) {
    n_pres <- np
    n_abs <- sum(!x)
  } else {
    units <- first:test_year
    if (!is.numeric(effort) || anyNA(effort) || any(effort < 0) ||
        any(effort != round(effort))) {
      stop("`effort` must be non-negative whole numbers.", call. = FALSE)
    }
    if (length(effort) != length(units)) {
      stop("`effort` must have one value for every time unit from ", first,
           " to ", test_year, " (", length(units), " values); it has ",
           length(effort), ".", call. = FALSE)
    }
    focal <- vapply(units, function(u) sum(sd$count[pos & sd$time == u]),
                    numeric(1))
    if (any(effort < focal)) {
      stop("`effort` must be at least the number of sightings in each time ",
           "unit.", call. = FALSE)
    }
    in_range <- units <= last
    n_pres <- sum(focal[in_range])
    n_abs <- sum(effort[in_range]) - n_pres
    n_t <- effort[units > last]
  }
  r <- last - base + 1
  r_adj <- if (isTRUE(adjust_range)) r * (np + 1) / (np - 1) else r
  if (isTRUE(copernican)) r_adj <- 2 * r_adj

  ps <- if (isTRUE(truncated)) {
    (n_pres - 1 - dummy_presence) / (n_pres - 1 + n_abs)
  } else {
    (n_pres - 2 - dummy_presence) / (n_pres - 2 + n_abs)
  }
  big_e <- switch(rate,
    range = 1 - exp(log(0.5) / r_adj), # 1 - exp(-lambda), lambda = -log(.5) / r
    alroy_rate(x, ps, test_year - last, if (isTRUE(truncated)) r else 0,
               rate)
  )
  ps_first <- ps_next <- ps
  if (isTRUE(run_based)) {
    prev <- x[-length(x)]
    cur <- x[-1L]
    npp <- sum(prev & cur)
    npa <- sum(prev & !cur)
    nap <- sum(!prev & cur)
    naa <- sum(!prev & !cur)
    ps_first <- if (npa == 0) npp / (npp + 1) else npp / (npp + npa)
    ps_next <- if (naa == 0) nap / (nap + 1) else nap / (nap + naa)
  }

  n <- test_year - last
  e <- numeric(n)
  prior <- 0
  for (t in seq_len(n)) {
    s_t <- if (t == 1L) ps_first else ps_next
    miss <- if (is.null(n_t)) 1 - s_t else (1 - s_t)^n_t[t]
    a <- prior + (1 - prior) * big_e
    e[t] <- a / (a + (1 - prior) * (1 - big_e) * miss)
    prior <- e[t]
  }
  shadow <- data.frame(time = last + seq_len(n), e = e)
  if (isTRUE(data_out)) return(shadow)

  reach <- function(p) {
    hit <- which(e >= p)
    if (length(hit)) shadow$time[hit[1L]] else NA_real_
  }
  est <- reach(0.5)
  if (interval == "one-sided") {
    lower <- NA_real_
    upper <- reach(1 - alpha)
  } else {
    lower <- reach(alpha / 2)
    upper <- reach(1 - alpha / 2)
  }
  if (is.na(est) || is.na(upper)) {
    warning("the shadow value does not reach the required level before ",
            "`test_year`; the corresponding limit is NA.", call. = FALSE)
  }
  out <- new_ede_estimate(est, lower, upper, method = "Alroy (2014)",
                          alpha = alpha, interval_type = interval)
  out$interval_kind <- "credible"
  out$shadow <- shadow
  out$E <- big_e
  out$ps <- if (isTRUE(run_based)) c(first = ps_first, next_unit = ps_next) else ps
  out$r <- r
  out$n_presence <- n_pres
  out$n_absence <- n_abs
  out
}

#' Disappearance probability E by the Alternative Method of Alroy (2014)
#'
#' Log-likelihood of the presence-absence pattern after the first sighting
#' (equation 5 for the absences after the last sighting), maximised or averaged
#' over E with a uniform prior.
#'
#' @param x Logical presences from the first to the last sighting.
#' @param ps Sampling probability.
#' @param n_after Number of units after the last sighting up to `test_year`.
#' @param shift Added to the elapsed time `t` (the range, for a truncated
#'   record).
#' @param rate `"ml"` or `"posterior"`.
#' @noRd
alroy_rate <- function(x, ps, n_after, shift, rate) {
  t_in <- seq_along(x)[-1L] - 1 + shift   # units after the first sighting
  pres <- x[-1L]
  t_out <- length(x) - 1 + seq_len(n_after) + shift
  # presences and absences within the range (0 * log(0) taken as 0)
  const <- sum(pres) * log(ps) + if (any(!pres)) sum(!pres) * log1p(-ps) else 0
  loglik <- function(big_e) {
    l1 <- log1p(-big_e)
    sum(t_in) * l1 + const +
      rowSums(log1p(-exp(outer(l1, t_out)) * ps))  # n_after >= 1
  }
  g <- seq(0.5, 19999.5) / 2e4
  ll <- loglik(g)
  if (!any(is.finite(ll))) {
    stop("the likelihood of the record is zero for every value of E (no ",
         "embedded presences with this `ps`).", call. = FALSE)
  }
  top <- max(ll)
  if (rate == "posterior") {
    # integrate where the likelihood has mass (within exp(-50) of the maximum)
    hi <- g[min(length(g), max(which(ll - top > -50)) + 1L)]
    f <- function(b) exp(loglik(b) - top)
    num <- stats::integrate(function(b) b * f(b), 0, hi, rel.tol = 1e-10,
                            subdivisions = 1000L)$value
    den <- stats::integrate(f, 0, hi, rel.tol = 1e-10,
                            subdivisions = 1000L)$value
    return(num / den)
  }
  i <- which.max(ll)
  lo <- if (i == 1L) 0 else g[i - 1L]
  hi <- g[min(length(g), i + 1L)]
  stats::optimize(loglik, c(lo, hi), maximum = TRUE, tol = 1e-12)$maximum
}
