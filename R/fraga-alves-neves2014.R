#' Fraga Alves & Neves (2014) end-point estimator for the Gumbel domain
#'
#' Estimates the extinction time as the finite right end-point of the sighting
#' time distribution when that distribution lies in the Gumbel domain of
#' attraction: a density that vanishes at the end-point faster than any power
#' of the distance to it (for example an exponentially declining sighting rate
#' that is cut off at the extinction time). It complements [ole()] and
#' [hall_wang1999()], which assume the Weibull domain, a density that behaves
#' like a power of the distance to the end-point; the Weibull models become
#' increasingly Gumbel-like as their extremal exponent grows.
#'
#' With the sighting times ordered `t[1] > t[2] > ...` (latest first) the
#' estimate is
#' `t[1] + sum_{i = 0}^{k - 1} a[i] * (t[k + 1] - t[k + i + 1])`, with weights
#' `a[i] = (log(k + i + 1) - log(k + i)) / log(2)` that are positive and sum
#' to one. It is therefore never earlier than the last sighting, which the
#' usual estimators for the Weibull domain do not guarantee, and it uses the
#' `2k` latest sightings.
#'
#' Fraga Alves & Neves (2014) give no interval. Fraga Alves, Neves & Rosario
#' (2016) extend the estimator to the Weibull domain (extreme value index
#' `gamma < 0`) and, for `-1/2 < gamma < 0`, derive from its Weibull limit an
#' approximate one-sided upper confidence bound (their equation 14):
#' `estimate - a * (h(gamma) + k^gamma * q)`, with
#' `h(gamma) = ((2^(-gamma) - 1) / (gamma * log(2)) + 1) / gamma` (equation
#' 11) and `q = (-log(alpha))^(-gamma) / gamma`. `gamma` and the scale `a` are
#' estimated as in their equations 19-21 from the excesses of the `k` latest
#' sightings over the `(k + 1)`-th latest one, `e[i] = t[i] - t[k + 1]`: with
#' `N1 = mean(e)` and `N2 = mean(e^2)`, `gamma = 1 - 0.5 / (1 - N1^2 / N2)`
#' and `a = N1 * (1 - gamma)`. The same `k` is used for the estimate and for
#' `gamma` and `a`, as in the paper's application, which reports a single `k`.
#' Set `bound = TRUE` to compute it. When the estimated `gamma` is not in
#' `(-1/2, 0)` the limit used by the bound does not hold, and `upper` is `NA`
#' with a warning. For sighting records, `gamma` in `(-1/2, 0)` means a
#' sighting rate that falls gradually to zero at the extinction time; a
#' roughly constant rate gives `gamma` near -1, outside the range. The paper
#' gives no example that can be reproduced here (its application uses data
#' that are not published with it). The bound is approximate and converges
#' slowly when `gamma` is near 0, as the paper notes: in simulations of its
#' Beta model 4 (1000 to 5000 values, `k` from 25 to 200) we found a coverage
#' of a nominal 95% bound of 0.53-0.68 for `gamma = -0.2` and 0.85-0.93 for
#' `gamma = -0.4`.
#'
#' Each distinct sighting time counts once by default, as in [robson1964()];
#' set `events = TRUE` to count every sighting event, as [ole()] does.
#'
#' @param sd A [sighting_data] object.
#' @param k Number of top order statistics defining the high threshold, a
#'   positive integer with `2k` at most the number of sightings, or `NULL`
#'   for the largest admissible value (`floor(n / 2)`).
#' @param events If `FALSE` (default), count each distinct sighting time once;
#'   if `TRUE`, count every sighting event.
#' @param bound If `TRUE`, compute the upper confidence bound of Fraga Alves,
#'   Neves & Rosario (2016).
#' @param alpha Significance level of the bound, in (0, 1).
#'
#' @return An [ede_estimate] object with `estimate`, plus the component `k`.
#'   With `bound = TRUE`, the one-sided upper bound in `upper` and the
#'   components `gamma` and `scale` (the estimates of the extreme value index
#'   and of `a`); otherwise `lower` and `upper` are `NA`.
#'
#' @references
#' Fraga Alves, I., & Neves, C. (2014). Estimation of the finite right
#'   endpoint in the Gumbel domain. Statistica Sinica, 24(4), 1811-1835.
#'   doi:10.5705/ss.2013.183
#'
#' Fraga Alves, I., Neves, C., & Rosario, P. (2016). A general estimator for
#'   the right endpoint with an application to supercentenarian women's
#'   records. arXiv:1412.3972 (version 3).
#'
#' @seealso [hall_wang1999()] and [ole()] for the Weibull domain.
#'
#' @examples
#' sd <- sighting_data(data.frame(year = c(1900, 1904, 1909, 1911, 1913, 1918,
#'                                          1920, 1925, 1928, 1930, 1934),
#'                                sightings = 1))
#' fraga_alves_neves2014(sd)
#' fraga_alves_neves2014(sd, k = 3)
#'
#' # the upper bound of Fraga Alves, Neves & Rosario (2016) needs a sighting
#' # rate that declines towards the end of the record (for the record above
#' # the estimated index is below -1/2 and the bound would be NA)
#' declining <- c(1901:1910, 1912:1915, 1917, 1918, 1920, 1921, 1923, 1925,
#'                1927, 1929, 1931, 1934, 1937, 1940, 1944, 1950, 1958)
#' sd2 <- sighting_data(data.frame(year = declining, sightings = 1))
#' fraga_alves_neves2014(sd2, k = 14, bound = TRUE)
#'
#' @export
fraga_alves_neves2014 <- function(sd, k = NULL, events = FALSE,
                                  bound = FALSE, alpha = 0.05) {
  stopifnot(inherits(sd, "sighting_data"))
  if (isTRUE(bound)) check_alpha(alpha)
  t <- evt_times(sd, events)
  n <- length(t)
  if (n < 2L) {
    stop("Fraga Alves & Neves (2014) needs at least 2 sighting times; the ",
         "record has ", n, ".", call. = FALSE)
  }
  k <- evt_k(k, n, kmin = 1L, default = n %/% 2L,
             label = "Fraga Alves & Neves (2014)", kmax = n %/% 2L)
  i <- 0:(k - 1L)
  a <- (log(k + i + 1L) - log(k + i)) / log(2)
  estimate <- t[1L] + sum(a * (t[k + 1L] - t[k + i + 1L]))
  if (!isTRUE(bound)) {
    out <- new_ede_estimate(estimate, method = "Fraga Alves & Neves (2014)",
                            alpha = NA_real_, interval_type = "two-sided")
    out$k <- k
    return(out)
  }

  # Fraga Alves, Neves & Rosario (2016), equations 11, 14 and 19-21
  e <- t[seq_len(k)] - t[k + 1L]
  n1 <- mean(e)
  n2 <- mean(e^2)
  gamma <- 1 - 0.5 / (1 - n1^2 / n2)
  scale <- n1 * (1 - gamma)
  upper <- NA_real_
  if (is.finite(gamma) && gamma > -0.5 && gamma < 0) {
    h <- ((2^(-gamma) - 1) / (gamma * log(2)) + 1) / gamma
    q <- (-log(alpha))^(-gamma) / gamma
    upper <- estimate - scale * (h + k^gamma * q)
  } else {
    warning("the estimated extreme value index (", signif(gamma, 3), ") is ",
            "not in (-1/2, 0), where the bound of Fraga Alves, Neves & ",
            "Rosario (2016) holds; `upper` is NA.", call. = FALSE)
  }
  out <- new_ede_estimate(estimate, upper = upper,
                          method = "Fraga Alves, Neves & Rosario (2016)",
                          alpha = alpha, interval_type = "one-sided")
  out$k <- k
  out$gamma <- gamma
  out$scale <- scale
  out
}
