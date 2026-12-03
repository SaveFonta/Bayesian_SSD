#' Sample size of a two arm trial with borrowed controls to achieve a target average power
#'
#' * `ssize_arm2S()` finds the smallest trial in one of three ways: for a fixed allocation ratio
#'   `n1 / n2` (argument `ratio`), for a fixed treatment arm `n1`, or for a fixed control arm `n2`.
#' * `ssize_alloc2S()` finds, for a total `n`, the allocation with the highest average power.
#' * `ssize_total2S()` finds the smallest total `n` whose best allocation, from `ssize_alloc2S()`, reaches the
#'   target power.
#'
#' @inheritParams avgoc2S
#' @param delta The planned effect `theta_1 - theta_2` at which the average power is evaluated
#'   (negative if lower values are better), as in the function returned by [avgoc2S()].
#' @param avgPower Target average power.
#' @param ratio Allocation ratio `n1 / n2`.
#' @param n1 Fixed size of the treatment arm (the search is over `n2`, starting at zero concurrent
#'   controls, that is borrowing only).
#' @param n2 Fixed size of the control arm (the search is over `n1`).
#' @param n Total sample size `n1 + n2`.
#' @param n_max Largest size searched. `NA` is returned if the target is not reached.
#' @param tol Tolerance on the sample size passed to [stats::uniroot()] and [stats::optimize()].
#' @param ... Further arguments passed to [avgoc2S()].
#'
#' @return `ssize_arm2S()` returns a one row data frame with `n1`, `n2`, `n_total`, `ratio` and the
#'   achieved `avg_power`. `ssize_alloc2S()` and `ssize_total2S()` return the same columns for the best
#'   allocation.
#'
#' @examples
#' library(RBesT)
#' sigma <- 88
#' prior_c <- mixnorm(c(1, -50, sigma / sqrt(20)), sigma = sigma, param = "ms")
#' prior_t <- mixnorm(c(1, -50, 8800), sigma = sigma, param = "ms")
#' crit <- decision2S(pc = 0.95, qc = 0, lower.tail = TRUE)
#' \donttest{
#' # smallest trial with two treated per control, aligned design prior, effect 60
#' ssize_arm2S(prior_t, prior_c, crit, delta = -60, design_prior2 = prior_c, ratio = 2)
#' # with 24 treated patients fixed, how many concurrent controls are needed
#' ssize_arm2S(prior_t, prior_c, crit, delta = -60, design_prior2 = prior_c, n1 = 24)
#' # smallest total sample size, with its best allocation
#' ssize_total2S(prior_t, prior_c, crit, delta = -60, design_prior2 = prior_c)
#' }
#' @name ssize2S
NULL

#' @rdname ssize2S
#' @export
ssize_arm2S <- function(
  prior1,
  prior2,
  decision,
  delta,
  design_prior2,
  avgPower = 0.8,
  ratio = NULL,
  n1 = NULL,
  n2 = NULL,
  n_max = 1000,
  tol = 1e-3, # we are fine for a tolerance up to 0.001 since it is a sample size, and we report only two decimals in the paper
  ...
) {
  checkmate::assert_number(avgPower, lower = 0, upper = 1)
  checkmate::assert_number(n_max, lower = 1)

  null_count <- is.null(ratio) + is.null(n1) + is.null(n2)
  if (null_count != 2) {
    stop(
      "Give exactly one of 'ratio' (fixed allocation ratio n1 / n2), 'n1' (fixed treatment arm), ",
      "or 'n2' (fixed control arm)."
    )
  }
  avg_power <- make_avg_power(prior1, prior2, decision, delta, design_prior2, ...)

  if (!is.null(ratio)) {
    checkmate::assert_number(ratio, lower = 0, finite = TRUE)
    # search over the control arm, the treatment arm follows from the ratio. The search starts at one patient
    gap <- function(x) avg_power(n1 = ratio * x, n2 = x) - avgPower
    n2_star <- smallest_root(gap, lo = 1, hi = n_max, tol = tol)
    n1_star <- ratio * n2_star
  } else if (!is.null(n1)) {
    checkmate::assert_number(n1, lower = 0, finite = TRUE)
    # search over n_C with the n_T fixed.
    gap <- function(x) avg_power(n1 = n1, n2 = x) - avgPower
    # if gap(0) >= 0, mean that with 0 controls, already met the target
    n2_star <- if (gap(0) >= 0) 0 else smallest_root(gap, lo = 0, hi = n_max, tol = tol)
    n1_star <- if (is.na(n2_star)) NA_real_ else n1
  } else {
    checkmate::assert_number(n2, lower = 0, finite = TRUE)

    ## search over n_T with the n_C fixed.
    # a trial needs at least one treated patient (RBesT::oc2S does not accept n1 = 0), so the search starts at one
    #  Also... a trial with zero treated does not make any sense.

    gap <- function(x) avg_power(n1 = x, n2 = n2) - avgPower
    n1_star <- smallest_root(gap, lo = 1, hi = n_max, tol = tol)
    n2_star <- if (is.na(n1_star)) NA_real_ else n2
  }
  power_star <- if (is.na(n1_star)) NA_real_ else avg_power(n1_star, n2_star)
  data.frame(
    n1 = n1_star,
    n2 = n2_star,
    n_total = n1_star + n2_star,
    ratio = n1_star / n2_star,
    avg_power = power_star
  )
}

#' @rdname ssize2S
#' @export
ssize_alloc2S <- function(prior1, prior2, decision, delta, design_prior2, n, tol = 1e-3, ...) {
  checkmate::assert_number(n, lower = 0, finite = TRUE)
  avg_power <- make_avg_power(prior1, prior2, decision, delta, design_prior2, ...)
  best_allocation(avg_power, n, tol)
}

#' @rdname ssize2S
#' @export
ssize_total2S <- function(
  prior1,
  prior2,
  decision,
  delta,
  design_prior2,
  avgPower = 0.8,
  n_max = 1000,
  tol = 1e-3,
  ...
) {
  checkmate::assert_number(avgPower, lower = 0, upper = 1)
  checkmate::assert_number(n_max, lower = 1)
  avg_power <- make_avg_power(prior1, prior2, decision, delta, design_prior2, ...)

  # the best achievable average power never decreases with the total n, so the smallest total is
  # the root of best power minus target
  gap <- function(x) best_allocation(avg_power, n = x, tol)$avg_power - avgPower
  n_star <- smallest_root(gap, lo = 1, hi = n_max, tol = tol)

  if (is.na(n_star)) {
    return(data.frame(
      n1 = NA_real_,
      n2 = NA_real_,
      n_total = NA_real_,
      ratio = NA_real_,
      avg_power = NA_real_
    ))
  }
  best_allocation(avg_power, n_star, tol) #call again best_allocation so that output is same format
}


### HELPERS ----

# Builds the function avg_power(n1, n2): the average power of the trial (n1, n2) at the effect
# delta. Every trial is calculated once and remembered in the internal cache.
make_avg_power <- function(prior1, prior2, decision, delta, design_prior2, ...) {
  checkmate::assert_number(delta, finite = TRUE)
  cache <- new.env()

  out <- function(n1, n2) {
    key <- paste(n1, n2)
    if (is.null(cache[[key]])) {
      f <- avgoc2S(
        prior1,
        prior2,
        n1,
        n2,
        decision,
        delta = delta,
        design_prior2 = design_prior2,
        ...
      )
      cache[[key]] <- f(delta)
    }
    cache[[key]]
  }

  return(out)
}


# gap(x) is the function avgPower(...) - target. It increases with the sample size.
# if gap(lo) already larger than 0, return the lower bound.
# if gap(hi) smaller than 0, return NA
smallest_root <- function(gap, lo, hi, tol) {
  g_lo <- gap(lo)
  if (g_lo >= 0) {
    return(lo)
  }
  g_hi <- gap(hi)
  if (g_hi < 0) {
    return(NA_real_)
  }
  stats::uniroot(gap, lower = lo, upper = hi, f.lower = g_lo, f.upper = g_hi, tol = tol)$root
}


# The best allocation of a total n:
# find the n1 in (0, n] with the highest average power.
#  optimize never
# evaluates the end points (0 and n), so we check the allocation without concurrent controls (n1 = n, n2 = 0) at the end.
best_allocation <- function(avg_power, n, tol) {
  opt <- stats::optimize(
    function(a) avg_power(a, n - a),
    interval = c(0, n),
    maximum = TRUE,
    tol = tol
  )
  n1 <- opt$maximum
  best_power <- opt$objective

  # optimize doesn't chekc the end points. SO n2 = 0, the case with no concurrent controls, is not evaluated bz optimize
  # thus we check it by hand.
  power_no_controls <- avg_power(n, 0)
  if (power_no_controls >= best_power) {
    n1 <- n
    best_power <- power_no_controls
  }

  data.frame(n1 = n1, n2 = n - n1, n_total = n, ratio = n1 / (n - n1), avg_power = best_power)
}
