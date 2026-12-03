#' Average power and average type I error rate of a two arm trial
#'
#' Average type I error and average power of a two arm trial with a normal
#' outcome (known standard deviation) when the control mean is averaged over a
#' design prior. For a fixed effect `delta`, the average power is
#' \deqn{\mathrm{avgPower}(\delta) = \int \Pr(\mathrm{success} \mid \theta_C,
#' \theta_T = \theta_C + \delta)\, p(\theta_C)\, d\theta_C,}
#' and the average type I error is the same quantity at the null effect.
#' It complements [RBesT::oc2S()], which returns the conditional probability of success
#' for fixed values of both means.
#'
#'
#' @section Convention:
#' As in RBesT, arm 1 is the treatment arm and arm 2 the control arm, and the
#' effect is `delta = theta_1 - theta_2`, so the true treatment mean is
#' `theta_1 = theta_2 + delta`. The decision rule is a [RBesT::decision2S()]
#' object on the scale `theta_1 - theta_2`. If lower values are better, use
#' `lower.tail = TRUE` and a negative `delta` for the effect of interest.
#' A dual criterion is a `decision2S` rule with two conditions, for example
#' `decision2S(pc = c(0.95, 0.5), qc = c(0, -50), lower.tail = TRUE)`, and
#' needs no further argument.
#'
#' @param prior1 Analysis prior of the treatment arm, a normal mixture
#'   ([RBesT::mixnorm()]).
#' @param prior2 Analysis prior of the control arm, a normal mixture.
#' @param n1 Sample size of the treatment arm.
#' @param n2 Sample size of the control arm.
#' @param decision Decision rule, a [RBesT::decision2S()] object.
#' @param delta Default effect `theta_1 - theta_2` of the returned function.
#' @param design_prior2 Design prior of the control mean `theta_2`, a normal
#'   mixture.
#' @param eps Truncation of the tails of the design prior for the numerical
#'   integration, also passed to [RBesT::oc2S()].
#' @param rel.tol Relative tolerance of the numerical integration over the design prior, passed to
#'   [stats::integrate()]. Default is the same as [stats::integrate()].
#' @param subdivisions Maximum number of subintervals of the numerical integration, passed to
#'   [stats::integrate()]. Default is the same as [stats::integrate()].
#' @param ... Further arguments passed to [RBesT::oc2S()]. The known
#'   standard deviation of one observation is the reference scale stored in `prior1` and
#'   `prior2`: set it with `mixnorm(..., sigma = )` or `sigma(prior) <- value`.
#'
#' @return A function `function(delta_new = delta, design_prior2_new = design_prior2)`
#'   that returns the average probability of success for each value of
#'   `delta_new` (the true effect, a numeric vector) under the design prior
#'   `design_prior2_new`.
#'
#' @examples
#' library(RBesT)
#' # Crohn's disease style example, lower values are better
#' sigma <- 88
#' prior_control <- mixnorm(c(1, -50, sigma / sqrt(20)), sigma = sigma, param = "ms")
#' prior_treat <- mixnorm(c(1, -50, 8800), sigma = sigma, param = "ms")
#' crit <- decision2S(pc = 0.95, qc = 0, lower.tail = TRUE)
#' f <- avgoc2S(prior_treat, prior_control, n1 = 24, n2 = 12, decision = crit,
#'   delta = 0, design_prior2 = prior_control)
#' f(0)    # average type I error, equals 0.05 for aligned priors
#' f(-60)  # average power at an effect of 60 in the favourable direction
#'
#' @export
avgoc2S <- function(prior1, prior2, n1, n2, decision, ...) {
  UseMethod("avgoc2S")
}

#' @export
avgoc2S.default <- function(prior1, ...) {
  stop(
    "'avgoc2S' is only available for normal mixture priors (class 'normMix'), got class ",
    paste(class(prior1), collapse = "/"),
    "."
  )
}

#' @rdname avgoc2S
#' @export
avgoc2S.normMix <- function(
  prior1,
  prior2,
  n1,
  n2,
  decision,
  delta,
  design_prior2,
  eps = 1e-6,
  rel.tol = .Machine$double.eps^0.25, # copied from stats::integrate() default
  subdivisions = 100L, # copied from stats::integrate() default
  ...
) {
  assert_avgoc2S_args(prior1, prior2, n1, n2, decision, delta, design_prior2, eps, list(...))

  # the reference standard deviations are read from the priors and given to oc2S,
  # otherwise oc2S prints the default reference scale of each prior
  sigma1 <- prior_sigma(prior1, "prior1")
  sigma2 <- prior_sigma(prior2, "prior2")

  # the decision boundary is found by the RBesT default (RBesT.decision2S_boundary = "adaptive"). In RBesT 1.12.0
  # it could miss a bend of the boundary with mixture priors, fixed in 1.12-1, so the package requires RBesT >= 1.12.1

  # closure for conditional probability of success of RBesT
  oc_fun <- RBesT::oc2S(
    prior1,
    prior2,
    n1,
    n2,
    decision,
    sigma1 = sigma1,
    sigma2 = sigma2,
    eps = eps,
    ...
  )

  # warm up cache at the extremes of theta_1 and theta_2
  lim2_range <- RBesT::qmix(design_prior2, c(eps / 2, 1 - eps / 2))
  lim1_range <- lim2_range + delta
  invisible(oc_fun(lim1_range, lim2_range))
  # we know y_1 ~ N(theta_1, SEM_1), so in theory we should warm up cache for y_1 not for theta1
  # this is not necessary cause inside oc2s this is already handled

  # average over the design prior
  integrate_one <- function(d, design_prior2_new) {
    # the integral over the design prior of the conditional probability of success, between the
    # eps / 2 and 1 - eps / 2 quantiles of the design prior.
    lims <- RBesT::qmix(design_prior2_new, c(eps / 2, 1 - eps / 2))

    res <- stats::integrate(
      function(x) oc_fun(x + d, x) * RBesT::dmix(design_prior2_new, x),
      lower = lims[1],
      upper = lims[2],
      rel.tol = rel.tol,
      subdivisions = subdivisions,
      stop.on.error = FALSE
    )
    # integrate() did not reach its own tolerance (default relative tolerance of about 1e-4)
    if (res$message != "OK") {
      warning(
        "the integral over the design prior did not converge (",
        res$message,
        "), estimated error ",
        signif(res$abs.error, 2),
        ". Try a larger 'subdivisions' (now ",
        subdivisions,
        ") or a looser 'rel.tol' (now ",
        signif(rel.tol, 2),
        ")."
      )
    }
    res$value
  }

  # output function
  design_fun <- function(delta_new = delta, design_prior2_new = design_prior2) {
    checkmate::assert_numeric(delta_new, any.missing = FALSE)
    checkmate::assert_class(design_prior2_new, "normMix")

    vapply(delta_new, integrate_one, numeric(1), design_prior2_new = design_prior2_new)
  }

  design_fun
}

# Argument checks, kept out of the main function so that the main function stays short.
assert_avgoc2S_args <- function(prior1, prior2, n1, n2, decision, delta, design_prior2, eps, dots) {
  checkmate::assert_class(prior2, "normMix")
  checkmate::assert_class(design_prior2, "normMix")
  checkmate::assert_class(decision, "decision2S")

  if (!identical(attr(decision, "link"), "identity")) {
    stop(
      "'decision' must use link = \"identity\" for a normal endpoint, got \"",
      attr(decision, "link"),
      "\". Use decision2S(..., link = \"identity\")."
    )
  }
  # only one sided rules: a single criterion, or a dual criterion with both conditions in the
  # same direction
  if (!inherits(decision, "decision2S_1sided")) {
    stop(
      "'avgoc2S' supports one sided rules only (a single or a dual criterion, with all ",
      "conditions in the same direction). Use one value of lower.tail in decision2S()."
    )
  }

  checkmate::assert_number(n1, lower = 0, finite = TRUE)
  checkmate::assert_number(n2, lower = 0, finite = TRUE)
  checkmate::assert_number(delta, finite = TRUE)
  checkmate::assert_number(eps, lower = 0, upper = 0.5)

  # the reference standard deviation is read from the priors, so it has to be stored there
  if (any(c("sigma1", "sigma2") %in% names(dots))) {
    stop(
      "Define the reference standard deviation in the priors, with mixnorm(..., sigma = ) or ",
      "sigma(prior) <- value, not as an argument."
    )
  }
  invisible(TRUE)
}

# Reference standard deviation of one observation, stored in the prior (RBesT::sigma).
prior_sigma <- function(prior, name) {
  value <- RBesT::sigma(prior)
  if (is.null(value)) {
    stop(
      "'",
      name,
      "' has no reference standard deviation. Set it with ",
      "mixnorm(..., sigma = ) or sigma(",
      name,
      ") <- value."
    )
  }
  checkmate::assert_number(value, lower = 0, finite = TRUE, .var.name = paste0("sigma of ", name))
  value
}
