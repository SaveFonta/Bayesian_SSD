#' avgPowerSSD: average power and sample size for trials borrowing historical controls
#'
#' Two arm trials with a normal outcome (known standard deviation) that borrow
#' historical controls through a robust meta-analytic-predictive
#' (MAP) mixture prior on the control mean. The package computes the average type
#' I error (avgT1E) and the average power (avgPower) over a design prior on the
#' control mean and the sample size calculation for a target average power:
#' `ssize_total2S()`, `ssize_alloc2S()` and `ssize_arm2S()`.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom stats dnorm pnorm qnorm integrate uniroot
NULL
