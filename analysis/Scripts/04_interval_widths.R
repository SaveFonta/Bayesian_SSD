# 04_interval_widths.R
#
# Average width of the 95% credible interval for delta, for the smallest trials of Table 1, averaged over the MAP design prior
#
# With the vague treatment prior, the posterior of delta = theta_T - theta_C has the width independent on th eobserved
# y_T: this because the posterior of y_T will always be a Normal, whose wideness only depends on n_T
# This mean that observing different y_T would only shift the 'location' of the interval, not its width

# Thus the average width is one integral over the marginal of y_C under the design prior

source("analysis/Scripts/01_setup.R")

level <- 0.95
extrema <- c((1 - level) / 2, 1 - (1 - level) / 2)
eps <- 1e-6

sizes <- readRDS("analysis/Output/02_robust_map_results.rds")$sizes

# width of the credible interval of delta after observing the control mean y_C (vector), for a trial of n_T and n_C patients
interval_width <- function(y_C, analysis_prior, n_T, n_C) {
  # treatment posterior: with the vague prior it is N(y_T, sigma^2 / n_T). Its centre y_T only moves the interval of
  # delta, not its width, so we center it on zero but we could have centred it everywhere.
  post_T <- mixnorm(c(1, 0, sigma / sqrt(n_T)), sigma = sigma)

  sapply(y_C, function(y) {
    post_C <- if (n_C > 0) postmix(analysis_prior, m = y, n = n_C) else analysis_prior
    CI <- qmixdiff(post_T, post_C, p = extrema)
    diff(CI)
  })
}

average_width <- function(analysis_prior, n_T, n_C) {
  # no control data (the MAP design with n_C = 0): the width does not depend on any data
  if (n_C < 1e-8) {
    return(interval_width(NA, analysis_prior, n_T, 0))
  }

  # distribution of y_C when theta_C is drawn from the MAP design prior (marginal of y_C)
  pred_C <- preddist(p_MAP, n = n_C)

  lims <- qmix(pred_C, c(eps / 2, 1 - eps / 2))

  integrate(
    function(y) interval_width(y_C = y, analysis_prior, n_T, n_C) * dmix(pred_C, y),
    lims[1],
    lims[2],
    rel.tol = 1e-6
  )$value
}


width <- sapply(seq_len(nrow(sizes)), function(i) {
  prior.i <- sizes$prior[[i]]
  average_width(analysis_priors[[prior.i]], sizes$n_T[i], sizes$n_C[i]) |> suppressMessages()
})

# the smallest trials (SC and DC) with their average width
sizes_widths <- sizes |> mutate(width = width)

saveRDS(list(sizes_widths = sizes_widths, level = level), "analysis/Output/04_interval_widths.rds")
