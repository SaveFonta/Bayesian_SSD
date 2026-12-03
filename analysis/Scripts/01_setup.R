# 01_setup.R

suppressMessages({
  library(RBesT)
  library(dplyr)
  devtools::load_all("pkg", quiet = TRUE) # load the package for avgOC and ssize functions
})


# ----  Inputs ----------------------------------------------------------------------------
sigma <- 88
mu_A <- 50
delta <- 60
DV <- 50


# ---- Analysis priors on the control mean -----------------------------------------------
# MAP prior of the placebo reduction in CDAI
p_MAP <- readRDS("analysis/Output/00_prior_crohn.rds")

analysis_priors <- list(
  normal = mixnorm(c(1, mu_A, sigma / sqrt(20)), sigma = sigma, param = "ms"),
  MAP = p_MAP,
  robust_0.2 = robustify(p_MAP, 0.2, mean = mu_A),
  robust_0.35 = robustify(p_MAP, 0.35, mean = mu_A),
  robust_0.5 = robustify(p_MAP, 0.5, mean = mu_A),
  vague = mixnorm(c(1, mu_A, 100 * sigma), sigma = sigma, param = "ms")
)

# analysis prior on the treatment arm: vague
prior_T <- mixnorm(c(1, mu_A, 100 * sigma), sigma = sigma, param = "ms")


# ---- Decision rules --------------------------------------------------------------------
# SC : P(delta > 0 | data) >= 0.95
# DC : the same, and also P(delta > DV | data) >= 0.5 (the posterior median exceeds DV)
crit <- list(
  SC = decision2S(pc = 0.95, qc = 0, lower.tail = FALSE),
  DC = decision2S(pc = c(0.95, 0.5), qc = c(0, DV), lower.tail = FALSE)
)


# ---- Utils functions -----------------------------------------------------------
# `cases` is a table with one row per case to compute, and `fun` computes one case: it receives a row of the table
# and returns a data frame with the results.

run_rows <- function(cases, fun, cores) {
  # row i of the table, apply the function and attach the result to the case row again
  compute_row <- function(i) {
    case <- cases[i, ]
    bind_cols(case, fun(case))
  }

  results <- parallel::mclapply(
    seq_len(nrow(cases)),
    compute_row,
    mc.cores = cores,
    mc.preschedule = FALSE
  )

  # should never happen
  failed <- !vapply(results, is.data.frame, logical(1))
  if (any(failed)) {
    stop("failed rows: ", paste(which(failed), collapse = ", "))
  }

  results |> bind_rows() |> as.data.frame()
}
