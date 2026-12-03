# 02_robust_map_results.R

#   sizes  : smallest trial for each analysis prior (ssize_total2S). All sample sizes are decimals, not rounded
#   splits : best allocation of a fixed total n = 60, 40, 20 (ssize_alloc2S)
#   few    : smallest n_T for a given number of controls (ssize_arm2S), SC with 0 to 20 controls and
#            DC with 20 to 100 controls (NA when no n_T reaches the power)
#   ess    : ESS shortcut, only for SC
#
#   CORES=28 Rscript analysis/Scripts/02_robust_map_results.R

source("analysis/Scripts/01_setup.R")

t_start <- Sys.time() # timer: the time is printed after each table and at the end
elapsed <- function(label) {
  cat(
    label,
    ": ",
    format(round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)),
    " minutes since the start\n",
    sep = ""
  )
}
library(tidyr)

power <- 0.80
cores <- as.integer(Sys.getenv("CORES", "4")) # 4 if no CORES environment variable specified

# the analysis priors of the tables, and the 3 ESS methods  ways of turning the ESS of a prior into a number of patients
priors <- analysis_priors[c("MAP", "robust_0.2", "robust_0.35", "robust_0.5", "vague")]
ess_methods <- c("elir", "moment", "morita")

# Every section below has the same three steps: a grid with the cases to compute (one row each),
# a function that computes one case, and run_rows(), which runs the function on every row of the grid parallelizing, and add the results to the original df

# ---- Table 1: the smallest trial for each rule and analysis prior --------------------------------------
smallest_trial <- function(case) {
  analysis_prior <- priors[[case$prior]]
  rule <- crit[[case$rule]]

  smallest <- ssize_total2S(
    prior_T,
    analysis_prior,
    rule,
    delta = delta,
    design_prior2 = p_MAP,
    avgPower = power
  )
  oc <- avgoc2S(
    prior_T,
    analysis_prior,
    smallest$n1,
    smallest$n2,
    rule,
    delta = delta,
    design_prior2 = p_MAP
  )

  data.frame(
    n_T = smallest$n1,
    n_C = smallest$n2,
    N = smallest$n_total,
    avgT1E = oc(0),
    avgPower = oc(delta)
  )
}

sizes <- expand_grid(rule = names(crit), prior = names(priors)) |>
  run_rows(smallest_trial, cores)
elapsed("table 1, the smallest trials")


# ---- Table 2: the best allocation of a fixed total of patients ------------------------------------------------
best_split <- function(case) {
  analysis_prior <- priors[[case$prior]]
  rule <- crit[[case$rule]]

  split <- ssize_alloc2S(
    prior_T,
    analysis_prior,
    rule,
    delta = delta,
    design_prior2 = p_MAP,
    n = case$N
  )

  data.frame(n_T = split$n1, n_C = split$n2, avgPower = split$avg_power)
}

# the DC needs many more patients than the SC, so its totals are larger
splits <- bind_rows(
  expand_grid(rule = "SC", prior = names(priors), N = c(60, 40, 20)),
  expand_grid(rule = "DC", prior = names(priors), N = c(100, 80, 60))
) |>
  run_rows(best_split, cores)
elapsed("table 2, the best splits")


# ---- Table 3: the treated patients needed with a given number of controls -----------------------------------
# The grid of controls is small for the SC and large for the DC, which needs many more patients.
treated_needed <- function(case) {
  analysis_prior <- priors[[case$prior]]
  rule <- crit[[case$rule]]

  needed <- tryCatch(
    ssize_arm2S(
      prior_T,
      analysis_prior,
      rule,
      delta = delta,
      design_prior2 = p_MAP,
      avgPower = power,
      n2 = case$n_C
    ),
    error = function(e) data.frame(n1 = NA_real_)
  ) # NA when no number of treated patients is enough

  data.frame(n_T = needed$n1)
}

few <- bind_rows(
  expand_grid(rule = "SC", prior = names(priors), n_C = c(0, 5, 10, 15, 20)),
  expand_grid(rule = "DC", prior = names(priors), n_C = c(20, 40, 60, 80, 100))
) |>
  run_rows(treated_needed, cores)
elapsed("table 3, the treated needed")


# ---- Table 4: the ESS shortcut -------------------------------------------------------------------------------
# Constant K of the closed form power condition (single criterion).
K <- sigma^2 * (qnorm(0.95) + qnorm(power))^2 / delta^2

# The closed form design for a prior worth n_A patients: n = 4K - n_A up to the limit n_A = 2K,
# and beyond it no concurrent control and n_T = K n_A / (n_A - K). Sample sizes are decimals.

design_from_ess <- function(n_A) {
  if (n_A <= 2 * K) {
    N <- 4 * K - n_A
    n_T <- 2 * K
  } else {
    N <- K * n_A / (n_A - K)
    n_T <- N
  }
  data.frame(N = N, n_T = n_T, n_C = max(0, N - n_T))
}

# The design of the shortcut, and what its power really is when evaluated exactly.
shortcut_design <- function(case) {
  analysis_prior <- priors[[case$prior]]

  n_A <- ess(analysis_prior, method = case$method)
  design <- design_from_ess(n_A)

  avg_power <- avgoc2S(
    prior_T,
    analysis_prior,
    design$n_T,
    design$n_C,
    crit$SC,
    delta = delta,
    design_prior2 = p_MAP
  )(delta)

  data.frame(ESS = n_A, design, avgPower = avg_power)
}

ess_shortcut <- expand_grid(
  rule = "SC",
  prior = setdiff(names(priors), "vague"),
  method = ess_methods
) |>
  run_rows(shortcut_design, cores)
elapsed("table 4, the ESS shortcut")


# ---- Save ---------------------------------------------------------------------------------------------------
saveRDS(
  list(
    sizes = sizes,
    splits = splits,
    few = few,
    ess = ess_shortcut,
    K = K,
    elapsed_mins = as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  ),
  "analysis/Output/02_robust_map_results.rds"
)
elapsed("done")
