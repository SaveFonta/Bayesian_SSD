# 03_drift_results.R
#
# Needs 02_robust_map_results.R (the designs) since take those designs
#   CORES=28 Rscript analysis/Scripts/03_drift_results.R

source("analysis/Scripts/01_setup.R")
library(tidyr)

cores <- as.integer(Sys.getenv("CORES", "4"))
priors <- analysis_priors[c("MAP", "robust_0.2", "robust_0.35", "robust_0.5", "vague")]


# ---- I need the design from Table 1 (the smallest each analysis prior) and the best allocations of a fixed total (from Table 2):
# 40 patients under the SC and 100 under the DC, which needs many more patients ------------------
robust_map_results <- readRDS("analysis/Output/02_robust_map_results.rds")

sizes <- robust_map_results$sizes
fixed <- robust_map_results$splits |> filter((rule == "SC" & N == 40) | (rule == "DC" & N == 100))

designs <- bind_rows(
  smallest = sizes,
  fixed = fixed,
  .id = "set"
) |>
  select(set, rule, prior, n_T, n_C)

# the cases of the three sections below: the designs above (set, rule, analysis prior), without their sample sizes
design_cases <- designs |> select(set, rule, prior)


# ---- The design priors ------------------------------------------------------------------------------------
# the weights, means and standard deviations of the three components of the MAP prior
w <- unclass(p_MAP)["w", ]
m <- unclass(p_MAP)["m", ]
s <- unclass(p_MAP)["s", ]

# the MAP prior with the means moved by `shift` and the standard deviations multiplied by `scale`
modified_MAP <- function(shift = 0, scale = 1) {
  mixnorm(
    c(w[1], m[1] + shift, scale * s[1]),
    c(w[2], m[2] + shift, scale * s[2]),
    c(w[3], m[3] + shift, scale * s[3]),
    sigma = sigma,
    param = "ms"
  )
}

# The best and the worst historical control study, on the reduction scale (RBesT::crohn has the change in CDAI).
studies <- crohn |>
  mutate(mean = -y, se = sigma / sqrt(n))

best <- studies[which.max(studies$mean), ]
#    study  n   y mean   se
#  APhTh04 25 -90   90 17.6

# NOTE--> in Best's paper, for the skeptical, they say se = 25.
# they are wrong.

worst <- studies[which.min(studies$mean), ]
#   study   n   y mean       se
#  NEJM07 328 -36   36 4.858987

named_design_priors <- list(
  MAP = p_MAP,
  Dirac = mixnorm(c(1, mu_A, 1e-10), sigma = sigma, param = "ms"),
  skeptical = mixnorm(c(1, best$mean, best$se), sigma = sigma, param = "ms"),
  optimistic = mixnorm(c(1, worst$mean, worst$se), sigma = sigma, param = "ms")
)


# ---- The avgT1E and the avgPower of a design when the true control mean follows `design_prior` -----------------
# case is the individual row of design_cases
evaluate_design <- function(case, design_prior) {
  design <- designs |> filter(set == case$set, rule == case$rule, prior == case$prior)

  oc <- avgoc2S(
    prior_T,
    priors[[case$prior]],
    design$n_T,
    design$n_C,
    crit[[case$rule]],
    delta = delta,
    design_prior2 = design_prior
  )

  data.frame(n_T = design$n_T, n_C = design$n_C, avgT1E = oc(0), avgPower = oc(delta))
}


### Actual evaluation

# ---- Shifted design prior -----------------------------------------------------------------------------------
# One case: a design and a shift of the design prior.
shifted_case <- function(case) {
  evaluate_design(case, modified_MAP(shift = case$shift))
}

shifted <- expand_grid(design_cases, shift = seq(-30, 30, by = 5)) |> # every design with every shift
  run_rows(shifted_case, cores)


# ---- Scaled design prior ------------------------------------------------------------------------------------
# One case: a design and a factor for the standard deviations of the design prior.
scaled_case <- function(case) {
  evaluate_design(case, modified_MAP(scale = case$scale))
}

# factors evenly spaced on the log scale from 0.5 to 10, plus 1, 2 and 5: the figures draw them as smooth curves
scale_grid <- sort(unique(c(exp(seq(log(0.5), log(10), length.out = 25)), 1, 2, 5)))
scaled <- expand_grid(design_cases, scale = scale_grid) |> # every design with every factor
  run_rows(scaled_case, cores)


# ---- Other design priors ------------------------------------------------------------------------------------
# One case: a design and the name of a design prior (MAP, Dirac, skeptical or optimistic).
switched_case <- function(case) {
  evaluate_design(case, named_design_priors[[case$design]])
}

switched <- expand_grid(design_cases, design = names(named_design_priors)) |> # every design with every design prior
  run_rows(switched_case, cores)


# ---- Save ---------------------------------------------------------------------------------------------------
saveRDS(
  list(
    shifted = shifted,
    scaled = scaled,
    switched = switched,
    studies = list(best = best, worst = worst)
  ),
  "analysis/Output/03_drift_results.rds"
)
cat("done\n")
