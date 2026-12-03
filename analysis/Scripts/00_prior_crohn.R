# 00_prior_crohn.R
# MAP prior of the Crohn's disease placebo arm, from six historical studies (RBesT::crohn), sigma = 88
#
# Endpoints:
# * original, in RBesT::crohn: the change from baseline in CDAI.
#   lower values are better and the placebo means are negative (about -50).
# * paper: the reduction in CDAI, that is minus the change. Higher
#   values are better, so the treatment effect delta = theta_T - theta_C is positive when the treatment
#   works, and the placebo mean is about +50.
# The MAP prior is fitted on the original endpoint and then converted.

suppressMessages(library(RBesT))
options(RBesT.MC.control = list(adapt_delta = 0.999)) # very small steps, more precision

# ---- data (original endpoint: change in CDAI) ---------------------------------------------
sigma <- 88
dat <- crohn
dat$y.se <- sigma / sqrt(dat$n)

# ---- MAP prior on the original endpoint ---------------------------------------------------
# beta is prior on overall mean ~ N(0, sigma^2), tau ~ HalfNormal(sigma / 2).
# 20000 iterations per chain, 2000 of them warm up. Done for 4 chains, thin = 1 so no samples are thrown away
set.seed(1)
gmap <- gMAP(
  cbind(y, y.se) ~ 1 | study,
  weights = n,
  data = dat,
  family = gaussian,
  beta.prior = cbind(0, sigma),
  tau.dist = "HalfNormal",
  tau.prior = cbind(0, sigma / 2),
  iter = 20000,
  warmup = 2000,
  thin = 1,
  chains = 4
)

p_MAP_change <- automixfit(gmap, Nc = 3)

# Fit obtained (change in CDAI):
#   comp1       comp2       comp3
# w   0.5145350   0.3871329   0.0983321
# m -51.7221677 -47.0455177 -50.8299056
# s  18.2504439   7.2570269  42.2110864

# Our endpoint is not change in CDAI, but REDUCTION in CDAI. Let's flip the signs:

pm <- unclass(p_MAP_change)
p_MAP <- mixnorm(
  c(pm["w", 1], -pm["m", 1], pm["s", 1]),
  c(pm["w", 2], -pm["m", 2], pm["s", 2]),
  c(pm["w", 3], -pm["m", 3], pm["s", 3]),
  sigma = sigma,
  param = "ms"
)

# prior used for the rest of the paper:
saveRDS(p_MAP, "analysis/Output/00_prior_crohn.rds")

# MAYBE in future, add a sensitivity analysis on tau.prior and tau.dist and beta.prior. Not now
