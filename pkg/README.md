# avgPowerSSD

Average power and average type I error rate of two arm trials that borrow historical controls, averaged
over a design prior on the control mean, and the sample size calculation for a target average power.
Builds on the [RBesT](https://opensource.nibr.com/RBesT/) package.

| Function | Returns |
|---|---|
| `avgoc2S()` | the average power and average type I error rate, as a function of the true effect |
| `ssize_total2S()` | the smallest total sample size reaching a target average power, with its best allocation |
| `ssize_alloc2S()` | the best allocation of a given total sample size |
| `ssize_arm2S()` | the smallest size of one arm for a given other arm or allocation ratio |

## Example

```r
# install.packages("remotes")
remotes::install_github("SaveFonta/Bayesian_SSD", subdir = "pkg")

library(RBesT)         # version 1.12.1 or later is required
library(avgPowerSSD)

# Three historical control arms with n = 50, 60 and 80 patients, and an
# estimated standard deviation of the endpoint of 15
sigma <- 15
data <- data.frame(study = c("A", "B", "C"), n = c(50, 60, 80), y = c(20, 22, 18))
data$y.se <- sigma / sqrt(data$n)

# MAP prior of the control mean: fit by MCMC, then approximate by a mixture of
# three normals (with Nc = 1 it is a single normal, for the closed forms of the paper)
set.seed(1)
gmap <- gMAP(
  cbind(y, y.se) ~ 1 | study, weights = n, data = data, family = gaussian,
  beta.prior = cbind(0, sigma), tau.dist = "HalfNormal", tau.prior = cbind(0, sigma / 2)
)
p_MAP <- automixfit(gmap, Nc = 3)

# Robust version, with a probability of 20% that the control mean of the new
# trial is not exchangeable with the historical ones
p_robust <- robustify(p_MAP, weight = 0.2, mean = mean(p_MAP))

# Vague analysis prior of the treatment arm
p_vague <- mixnorm(c(1, mean(p_robust), sigma * 100), sigma = sigma)

# Decision: success when P(delta > 0 | data) >= 0.95. Target: an avgPower of 90%
# at delta = 10, with the MAP prior as design prior
decision <- decision2S(pc = 0.95, qc = 0, lower.tail = FALSE)

# How many patients in the treatment and in the control arm?
ssize_total2S(prior1 = p_vague, prior2 = p_robust, decision = decision,
              delta = 10, design_prior2 = p_MAP, avgPower = 0.9)

# How many treated patients if only 20 controls are available? (With fewer
# controls the robust prior may not reach the target, and the result is NA)
ssize_arm2S(prior1 = p_vague, prior2 = p_robust, decision = decision,
            delta = 10, design_prior2 = p_MAP, avgPower = 0.9, n2 = 20)

# What is the best allocation of a fixed total of 40 patients?
ssize_alloc2S(prior1 = p_vague, prior2 = p_robust, decision = decision,
              delta = 10, design_prior2 = p_MAP, n = 40)
```



**NOTE**: As in RBesT, arm 1 is the treatment arm and the effect is `theta_1 - theta_2`. If lower values are better,
use `lower.tail = TRUE` and a negative `delta`.
