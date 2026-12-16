# 07_closed_form_check.R
#
# Quick check of avgoc2s against closed form to see how precise the numerical integration is
library(RBesT)
devtools::load_all("pkg", quiet = TRUE)

sigma <- 88
p <- 0.975
decision <- decision2S(pc = p, qc = 0, lower.tail = FALSE)

closed_form <- function(delta, n_T, n_C, n_A, mu_A, mu_D, sd_D) {
  m <- n_C + n_A
  w <- n_C / m
  V_delta <- sigma^2 / n_T + sigma^2 / m
  V_marg <- sigma^2 / n_T + w^2 * sigma^2 / n_C + (1 - w)^2 * sd_D^2
  k <- qnorm(p) * sqrt(V_delta)
  1 - pnorm((k - ((1 - w) * (mu_D - mu_A) + delta)) / sqrt(V_marg))
}

# aligned, drift, skeptical, wider design prior, little borrowing
designs <- data.frame(
  n_T = c(30, 30, 60, 25, 80), n_C = c(10, 10, 30, 5, 80), n_A = c(20, 20, 40, 10, 5),
  mu_A = 50, mu_D = c(50, 36, 90, 50, 70), sd_D = c(sigma / sqrt(20), 4.9, 17.6, 20, 10)
)

vague <- mixnorm(c(1, 50, 100 * sigma), sigma = sigma) # flat prior on the treatment mean
diff <- unlist(lapply(seq_len(nrow(designs)), function(i) {
  d <- designs[i, ]
  analysis <- mixnorm(c(1, d$mu_A, sigma / sqrt(d$n_A)), sigma = sigma)
  design <- mixnorm(c(1, d$mu_D, d$sd_D), sigma = sigma)
  avgoc <- avgoc2S(vague, analysis, d$n_T, d$n_C, decision, delta = 60, design_prior2 = design)
  sapply(c(0, 60), function(delta) avgoc(delta_new = delta) - do.call(closed_form, c(list(delta = delta), d)))
}))

cat("largest absolute difference:", signif(max(abs(diff)), 2), "\n")
