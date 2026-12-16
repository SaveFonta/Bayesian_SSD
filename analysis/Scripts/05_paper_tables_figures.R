# 05_paper_tables_figures.R
# All the code of the tables and figures of paper/main.Rnw, mostly in the order of the paper. The Rnw loads it with
# knitr::read_chunk() and only adds the options and the captions of the figures.

# Each block starts with `## ---- label ----`, the label of the chunk of the Rnw.

## ---- paper_setup ----
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(RBesT)
})

# number with `d` decimals, for the tables and the text
fmt <- function(x, d = 1) format(round(x, d), nsmall = d)

# the analysis priors of the tables
ord <- c("MAP", "robust_0.2", "robust_0.35", "robust_0.5", "vague") # order of the tables: increasing weight of the robust component, no borrowing last
labs <- c(
  vague = "No borrowing",
  MAP = "MAP ($\\omega = 0$)",
  robust_0.2 = "Robust MAP ($\\omega = 0.2$)",
  robust_0.35 = "Robust MAP ($\\omega = 0.35$)",
  robust_0.5 = "Robust MAP ($\\omega = 0.5$)"
)

# the same analysis priors for the legends of the figures
prior_labels <- c(
  vague = "No borrowing",
  MAP = "MAP",
  robust_0.2 = "Robust MAP, weight 0.2",
  robust_0.35 = "Robust MAP, weight 0.35",
  robust_0.5 = "Robust MAP, weight 0.5"
)

# one colour and one line type per analysis prior, fixed by name, so that a prior keeps its colour in every figure even
# when some priors are not shown. The line type is matched by name too: no borrowing is the black dashed line.
prior_colours <- setNames(c(scales::viridis_pal(begin = 0.3, end = 0.9)(4), "black"), prior_labels[ord])
prior_linetypes <- setNames(c(rep("solid", 4), "dashed"), prior_labels[ord])

# every panel of every figure in a gray box, with ticks on its axes
boxed <- theme(
  panel.border = element_rect(fill = NA, colour = "gray40"),
  axis.ticks = element_line(colour = "gray40")
)

# Functions of the sensitivity figures (shifted and scaled design prior)

# the results of one rule and one set of designs, with the labels of the legends in the order of the tables
drift_data <- function(which_results, which_rule, which_set) {
  d <- readRDS("analysis/Output/03_drift_results.rds")[[which_results]] |>
    filter(rule == which_rule, set == which_set)
  d$analysis_prior <- factor(prior_labels[d$prior], levels = prior_labels[ord])
  d
}

# Sweet spot of each borrowing design: the shifts at which it has both a lower avgT1E and a higher avgPower than the design
# without borrowing.
sweet_spots <- function(d) {
  no_borrowing <- d |> filter(prior == "vague") |> slice(1)
  # slice first one since the avgmetrics are all the same in the vague case,
  # so whatever the shift, the results are the same

  borrowing <- c("MAP", "robust_0.2", "robust_0.35", "robust_0.5")

  # PROBLEM FOR COMPUTING THE SWEET SPOT
  # e.g. for the MAP we have:
  # shift	avgPower
  # −20	0.6758
  # −15	0.7324

  # while the vague value is 0.6954. So the crossing is somewhere in between -20 and -15.
  # We could create a more fine grid of shifts, but it is expensive and doesnt really solve the problem.

  # the solution could be to just linearly interpolate using approx().
  # We don't need great precision but just an idea, so I think it can work.

  # basically we know the x are the avgPower or avgT1E, then the y are the shifts.
  # we draw the line like this. Then we supply a new x, which is the value of the vague.
  # to approximately find the shift (y) in which the given analysis prior meets the vague.
  shift_at <- function(curve, metric, level) {
    approx(x = curve[[metric]], y = curve$shift, xout = level)$y
  }

  # lower end: the power of each design rises above the power without borrowing (on the negative side)
  lower_ends <- sapply(borrowing, function(an_prior) {
    dd <- d |> filter(prior == an_prior, shift <= 0) # lower end we want a negative shift and see how low it goes
    shift_at(dd, metric = "avgPower", no_borrowing$avgPower)
  })

  # upper end: the avgT1E of each design rises above the avgT1E without borrowing
  upper_ends <- sapply(borrowing, function(an_prior) {
    dd <- filter(d, prior == an_prior, shift >= 0)
    shift_at(dd, "avgT1E", no_borrowing$avgT1E)
  })

  # the sweet spot of each borrowing design on its own
  data.frame(prior = borrowing, lower = lower_ends, upper = upper_ends)
}

# avgPower and avgT1E in one column, so that each analysis prior has an upper and a lower curve
stack_metrics <- function(d, k_t1e) {
  avgPow <- d |> mutate(metric = "avgPower", value = avgPower)
  avgT1E <- d |> mutate(metric = "avgT1E", value = k_t1e * avgT1E)
  # mulitply by k_t1e, e.g. 3 avgT1E. This because has a different scale than avgPower,
  # with this multiplier a point at 0.05 avgT1E is plotted at the same height as 0.15 avgPower!
  # 3 seems a nice compromise.

  # OFC remember that the right y axis (with avgT1E) needs to display 0.05, not 0.15
  bind_rows(avgPow, avgT1E)
}

# the parts that are the same in the shifted and in the scaled figure
common_layers <- function(k_t1e, t1e_max) {
  list(
    scale_colour_manual(values = prior_colours, name = NULL, guide = guide_legend(nrow = 2)),
    scale_linetype_manual(values = prior_linetypes, name = NULL, guide = guide_legend(nrow = 2)),
    scale_y_continuous(
      limits = c(0, 1),
      expand = expansion(0), # no padding: the curves run up to the box
      breaks = seq(0, 1, by = 0.2),
      name = "avgPower (upper curves)",
      sec.axis = sec_axis(
        ~ . / k_t1e,
        name = "avgT1E (lower curves)",
        breaks = seq(0, t1e_max, by = 0.1)
      )
    ), # sec.axis adds the other axis, "~ . / k_t1e" means the other axis divided by kt1e
    theme_minimal(base_size = 11),
    # no horizontal grid lines: they would follow the left axis only, and the ticks of the right axis would seem to sit
    # on the wrong line. The panel is boxed and each y axis gets its own ticks instead. The vertical grid lines stay.
    boxed,
    theme(legend.position = "bottom", panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank())
  )
}

# one plot as in Fig. 3 of Ghadessi et al.: power (upper curves, left axis) and type I error (lower curves, right axis)
# the right axis cannot be from 0 to 1 like the avgPower, but needs t be from 00 to 0.3, so we need a multiplier:
# avgt1e is plotted k_t1e times larger. But the axis still report the correct values!
# For the smallest designs sweet_spot = FALSE: all the designs reach about 80% at shift 0, as is the one
# without borrowing, so at negative shifts their avgPower does not rise above it.
# `hide`: analysis priors left out of the figure (the sweet spots are still computed on all of them)
plot_shifted <- function(which_rule, which_set, sweet_spot = TRUE, hide = NULL) {
  d <- drift_data("shifted", which_rule, which_set)
  k_t1e <- 2.5 # the right axis goes from 0 to 0.4

  p <- ggplot(
    stack_metrics(filter(d, !prior %in% hide), k_t1e),
    aes(
      x = shift,
      y = value,
      colour = analysis_prior,
      linetype = analysis_prior,
      group = interaction(analysis_prior, metric)
    )
  )

  if (sweet_spot) {
    sweet <- sweet_spots(d)
    # the sweet spot common to all the designs
    sweet_lo <- max(sweet$lower)
    sweet_hi <- min(sweet$upper)
    # --> the robust has the largest sweet spot
    sweet_05 <- sweet |> filter(prior == "robust_0.5")
    # genial: since we create two rectangles that are overlapping, there is no need to set them at different alpha!
    # the overlap area will have an alpha of 0.24 just because ggplot draw two rectangles there!!
    p <- p +
      annotate("rect", xmin = sweet_lo, xmax = sweet_hi, ymin = -Inf, ymax = Inf, alpha = 0.12) +
      annotate(
        "rect",
        xmin = sweet_05$lower,
        xmax = sweet_05$upper,
        ymin = -Inf,
        ymax = Inf,
        alpha = 0.12
      ) +
      annotate("text", x = (sweet_lo + sweet_hi) / 2, y = 0.95, label = "sweet spot", size = 3)
  }

  p +
    geom_line(linewidth = 0.8) +
    common_layers(k_t1e, 0.4) +
    scale_x_continuous(expand = expansion(0)) +
    labs(x = "Shift of the control mean (CDAI points)")
}

# same plot for the scaled design prior.
# Here the avgT1E reaches higher values than for the shifts, so a smaller multiplier is enough.
plot_scaled <- function(which_rule, which_set, hide = NULL) {
  d <- drift_data("scaled", which_rule, which_set)
  k_t1e <- 2

  ggplot(
    stack_metrics(filter(d, !prior %in% hide), k_t1e),
    aes(
      x = scale,
      y = value,
      colour = analysis_prior,
      linetype = analysis_prior,
      group = interaction(analysis_prior, metric)
    )
  ) +
    geom_line(linewidth = 0.8) +
    scale_x_log10(breaks = c(0.5, 1, 2, 5, 10), expand = expansion(0)) + # it is nices since allow to see better 0.5,1 and 2
    common_layers(k_t1e, 0.5) +
    labs(x = "Scale factor of the design prior")
}


## ---- crohn_closed ----
sigma <- 88
delta <- 60
DV <- 50
p <- 0.95
power <- 0.8
n_A <- 20
z_p <- qnorm(p)
z_1.minus.b <- qnorm(power)
# Note that this chunk has include = FALSE, so runs silent only to use \Sexpr

K <- readRDS("analysis/Output/02_robust_map_results.rds")$K # the same constant as Table 4 (computed in 02)
stopifnot(isTRUE(all.equal(K, sigma^2 * (z_p + z_1.minus.b)^2 / delta^2))) # and the same formula
K_rel <- sigma^2 * z_1.minus.b^2 / (delta - DV)^2

K_DC <- max(K, K_rel)

smallest <- function(K, nA = n_A) {
  N <- 4 * K - nA
  n_T <- 2 * K
  list(N = N, n_T = n_T, n_C = N - n_T, no_borrowing = 4 * K)
}

sc <- smallest(K)
dc <- smallest(K_DC)


## ---- normal_table ----
table_normal <- data.frame(
  c("SC", "DC"),
  fmt(2 * c(K, K_DC)),
  fmt(c(sc$n_T, dc$n_T)),
  fmt(c(sc$n_C, dc$n_C)),
  fmt(c(sc$N, dc$N))
)

knitr::kable(
  table_normal,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrr",
  label = "normal",
  position = "H",
  col.names = c("Criterion", "$n_0$", r"($n_T$)", r"($n_C$)", r"($n^*$)"),
  caption = r"(Smallest trial that reaches an avgPower of 80\% at $\delta = 60$ with the normal prior as analysis and design prior, with total sample size $n^*$.)"
)

## ---- nstar ----

# smallest trial: 4K - n_A up to the limit n_A = 2K, then K n_A / (n_A - K) with n_c = 0
smallest_trial <- function(K, n_A) ifelse(n_A <= 2 * K, 4 * K - n_A, K * n_A / (n_A - K))

# single criterion
d <- data.frame(n_A = seq(0, 20 * K, length.out = 400))
d$N <- smallest_trial(K, d$n_A)

p_sc <- ggplot(d, aes(n_A, N)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = K, linetype = "dashed") + #asyntote
  geom_vline(xintercept = 2 * K, linetype = "dotted") + # before the limit, it is a line, after no
  annotate("text", x = 2 * K, y = max(d$N), label = "n[0]^'SC'", parse = TRUE, hjust = -0.3, vjust = 1.2) +
  annotate("text", x = 0.98 * max(d$n_A), y = K, label = "n[0]^'SC'/2", parse = TRUE, hjust = 1, vjust = 1.3) +
  geom_point(data = data.frame(n_A = n_A, N = smallest_trial(K, n_A)), size = 2.5) + # smallest trial at the prior worth n_A
  scale_x_continuous(expand = expansion(0)) +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.05))) + # 20% below, for the label of the asymptote
  labs(x = expression(n[A]), y = expression(n^"*"), title = "Single criterion") +
  theme_minimal(base_size = 11) +
  boxed

# dual criterion
d <- data.frame(n_A = seq(0, 20 * K_DC, length.out = 400))
d$N <- smallest_trial(K_DC, d$n_A)

p_dc <- ggplot(d, aes(n_A, N)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = K_DC, linetype = "dashed") +
  geom_vline(xintercept = 2 * K_DC, linetype = "dotted") +
  annotate("text", x = 2 * K_DC, y = max(d$N), label = "n[0]^'DC'", parse = TRUE, hjust = -0.3, vjust = 1.2) +
  annotate(
    "text",
    x = 0.98 * max(d$n_A),
    y = K_DC,
    label = "n[0]^'DC'/2",
    parse = TRUE,
    hjust = 1,
    vjust = 1.3
  ) +
  geom_point(data = data.frame(n_A = n_A, N = smallest_trial(K_DC, n_A)), size = 2.5) +
  scale_x_continuous(expand = expansion(0)) +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.05))) + # 20% below, for the label of the asymptote
  labs(x = expression(n[A]), y = expression(n^"*"), title = "Dual criterion") +
  theme_minimal(base_size = 11) +
  boxed

p_sc + p_dc


## ---- priors ----
p_MAP <- readRDS("analysis/Output/00_prior_crohn.rds")

analysis <- list(
  "Normal" = mixnorm(c(1, 50, sigma / sqrt(20)), sigma = sigma, param = "ms"),
  "MAP" = p_MAP,
  "Robust MAP, weight 0.2" = robustify(p_MAP, 0.2, mean = 50),
  "Robust MAP, weight 0.35" = robustify(p_MAP, 0.35, mean = 50),
  "Robust MAP, weight 0.5" = robustify(p_MAP, 0.5, mean = 50)
)

grid <- seq(-40, 140, length.out = 600)
d <- lapply(names(analysis), function(nm) {
  data.frame(prior = nm, x = grid, density = dmix(analysis[[nm]], grid))
}) |>
  bind_rows()
d$prior <- factor(d$prior, levels = names(analysis))

ggplot(d, aes(x, density, colour = prior)) +
  geom_line(linewidth = 0.8) +
  # the MAP and robust MAP priors in the colours of the sensitivity figures, the normal approximation in gray
  scale_colour_manual(values = c(Normal = "gray55", prior_colours), breaks = names(analysis), name = NULL) +
  scale_x_continuous(expand = expansion(0)) +
  labs(x = "Control mean (reduction in CDAI)", y = "Density") +
  theme_minimal(base_size = 11) +
  boxed +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))


## ---- sizes_table ----
robust_map_results <- readRDS("analysis/Output/02_robust_map_results.rds")

# put the rows of a table of results in the order of the analysis priors of the tables
in_table_order <- function(results) arrange(results, match(prior, ord))

# the smallest trial of each analysis prior under a rule (SC or DC)
smallest_trials <- function(which_rule) {
  robust_map_results$sizes |> filter(rule == which_rule) |> in_table_order()
}
sizes_sc <- smallest_trials("SC")

table_sizes <- data.frame(
  labs[ord],
  fmt(sizes_sc$n_T),
  fmt(sizes_sc$n_C),
  fmt(sizes_sc$N),
  fmt(sizes_sc$avgT1E, 3)
)

knitr::kable(
  table_sizes,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrr",
  label = "sizes",
  col.names = c("Analysis prior", r"($n_T$)", r"($n_C$)", r"($n^*$)", "avgT1E"),
  caption = r"(Smallest trial that reaches an avgPower of 80\% at $\delta = 60$ under the SC, with total sample size $n^*$.)"
)
#just found out that instead of "//" we can also use this r"()" !!!!

## ---- splits_table ----
# the best allocation of a total of N patients, written "n_T + n_C", with its average power
best_splits <- function(which_rule, total) {
  robust_map_results$splits |>
    filter(rule == which_rule, N == total) |>
    in_table_order() |>
    transmute(split = paste0(fmt(n_T), " + ", fmt(n_C)), power = fmt(avgPower, 3))
}
splits_60 <- best_splits("SC", 60)
splits_40 <- best_splits("SC", 40)
splits_20 <- best_splits("SC", 20)

table_splits <- data.frame(
  labs[ord],
  splits_20$split,
  splits_20$power,
  splits_40$split,
  splits_40$power,
  splits_60$split,
  splits_60$power
)

knitr::kable(
  table_splits,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrrr",
  label = "splits",
  col.names = c("Analysis prior", "Allocation", "avgPower", "Allocation", "avgPower", "Allocation", "avgPower"),
  caption = "Best allocation of a fixed total of 20, 40 and 60 patients, written as $n_T + n_C$, with its avgPower under the SC."
) |>
  kableExtra::add_header_above(
    c(" " = 1, "$n = 20$" = 2, "$n = 40$" = 2, "$n = 60$" = 2),
    escape = FALSE
  ) |>
  kableExtra::kable_styling(latex_options = "scale_down") # the table has seven columns


## ---- constrained_table ----
# the smallest trial for each number of controls (one column each), written "n_T + n_C",
# "-" when no treated arm up to 1000 reaches the power
treated_needed <- function(which_rule) {
  robust_map_results$few |>
    filter(rule == which_rule) |>
    mutate(cell = ifelse(is.na(n_T), "-", paste0(fmt(n_T), " + ", n_C))) |>
    pivot_wider(id_cols = prior, names_from = n_C, values_from = cell) |>
    in_table_order()
}
treated_sc <- treated_needed("SC")

table_treated <- data.frame(labs[ord], treated_sc[-1], check.names = FALSE)

knitr::kable(
  table_treated,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrr",
  label = "constrained",
  col.names = c("Analysis prior", paste0("$n_C = ", names(treated_sc)[-1], "$")),
  caption = "Smallest trial reaching an avgPower of 80\\% when only $n_C$ concurrent controls are available, written as $n_T + n_C$, under the SC. A ``-'' means that avgPower stays below 80\\% for every number of treated patients up to 1000."
)


## ---- ess_table ----
borrowing_priors <- c("MAP", "robust_0.2", "robust_0.35", "robust_0.5")

# the shortcut designs for one way of computing the ESS: the ESS and the avgPower of the design
ess_shortcut <- function(which_method) {
  robust_map_results$ess |>
    filter(method == which_method) |>
    arrange(match(prior, borrowing_priors))
}
elir <- ess_shortcut("elir")
moment <- ess_shortcut("moment")
morita <- ess_shortcut("morita")

table_ess <- data.frame(
  labs[borrowing_priors],
  fmt(moment$ESS, 1),
  fmt(moment$avgPower, 2),
  fmt(elir$ESS, 1),
  fmt(elir$avgPower, 2),
  fmt(morita$ESS, 1),
  fmt(morita$avgPower, 2)
)

knitr::kable(
  table_ess,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrrr",
  label = "ess",
  col.names = c("Analysis prior", "ESS", "avgPower", "ESS", "avgPower", "ESS", "avgPower"),
  caption = "Prior ESS from the moment, ELIR and Morita methods, and avgPower of the smallest trial that satisfies Inequality~\\eqref{eq:constraint} with the prior ESS as $n_A$, for a target of 80\\%, under the SC."
) |>
  kableExtra::add_header_above(c(" " = 1, "Moment" = 2, "ELIR" = 2, "Morita" = 2))


## ---- shifted ----
# the robust MAP prior with weight 0.35 lies between the weights 0.2 and 0.5 and is left out to avoid clutter, here and in
# Figures C1 and C2 (it stays in the tables, in Figure 5 and in Figure C3)
plot_shifted("SC", "fixed", hide = "robust_0.35")


## ---- scaled ----
plot_scaled("SC", "fixed", hide = "robust_0.35")


## ---- switch_helpers ----
named_results <- readRDS("analysis/Output/03_drift_results.rds")$switched
design_priors <- c("MAP", "Dirac", "skeptical", "optimistic")

# one column per design prior, one row per analysis prior (in the order of the table)
by_design_prior <- function(which_set, metric, digits, which_rule = "SC") {
  sapply(design_priors, function(design_prior) {
    named_results |>
      filter(rule == which_rule, set == which_set, design == design_prior) |>
      in_table_order() |> # order is MAP, 0.2, ..., No borrowing
      pull(all_of(metric)) |>
      fmt(digits)
  })
}
table_switch_design <- function(which_set, which_rule = "SC") {
  data.frame(
    labs[ord],
    by_design_prior(which_set, "avgT1E", 3, which_rule),
    by_design_prior(which_set, "avgPower", 2, which_rule)
  )
}


## ---- switched ----
# One panel per analysis prior, all with the same axes. The dot is the value under the MAP design prior (the planned value)
# and each arrow ends at the value under another design prior. The DC version (Appendix B) is the chunk switched_dc.
sw <- named_results |> filter(rule == "SC", set == "fixed")
sw$prior_label <- factor(prior_labels[sw$prior], levels = prior_labels[ord])
design_names <- c(optimistic = "Optimistic", Dirac = "Dirac", skeptical = "Skeptical")

# panel titles, as plotmath strings: the weight omega of the robust component of the analysis prior (read by label_parsed)
panel_titles <- c(
  MAP = 'omega == 0~"(MAP)"',
  robust_0.2 = 'omega == 0.2',
  robust_0.35 = 'omega == 0.35',
  robust_0.5 = 'omega == 0.5'
)

# central point, thus the result under design MAP (the trials are planned for it)
planned <- sw |>
  filter(design == "MAP", prior != "vague") |>
  select(prior_label, x0 = avgT1E, y0 = avgPower)

# ends of the arrows, thus the results under the other design priors
moved <- sw |>
  filter(design != "MAP", prior != "vague") |>
  left_join(planned, by = "prior_label") |>
  mutate(
    design_prior = factor(design_names[design], levels = design_names),
    panel = factor(panel_titles[prior], levels = panel_titles)
  )

# reference lines
no_borrowing_sw <- sw |> filter(prior == "vague", design == "MAP")

# colorblind friendly colours
okabe <- palette.colors(palette = "Okabe-Ito", names = TRUE)
design_cols <- c(
  Optimistic = okabe[["bluishgreen"]],
  Dirac = okabe[["orange"]],
  Skeptical = okabe[["vermillion"]]
)

ggplot(moved) +
  geom_vline(xintercept = no_borrowing_sw$avgT1E, linetype = "dashed", linewidth = 0.35) +
  geom_hline(yintercept = no_borrowing_sw$avgPower, linetype = "dashed", linewidth = 0.35) +
  geom_segment(
    aes(x = x0, y = y0, xend = avgT1E, yend = avgPower, colour = design_prior),
    linewidth = 0.7,
    arrow = arrow(length = unit(0.14, "cm"))
  ) +
  geom_point(aes(x0, y0), colour = okabe[["blue"]], size = 1.8) +
  scale_colour_manual(values = design_cols, name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.3, by = 0.1), limits = c(0, max(moved$avgT1E)), expand = expansion(0)) +
  scale_y_continuous(
    breaks = seq(0.7, 0.9, by = 0.1),
    # just below the avgPower without borrowing, so that its dashed line is not hidden by the box
    limits = c(no_borrowing_sw$avgPower - 0.01, max(moved$avgPower)),
    expand = expansion(0)
  ) +
  coord_cartesian(clip = "off") + # no padding, so the arrowheads at the limits are drawn whole over the box
  facet_wrap(~panel, nrow = 1, labeller = label_parsed) +
  labs(x = "avgT1E", y = "avgPower") +
  theme_minimal(base_size = 11) +
  boxed +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 11),
    panel.spacing.x = unit(1.1, "lines")
  )


## ---- switch_design_table ----
table_switch <- table_switch_design("fixed")

knitr::kable(
  table_switch,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrrrrr",
  label = "switchdesign",
  position = "H",
  col.names = c("Analysis prior", rep(c("MAP", "Dirac", "Skeptical", "Optimistic"), 2)),
  caption = "Trials with a total of 40 patients under the SC: avgT1E and avgPower under four design priors of the control mean, the MAP prior, a Dirac point mass at the historical mean (Dirac), the best historical control study (skeptical) and the worst one (optimistic)."
) |>
  kableExtra::add_header_above(c(
    " " = 1,
    "avgT1E by design prior" = 4,
    "avgPower by design prior" = 4
  )) |>
  kableExtra::kable_styling(latex_options = "scale_down") # the table has nine columns, so make it smaller


## ---- sizes_table_dc ----
sizes_dc <- smallest_trials("DC")

table_sizes_dc <- data.frame(
  labs[ord],
  fmt(sizes_dc$n_T),
  fmt(sizes_dc$n_C),
  fmt(sizes_dc$N),
  fmt(sizes_dc$avgT1E * 1e5) # the avgT1E under the DC is about 3e-5, so it is shown in units of 1e-5
)

knitr::kable(
  table_sizes_dc,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrr",
  label = "sizesdc",
  position = "H",
  col.names = c("Analysis prior", r"($n_T$)", r"($n_C$)", r"($n^*$)", r"(avgT1E ($\times 10^{-5}$))"),
  caption = r"(Smallest trial that reaches an avgPower of 80\% at $\delta = 60$ under the DC, with total sample size $n^*$, avgT1E in units of $10^{-5}$.)"
)


## ---- splits_table_dc ----
splits_100_dc <- best_splits("DC", 100)
splits_80_dc <- best_splits("DC", 80)
splits_60_dc <- best_splits("DC", 60)

table_splits_dc <- data.frame(
  labs[ord],
  splits_60_dc$split,
  splits_60_dc$power,
  splits_80_dc$split,
  splits_80_dc$power,
  splits_100_dc$split,
  splits_100_dc$power
)

knitr::kable(
  table_splits_dc,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrrr",
  label = "splitsdc",
  position = "H",
  col.names = c("Analysis prior", "Allocation", "avgPower", "Allocation", "avgPower", "Allocation", "avgPower"),
  caption = "Best allocation of a fixed total of 60, 80 and 100 patients, written as $n_T + n_C$, with its avgPower, under the DC."
) |>
  kableExtra::add_header_above(
    c(" " = 1, "$n = 60$" = 2, "$n = 80$" = 2, "$n = 100$" = 2),
    escape = FALSE
  ) |>
  kableExtra::kable_styling(latex_options = "scale_down") # the table has seven columns


## ---- constrained_table_dc ----
# the DC needs many controls, so the grid is 20 to 100 controls
treated_dc <- treated_needed("DC")

table_treated_dc <- data.frame(labs[ord], treated_dc[-1], check.names = FALSE)

knitr::kable(
  table_treated_dc,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrr",
  label = "constraineddc",
  position = "H",
  col.names = c("Analysis prior", paste0("$n_C = ", names(treated_dc)[-1], "$")),
  caption = "Smallest trial reaching an avgPower of 80\\% when only $n_C$ concurrent controls are available, written as $n_T + n_C$, under the DC. A ``-'' means that avgPower stays below 80\\% for every number of treated patients up to 1000."
)


## ---- switch_design_table_dc ----
table_switch_dc <- table_switch_design("fixed", "DC")

knitr::kable(
  table_switch_dc,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  row.names = FALSE,
  align = "lrrrrrrrr",
  label = "switchdesigndc",
  position = "H",
  col.names = c("Analysis prior", rep(c("MAP", "Dirac", "Skeptical", "Optimistic"), 2)),
  caption = "Trials with a total of 40 patients under the DC: avgT1E and avgPower under four design priors of the control mean, the MAP prior, a Dirac point mass at the historical mean (Dirac), the best historical control study (skeptical) and the worst one (optimistic)."
) |>
  kableExtra::add_header_above(c(
    " " = 1,
    "avgT1E by design prior" = 4,
    "avgPower by design prior" = 4
  )) |>
  kableExtra::kable_styling(latex_options = "scale_down") # the table has nine columns


## ---- switched_smallest ----
# The figure of the chunk switched (Figure 5) for the smallest trials of Table 2. Here the planned avgPower is 80% for every
# analysis prior, so the y axis starts at the lowest arrow and not at the line of the trial without borrowing.
sw <- named_results |> filter(rule == "SC", set == "smallest")
sw$prior_label <- factor(prior_labels[sw$prior], levels = prior_labels[ord])
design_names <- c(optimistic = "Optimistic", Dirac = "Dirac", skeptical = "Skeptical")

# panel titles, as plotmath strings: the weight omega of the robust component of the analysis prior (read by label_parsed)
panel_titles <- c(
  MAP = 'omega == 0~"(MAP)"',
  robust_0.2 = 'omega == 0.2',
  robust_0.35 = 'omega == 0.35',
  robust_0.5 = 'omega == 0.5'
)

# central point, thus the result under design MAP (the trials are planned for it)
planned <- sw |>
  filter(design == "MAP", prior != "vague") |>
  select(prior_label, x0 = avgT1E, y0 = avgPower)

# ends of the arrows, thus the results under the other design priors
moved <- sw |>
  filter(design != "MAP", prior != "vague") |>
  left_join(planned, by = "prior_label") |>
  mutate(
    design_prior = factor(design_names[design], levels = design_names),
    panel = factor(panel_titles[prior], levels = panel_titles)
  )

# reference lines
no_borrowing_sw <- sw |> filter(prior == "vague", design == "MAP")

# colorblind friendly colours
okabe <- palette.colors(palette = "Okabe-Ito", names = TRUE)
design_cols <- c(
  Optimistic = okabe[["bluishgreen"]],
  Dirac = okabe[["orange"]],
  Skeptical = okabe[["vermillion"]]
)

ggplot(moved) +
  geom_vline(xintercept = no_borrowing_sw$avgT1E, linetype = "dashed", linewidth = 0.35) +
  geom_hline(yintercept = no_borrowing_sw$avgPower, linetype = "dashed", linewidth = 0.35) +
  geom_segment(
    aes(x = x0, y = y0, xend = avgT1E, yend = avgPower, colour = design_prior),
    linewidth = 0.7,
    arrow = arrow(length = unit(0.14, "cm"))
  ) +
  geom_point(aes(x0, y0), colour = okabe[["blue"]], size = 1.8) +
  scale_colour_manual(values = design_cols, name = NULL) +
  scale_x_continuous(limits = c(0, max(moved$avgT1E, no_borrowing_sw$avgT1E)), expand = expansion(0)) +
  scale_y_continuous(limits = range(moved$avgPower, no_borrowing_sw$avgPower - 0.01), expand = expansion(0)) +
  coord_cartesian(clip = "off") +
  facet_wrap(~panel, nrow = 1, labeller = label_parsed) +
  labs(x = "avgT1E", y = "avgPower") +
  theme_minimal(base_size = 11) +
  boxed +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 11),
    panel.spacing.x = unit(1.1, "lines")
  )


## ---- shifted_smallest ----
plot_shifted("SC", "smallest", sweet_spot = FALSE, hide = "robust_0.35")


## ---- scaled_smallest ----
plot_scaled("SC", "smallest", hide = "robust_0.35")
