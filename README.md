# Bayesian_SSD

Code for the paper "Sample size calculation for Bayesian clinical trials borrowing historical controls"
by Saverio Fontana and Leonhard Held, and the R package `avgPowerSSD` that implements the sample size calculation.

| Folder | Content |
|---|---|
| `pkg/` | the R package `avgPowerSSD`, built on [RBesT](https://opensource.nibr.com/RBesT/): the average power and average type I error rate of trials that borrow historical controls, and the sample size functions |
| `analysis/` | the scripts (`Scripts/`) and their saved results (`Output/`) behind the numbers and figures of the paper |
| `paper/` | the paper (`main.Rnw`), its appendices (`appendix.Rnw`) and the references |

## The R package

```r
# install.packages("remotes")
remotes::install_github("SaveFonta/Bayesian_SSD", subdir = "pkg")
```

RBesT 1.12.1 or later is required. A worked example is in `pkg/README.md` and in Appendix D of the paper
(its code is `analysis/Scripts/06_package.showoff.R`).

## Building the paper

Use `make main` or `make main-noappendix`. It needs R (4.6.2 was used), LaTeX, RBesT 1.12.1 or later and the
R packages `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `ggrepel`, `knitr`, `kableExtra` and `devtools`.
The saved results in `analysis/Output/` are enough to build the paper.

To recompute them, run the scripts in `analysis/Scripts/` in the order `00`, `02`, `03`, `04`. The scripts `02` and `03`
use `CORES` cores (4 by default), for example `CORES=16 Rscript analysis/Scripts/02_robust_map_results.R`.
