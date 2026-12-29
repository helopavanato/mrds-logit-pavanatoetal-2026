# Multivariate logit approach to mark-recapture distance sampling

Data and R code for the manuscript:

> Pavanato, H., Schofield, M. R., Thomas, L. and Barker, R. J. (2026). *Multivariate logit approach to mark-recapture distance sampling*. Submitted to *Biometrics*.

The models describe dependence between two observers in a mark-recapture distance sampling survey: full independence (FI), point independence (PI), constant dependence (CD) and limiting independence (LI). They are applied to a 2015 aerial survey of humpback whales in the Southwest Atlantic Ocean.

## Files

| File | What it does | Produces |
|---|---|---|
| `mlogit_functions.R` | Likelihoods, abundance estimators and helper functions | sourced by other scripts |
| `mlogit_analysis.R` | Fits the models to the survey data | Table 1, Web Tables 1 and 3 |
| `det_parms_table.R` | Formats the parameter estimates as LaTeX tables | Table 2, Web Table 2 |
| `det_prob_plots.R` | Plots the fitted detection probabilities | Web Figures 5 and 6 |
| `dependence_density_plots.R` | Conditional density of observed distances under each dependence model | Figures 1 to 3 |
| `likelihood_profile_plots.R` | Profile log-likelihoods of the dependence parameters | Web Figures 1 to 4 |
| `data_HW.rda` | Humpback whale detection data | |

## Requirements

R 4.1 or later (the code uses the native pipe, `|>`). It was written with R 4.5.2 and these packages:

```r
install.packages(c("tidyverse", "scales", "DescTools", "patchwork",
                   "numDeriv", "xtable", "ggplot2", "viridis"))
```

`parallel`, which is also used, comes with R.

## How to run

Run the scripts from the root of the repository, for example by opening `mrds-logit-pavanatoetal-2026.Rproj` in RStudio. Figures and fitted models are saved in `output/`, which is created if needed. The results table and the anchor-point comparison from `mlogit_analysis.R` are saved in the root folder.

1. `mlogit_analysis.R`. Run this first: it saves the fitted models used by the next two scripts. It fits many models and can take more than half an hour.
2. `det_parms_table.R`
3. `det_prob_plots.R`

The other two scripts do not use the survey data and can be run on their own, in any order:

- `dependence_density_plots.R`
- `likelihood_profile_plots.R` (runs in parallel)

### Where to find the table values

`mlogit_analysis.R` collects AIC, log-likelihood and abundance in the covered area in `Nchat_aic_df` (saved as `Nchat_aic_df.rda`):

- **Table 1:** rows with `approach == "Approach 1"`. The detection model for distances below the minimum distance recorded by observer 2 uses observer 1 only.
- **Web Table 1:** rows with `approach == "Approach 2"` and `truncation` equal to that minimum distance (about 78 m, or 0.026 after scaling). Data are left-truncated there for both observers.
- **Web Table 3:** `anchor_sweep_df`, also written to `PI_anchor_sweep.csv`.

## Data

`data_HW.rda` contains a list called `data`, covering the left side of the aircraft, where two observers surveyed independently. Observer 1 sat at the front bubble window and observer 2 at the back flat window.

| Element | Description |
|---|---|
| `R` | Number of transects (85) |
| `n` | Number of groups detected on each transect |
| `x` | Array of detection histories (group × history × transect). The three history columns are: observer 1 only, observer 2 only, both observers |
| `covs$y` | Perpendicular distance divided by 3000 m (group × transect). Where both observers detected a group, the mean of their two distances. Distances > 3000 m were excluded |
| `covs$b` | Beaufort sea state of each transect |
| `covs$s` | Group size minus 1 (group × transect), using the larger count where both observers recorded one |
| `covs$eff` | Not used in the analysis |

Distances were calculated from angles recorded in whole degrees, so they take a limited set of values.

## Terms of use

The data are provided solely to reproduce the results of the manuscript.
No other use or redistribution is permitted without prior written permission from
the authors.

## Contact

Heloise Pavanato, heloise@proteus.co.nz
