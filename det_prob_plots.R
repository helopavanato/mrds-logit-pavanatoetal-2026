#=========================================================================== ===
# DETECTION PROBABILITY PLOTS FOR THE SUPPLEMENTARY MATERIALS
# Distance-only models (FI, PI, CD, LI) fitted to the full dataset, with the
# likelihood split at y0 = miny (the main analysis).
# Run mlogit_analysis.R first: it saves the fits in 'fits_for_plots.rda'.
#
# Code written by Heloise Pavanato
# Last edited: 23/12/26
#=========================================================================== ===

rm(list = ls())

###------------------------------------------------------------------------- ---
## Libraries and functions ----
library(tidyverse)
source('mlogit_functions.R') # get.pie.Mth()

###------------------------------------------------------------------------- ---
## Settings ----
w_m <- 3000 # distances were divided by 3000 m in the analysis (strip width)
anchor <- 0 # anchor of the dependence term; must match the one used to fit the models
bin_w <- 0.1 # histogram bin width, on the 0-1 distance scale (300 m)
out_dir <- 'output' # where the figures are saved

dep_list <- c('FI', 'PI', 'CD', 'LI')
dep_labels <- c(FI = 'Full independence', PI = 'Point independence',
                CD = 'Constant dependence', LI = 'Limiting independence')

###------------------------------------------------------------------------- ---
## Load fitted models ----
# Provides out_list (distance-only fits), data_mrds and miny
load(file.path('output', 'fits_for_plots.rda'))

## Position of the detection parameters (beta) in the nlm estimate vector.
## theta[1:levcov] are the parameters of the Poisson model for the number of groups
## (not detection parameters): theta[1] = log of the overall expected number of groups
## (lamdot), and theta[2:levcov] split that total across the levels of the covariate
## stored in data_mrds$cov$cov
## levcov is the number of levels. These are followed by b01, b11, b02, b12 and
## then the dependence parameters (see loglike.pois.app1)
levcov <- length(sort(unique(c(data_mrds$cov$cov))))
n_dep  <- c(FI = 0, PI = 1, CD = 1, LI = 2)
get_beta <- function(out, dep) {
  beta <- out$estimate[(levcov + 1):(levcov + 4 + n_dep[[dep]])]
  stopifnot(length(out$estimate) == levcov + 4 + n_dep[[dep]]) # null model: no covariates
  beta
}

###------------------------------------------------------------------------- ---
## Model-implied detection probabilities on a fine grid of distances ----
# Multinomial-logit cell probabilities: 10, 01 and 11 (00 is the remainder).
#   p1     = P(10) + P(11)           marginal detection probability, observer 1
#   p2     = P(01) + P(11)           marginal detection probability, observer 2
#   pooled = P(10) + P(01) + P(11)   = 1 - P(00): detected by at least one observer
# Note: p1 + p2 - p1*p2 equals 'pooled' only under independence (FI).
# In the likelihood only observer 1 is considered below y0 = miny, so the detection
# probability used to estimate abundance is p1 below y0 and 'pooled' above y0.
y_grid <- seq(0, 1, length.out = 601)

get_curves <- function(dep) {
  beta <- get_beta(out_list[[dep]], dep)
  pie  <- get.pie.Mth(beta, y_grid, J = 2, cov = NULL, dep = dep, anchor = anchor)
  p1     <- pie[, 1] + pie[, 3]
  p2     <- pie[, 2] + pie[, 3]
  pooled <- rowSums(pie)
  data.frame(dep = dep, y = y_grid, p1 = p1, p2 = p2, pooled = pooled,
             p_used = ifelse(y_grid < miny, p1, pooled))
}
curves <- bind_rows(lapply(dep_list, get_curves)) |>
  mutate(dep = factor(dep, levels = dep_list, labels = dep_labels[dep_list]),
         dist_m = y * w_m)

###------------------------------------------------------------------------- ---
## Histogram of detection distances, scaled to the area under the curve ----
## Expected density of detected distances = p_used(y) / integral(p_used). So the
## observed density times the area under p_used is comparable with p_used itself.
y_obs <- unlist(data_mrds$yobs)
y_obs <- y_obs[!is.na(y_obs)]
n_det <- length(y_obs)

area <- curves |>
  group_by(dep) |>
  summarise(area = sum(diff(y) * (head(p_used, -1) + tail(p_used, -1)) / 2),
            .groups = 'drop')

breaks <- seq(0, 1, by = bin_w)
counts <- hist(y_obs, breaks = breaks, plot = FALSE)$counts
bars <- crossing(dep = area$dep, bin = seq_along(counts)) |>
  left_join(area, by = 'dep') |>
  mutate(xmin = breaks[bin] * w_m, xmax = breaks[bin + 1] * w_m,
         height = counts[bin] / (n_det * bin_w) * area)

## Summary: average detection probability over the strip, and the abundance it implies
print(area |> mutate(Nhat_covered = n_det / area))
# n_det / area should match the covered-area abundance estimates in Nchat_aic_df

###------------------------------------------------------------------------- ---
## Figure 1: detection probability used in the likelihood, with distance histogram ----
p_pooled <- ggplot() +
  geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = height),
            fill = 'grey70', colour = 'grey40', alpha = 0.5, linewidth = 0.2) +
  geom_line(data = curves, aes(x = dist_m, y = p_used, colour = dep), linewidth = 1.1) +
  geom_vline(xintercept = miny * w_m, linetype = 3) +
  facet_wrap(~ dep, nrow = 2) +
  scale_colour_viridis_d() +
  scale_x_continuous(breaks = seq(0, w_m, by = 1000)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
  coord_cartesian(xlim = c(0, w_m), ylim = c(0, max(1, bars$height) * 1.05)) +
  labs(x = 'Perpendicular distance (m)', y = 'Detection probability') +
  theme_bw() +
  theme(legend.position = 'none',
        strip.background = element_rect(colour = 'black', fill = 'white'),
        strip.text = element_text(size = 18),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        legend.text = element_text(size = 15),
        panel.spacing = unit(14, 'pt'),
        plot.margin = margin(6, 14, 6, 6))
print(p_pooled)

###------------------------------------------------------------------------- ---
## Figure 2: marginal detection probabilities of each observer ----
## Observer 2 is only used from y0, so its curve starts at y0
marg <- bind_rows(curves |> transmute(dep, dist_m, observer = 'Observer 1', p = p1),
                  curves |> filter(y >= miny) |>
                    transmute(dep, dist_m, observer = 'Observer 2', p = p2))

p_marg <- ggplot(marg, aes(x = dist_m, y = p, colour = observer, linetype = observer)) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = miny * w_m, linetype = 3, colour = 'black') +
  facet_wrap(~ dep, nrow = 2) +
  scale_colour_viridis_d(end = 0.7) +
  scale_x_continuous(limits = c(0, w_m), breaks = seq(0, w_m, by = 1000)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = 'Perpendicular distance (m)', y = 'Detection probability',
       colour = NULL, linetype = NULL) +
  theme_bw() +
  theme(legend.position = 'bottom',
        strip.background = element_rect(colour = 'black', fill = 'white'),
        strip.text = element_text(size = 18),
        axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        legend.text = element_text(size = 15),
        panel.spacing = unit(14, 'pt'),
        plot.margin = margin(6, 14, 6, 6))
print(p_marg)

###------------------------------------------------------------------------- ---
## Save ----
ggsave(file.path(out_dir, 'detprob_pooled.png'), p_pooled,
       width = 6.5, height = 5.5, units = 'in', dpi = 300)
ggsave(file.path(out_dir, 'detprob_marginal.png'), p_marg,
       width = 6.5, height = 5.5, units = 'in', dpi = 300)
