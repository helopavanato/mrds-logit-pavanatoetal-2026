#=========================================================================== ===
# MULTIVARIATE LOGIT MODELS FOR MRDS DATA
# FITTED TO THE HUMPBACK WHALE AERIAL SURVEY DATASET
#
# Code written by Heloise Pavanato
# Last edited: 23/12/26
#=========================================================================== ===

rm(list = ls())
gc()

###-----------------------------------------------------------------------  ----
## Libraries needed ----
library(tidyverse)
library(scales)
library(DescTools)
library(patchwork)

## Functions used in this program ----
source('mlogit_functions.R')

###-----------------------------------------------------------------------  ----
## Preparing data ----
J <- 2

## Import data
load('data_HW.rda') 

data_list <- list(R = data$R,
                  x = data$x,
                  yobs = data$covs$y,
                  n = data$n,
                  s = data$covs$s,
                  cov = data$covs$b)

## Getting data into shape
s.cor <- list()
for(r in 1:data$R){
  tmp <- data.frame(yobs = data_list$yobs[ , r], s = data_list$s[ , r])
  s.cor[[r]] <- tmp |>
    mutate(s.cor = s) |>
    mutate(s.cor = replace(s.cor, is.na(tmp[ ,1]) == TRUE, NA)) |>
    select(-one_of('yobs', 's'))
}
data_list$s.cor <- unname(data.matrix(do.call(cbind.data.frame, s.cor)))
str(data_list)

## What's the minimum distance recorded by observer 2 (flat window)?
## Observer 2 is column 2 of x
x_obs2 <- data_list$x[, 2, ]

## For each transect, identify observations recorded by observer 2
## and extract their corresponding distances
xy_obs2_list <- lapply(1:data_list$R, function(i) {
  # Observer 2 indicator for transect i
  x <- x_obs2[, i]
  # Corresponding observed distances
  y <- data_list$yobs[, i]
  # Keep only observations recorded by observer 2
  idx <- which(x == 1 & !is.na(y))
  if (length(idx) > 0) {
    data.frame(x = x[idx], y = y[idx])
  } else {
    NULL
  }
})

## Minimum distance recorded by observer 2 for each transect
min_yR <- sapply(xy_obs2_list, function(df) {
  if (!is.null(df) && nrow(df) > 0) {
    min(df$y, na.rm = TRUE)
  } else {
    NA_real_
  }
})

## Minimum distance across all transects
miny <- min(min_yR, na.rm = TRUE)
print(miny)

## Getting data in the required format 
data_mrds <- get_data(data_list, use_cov = NULL) # non-truncated dataset
data_mrds_cov <- get_data(data_list, use_cov = 'yes') # non-truncated dataset with covariate
data_mrds_trunc2 <- get_data(data_list, use_cov = NULL, truncation = miny) # truncated dataset at miny
data_mrds_trunc3 <- get_data(data_list, use_cov = NULL, truncation = 100/3000) # truncated dataset at 100 m
data_mrds_trunc4 <- get_data(data_list, use_cov = NULL, truncation = 150/3000) # truncated dataset at 150 m
data_mrds_trunc5 <- get_data(data_list, use_cov = NULL, truncation = 250/3000) # truncated dataset at 250 m
data_mrds_cov_trunc2 <- get_data(data_list, use_cov = 'yes', truncation = miny) # truncated dataset at miny
data_mrds_cov_trunc3 <- get_data(data_list, use_cov = 'yes', truncation = 100/3000) # truncated dataset at 100 m
data_mrds_cov_trunc4 <- get_data(data_list, use_cov = 'yes', truncation = 150/3000) # truncated dataset at 150 m
data_mrds_cov_trunc5 <- get_data(data_list, use_cov = 'yes', truncation = 250/3000) # truncated dataset at 250 m

## Plot histograms of distance for each detection history (10, 01, 11) ----
## Arrange data list into a df
df_all <- bind_rows(
  lapply(seq_along(data_mrds$x), function(ii) {
    x_i <- data_mrds$x[[ii]]
    y_i <- data_mrds$yobs[[ii]]
    
    data.frame(y = y_i,
               obs1 = x_i[ , 1] == 1,
               obs2 = x_i[ , 2] == 1,
               both = x_i[ , 3] == 1) |>
      mutate(detection = case_when(obs1 ~ 'Observer 1',
                                   obs2 ~ 'Observer 2',
                                   both ~ 'Both'),
             detection = factor(detection, levels = c('Observer 1', 'Observer 2', 'Both'))) 
  })
)

## Histogram
ggplot(df_all, aes(x = y)) +
  geom_histogram(bins = 10, colour = "black", fill = "grey70") +
  facet_wrap(~ detection, scales = "free_y") +
  theme_bw() +
  labs(x = "Distance", y = "Count") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "white"),
        strip.text.x = element_text(size = 12),
        axis.title = element_text(size = 12))

###-----------------------------------------------------------------------  ----
## Generating starting values ----
## Dependence models
dep_list <- c("FI", "PI", "CD", "LI")

## Model with Beaufort state as cov
theta0_cov_list <- lapply(dep_list, function(dep) {
  get_sv_pois(data_mrds_cov, dep = dep)
})
names(theta0_cov_list) <- dep_list
print(theta0_cov_list)

## Null model
theta0_list <- lapply(dep_list, function(dep) {
  get_sv_pois(data_mrds, dep = dep)
})
names(theta0_list) <- dep_list
print(theta0_list)

###-----------------------------------------------------------------------  ----
## Getting MLE ----

##----------- ---
## Approach 1
##----------- ---
# In Approach 1, the truncation distance is used to split the calculation of the
# overall detection probability:
#   - Between 0 and the truncation distance (miny), the probability is computed
#   only for observer 1 (detection histories 10 and 11).
#   - Between the truncation distance and the maximum distance (w), the probability
#   is computed for both observers (detection histories 00, 01, 10)

## Cov model
out_cov_list <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app1,
          theta0, 
          data_mrds = data_mrds_cov,
          dep = dep,
          truncation = miny) # note that truncation here is applied to the likelihood function, not the data
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

## Null model
out_list <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app1,
          theta0, 
          data_mrds = data_mrds,
          dep = dep,
          truncation = miny) # note that truncation here is applied to the likelihood function, not the data
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

##----------- ---
## Approach 2
##----------- ---
# In Approach 2, the truncation distance is used to truncate the dataset for both 
# observers, and the likelihood is computed for the truncated dataset. The overall
# detection probability is computed for both observers (detection histories 00, 01, 10)
# for the truncated dataset.

## Define truncation distances for Approach 2
trunc_dists_vec <- c(0, miny, 100/3000, 150/3000, 250/3000)

## Cov model
out_cov_trunc_list1 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_cov, # same data as approach 1
          dep = dep,
          truncation = trunc_dists_vec[1]) # full dataset
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

out_cov_trunc_list2 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_cov_trunc2, # truncating at miny
          dep = dep,
          truncation = trunc_dists_vec[2]) 
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

out_cov_trunc_list3 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_cov_trunc3, # truncating at 100 m
          dep = dep,
          truncation = trunc_dists_vec[3]) # truncating at 100 m
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

out_cov_trunc_list4 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_cov_trunc4, # truncating at 150 m
          dep = dep,
          truncation = trunc_dists_vec[4]) # truncating at 150 m
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

out_cov_trunc_list5 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_cov_trunc5, # truncating at 250 m
          dep = dep,
          truncation = trunc_dists_vec[5]) # truncating at 250 m
}, dep = dep_list, theta0 = theta0_cov_list, SIMPLIFY = FALSE)

## Null model
out_trunc_list1 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds, # same data as approach 1
          dep = dep,
          truncation = trunc_dists_vec[1]) # full dataset 
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

out_trunc_list2 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_trunc2, # truncating at miny
          dep = dep,
          truncation = trunc_dists_vec[2]) # truncating at miny 
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

out_trunc_list3 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_trunc3, # truncating at 100 m
          dep = dep,
          truncation = trunc_dists_vec[3]) # truncating at 100 m
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

out_trunc_list4 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_trunc4, # truncating at 150 m
          dep = dep,
          truncation = trunc_dists_vec[4]) # truncating at 150 m
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

out_trunc_list5 <- mapply(function(dep, theta0) {
  get_mle(loglike.pois.app2,
          theta0, 
          data_mrds = data_mrds_trunc5, # truncating at 250 m
          dep = dep,
          truncation = trunc_dists_vec[5]) # truncating at 250 m
}, dep = dep_list, theta0 = theta0_list, SIMPLIFY = FALSE)

## Save relevant fits and objects for plotting
dir.create('output', showWarnings = FALSE)
save(out_list, out_cov_list, out_trunc_list2, out_cov_trunc_list2,
     data_mrds, miny, file = file.path("output", "fits_for_plots.rda"))

###------------------------------------------------------------------------- ---
## Abundance estimates ----

# Computing estimates for all models in the covered area

##----------- ---
## Approach 1
##----------- ---
## Cov model
ests_cov_list <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov,
               out = out,
               dep = dep,
               truncation = miny) # approach 1 is default
}, out = out_cov_list, dep = dep_list, SIMPLIFY = FALSE)
print(ests_cov_list)

## Null model
ests_list <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds,
               out = out,
               dep = dep,
               truncation = miny) # approach 1 is default
}, out = out_list, dep = dep_list, SIMPLIFY = FALSE)
print(ests_list)

##----------- ---
## Approach 2
##----------- ---
## Cov model
ests_cov_trunc_list1 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[1], 
               approach = 2) # approach 2
}, out = out_cov_trunc_list1, dep = dep_list, SIMPLIFY = FALSE)

ests_cov_trunc_list2 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov_trunc2,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[2],
               approach = 2) # approach 2
}, out = out_cov_trunc_list2, dep = dep_list, SIMPLIFY = FALSE)
print(ests_cov_trunc_list2)

ests_cov_trunc_list3 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov_trunc3,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[3],
               approach = 2) # approach 2
}, out = out_cov_trunc_list3, dep = dep_list, SIMPLIFY = FALSE)

ests_cov_trunc_list4 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov_trunc4,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[4],
               approach = 2) # approach 2
}, out = out_cov_trunc_list4, dep = dep_list, SIMPLIFY = FALSE)

ests_cov_trunc_list5 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_cov_trunc5,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[5],
               approach = 2) # approach 2
}, out = out_cov_trunc_list5, dep = dep_list, SIMPLIFY = FALSE)

## Null model
ests_trunc_list1 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[1], # full dataset
               approach = 2)
}, out = out_trunc_list1, dep = dep_list, SIMPLIFY = FALSE)

ests_trunc_list2 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_trunc2,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[2], # truncating at miny
               approach = 2)
}, out = out_trunc_list2, dep = dep_list, SIMPLIFY = FALSE)

ests_trunc_list3 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_trunc3,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[3], # truncating at 100 m
               approach = 2)
}, out = out_trunc_list3, dep = dep_list, SIMPLIFY = FALSE)

ests_trunc_list4 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_trunc4,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[4], # truncating at 150 m
               approach = 2)
}, out = out_trunc_list4, dep = dep_list, SIMPLIFY = FALSE)

ests_trunc_list5 <- mapply(function(out, dep) {
  get_est_pois(data_mrds = data_mrds_trunc5,
               out = out,
               dep = dep,
               truncation = trunc_dists_vec[5], # truncating at 250 m
               approach = 2)
}, out = out_trunc_list5, dep = dep_list, SIMPLIFY = FALSE)

###------------------------------------------------------------------------- ---
## Testing different anchor points for Approach 1 ----
# The PI model anchors the dependence term at a point: u12 = gamma1 * (y - anchor).
# The final analysis uses anchor = 0. Here I refit the PI null model (Approach 1)
# with other anchors to show how sensitive abundance is to this choice.
# Only PI is sensitive to the anchor: for LI the anchor is absorbed by gamma0
# (same likelihood and N), and FI/CD have no distance term in u12.
# Distances are scaled to [0, 1] (w = 3000 m), so anchors in metres are divided by 3000.
anchor_dists_m <- c(0, 15, 30, miny * 3000, 150, 300, 750, 1500, 3000)
anchor_vec <- anchor_dists_m / 3000

anchor_sweep_list <- lapply(anchor_vec, function(a) {
  out_a <- suppressWarnings(nlm(loglike.pois.app1,
                                theta0_list[["PI"]],
                                data_mrds = data_mrds,
                                dep = "PI",
                                truncation = miny, # note that truncation here is applied to the likelihood function, not the data
                                anchor = a,
                                iterlim = 2000))
  data.frame(anchor_m = a * 3000,
             Nchat_covered = get_predN_approach1(theta = out_a$estimate,
                                                 data_mrds = data_mrds,
                                                 dep = "PI",
                                                 truncation = miny,
                                                 anchor = a),
             loglike = -out_a$minimum,
             gamma1 = tail(out_a$estimate, 1),
             nlm_code = out_a$code)
})

anchor_sweep_df <- bind_rows(anchor_sweep_list) |>
  mutate(pct_change_N = 100 * (Nchat_covered / Nchat_covered[anchor_m == 0] - 1),
         delta_loglike = loglike - loglike[anchor_m == 0]) |>
  mutate(across(c(anchor_m, Nchat_covered, gamma1), ~ round(., 1)),
         across(c(loglike, delta_loglike), ~ round(., 3)),
         pct_change_N = round(pct_change_N, 1))
print(anchor_sweep_df)

write.csv(anchor_sweep_df, file = 'PI_anchor_sweep.csv', row.names = FALSE)

ggplot(anchor_sweep_df, aes(x = anchor_m, y = Nchat_covered)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = miny * 3000, linetype = 'dashed') +
  labs(x = 'Anchor point (m)',
       y = 'Estimated abundance in the covered area',
       caption = 'Point independence model. Dashed line: truncation distance.') +
  theme_bw()
ggsave('PI_anchor_sweep.png', width = 6, height = 4)

###------------------------------------------------------------------------- ---
## Copying to table ----
## Approach 1
ests_cov_tab <- lapply(ests_cov_list, print_results)
ests_tab <- lapply(ests_list, print_results)

## Approach 2
ests_cov_trunc_tab1 <- lapply(ests_cov_trunc_list1, print_results)
ests_trunc_tab1 <- lapply(ests_trunc_list1, print_results)

ests_cov_trunc_tab2 <- lapply(ests_cov_trunc_list2, print_results)
ests_trunc_tab2 <- lapply(ests_trunc_list2, print_results)

ests_cov_trunc_tab3 <- lapply(ests_cov_trunc_list3, print_results)
ests_trunc_tab3 <- lapply(ests_trunc_list3, print_results)

ests_cov_trunc_tab4 <- lapply(ests_cov_trunc_list4, print_results)
ests_trunc_tab4 <- lapply(ests_trunc_list4, print_results)

ests_cov_trunc_tab5 <- lapply(ests_cov_trunc_list5, print_results)
ests_trunc_tab5 <- lapply(ests_trunc_list5, print_results)

## Calculating AIC ----
## Approach 1
aic_cov <- as.data.frame(do.call(rbind, lapply(out_cov_list, get_aic)))
aic <- as.data.frame(do.call(rbind, lapply(out_list, get_aic)))

## Approach 2
aic_cov_trunc1 <- as.data.frame(do.call(rbind,
                                        lapply(out_cov_trunc_list1, get_aic)))
aic_trunc1 <- as.data.frame(do.call(rbind,
                                    lapply(out_trunc_list1, get_aic)))

aic_cov_trunc2 <- as.data.frame(do.call(rbind,
                                        lapply(out_cov_trunc_list2, get_aic)))
aic_trunc2 <- as.data.frame(do.call(rbind,
                                    lapply(out_trunc_list2, get_aic)))

aic_cov_trunc3 <- as.data.frame(do.call(rbind,
                                        lapply(out_cov_trunc_list3, get_aic)))
aic_trunc3 <- as.data.frame(do.call(rbind,
                                    lapply(out_trunc_list3, get_aic)))

aic_cov_trunc4 <- as.data.frame(do.call(rbind,
                                        lapply(out_cov_trunc_list4, get_aic)))
aic_trunc4 <- as.data.frame(do.call(rbind,
                                    lapply(out_trunc_list4, get_aic)))

aic_cov_trunc5 <- as.data.frame(do.call(rbind,
                                        lapply(out_cov_trunc_list5, get_aic)))
aic_trunc5 <- as.data.frame(do.call(rbind,
                                    lapply(out_trunc_list5, get_aic)))

## Binding all results together ----
cov_labels <- rep(c(rep("y + Beaufort", times = 4),
                    rep("y", times = 4)), times = 6) 
approach_labels <- c(rep('Approach 1', times = 8),
                     rep('Approach 2', times = 40))
truncation_labels <- c(rep('na', times = 8),
                       rep(trunc_dists_vec[1], times = 8), 
                       rep(trunc_dists_vec[2], times = 8),
                       rep(trunc_dists_vec[3], times = 8),
                       rep(trunc_dists_vec[4], times = 8),
                       rep(trunc_dists_vec[5], times = 8))

aic_df <- bind_rows(aic_cov, aic,
                    aic_cov_trunc1, aic_trunc1, 
                    aic_cov_trunc2, aic_trunc2,
                    aic_cov_trunc3, aic_trunc3,
                    aic_cov_trunc4, aic_trunc4,
                    aic_cov_trunc5, aic_trunc5) |>
  mutate(approach = approach_labels,
         truncation = truncation_labels,
         dep = factor(rep(dep_list, times = 12), levels = dep_list),
         cov = cov_labels) |>
  group_by(truncation) |>
  mutate(delta_aic = aic - min(aic)) |>
  ungroup() |>
  select(approach, truncation, dep, cov, aic, delta_aic, loglike) |>
  arrange(approach, dep)
print(aic_df)

## Make data frame of estimates and 95% CI ----
all_ests_list <- list(
  ests_cov_list = ests_cov_list,
  ests_list = ests_list,
  ests_cov_trunc_list1 = ests_cov_trunc_list1,
  ests_trunc_list1 = ests_trunc_list1,
  ests_cov_trunc_list2 = ests_cov_trunc_list2,
  ests_trunc_list2 = ests_trunc_list2,
  ests_cov_trunc_list3 = ests_cov_trunc_list3,
  ests_trunc_list3 = ests_trunc_list3,
  ests_cov_trunc_list4 = ests_cov_trunc_list4,
  ests_trunc_list4 = ests_trunc_list4,
  ests_cov_trunc_list5 = ests_cov_trunc_list5,
  ests_trunc_list5 = ests_trunc_list5
)

Nchat_list <- lapply(all_ests_list, function(each_list) {
  lapply(each_list, function(dep) {
    c(dep$Nchat, dep$CI.Nhat)
  })
})

Nchat_df_tmp <- do.call(rbind, lapply(names(Nchat_list), function(model_type) {
  do.call(rbind, lapply(names(Nchat_list[[model_type]]), function(model_name) {
    vals <- Nchat_list[[model_type]][[model_name]]
    data.frame(dep = model_name,
               Nchat = vals[1],
               lowerCI = vals[2],
               upperCI = vals[3])
  }))
}))

Nchat_df <- Nchat_df_tmp |>
  mutate(approach = approach_labels,
         truncation = truncation_labels,
         cov = cov_labels) |>
  select(approach, truncation, dep, cov, Nchat, lowerCI, upperCI)

## Join with AIC data frame
Nchat_aic_df <- aic_df |>
  left_join(Nchat_df, by = c("approach", "truncation", "dep", "cov")) |>
  mutate(dep = factor(dep, levels = dep_list),
         across(c(Nchat, lowerCI, upperCI), ~ round(., 0)))

save(file = 'Nchat_aic_df.rda', Nchat_aic_df)
