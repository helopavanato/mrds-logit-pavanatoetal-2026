#=========================================================================== ===
# MAKE TABLES OF DETECTION PROBABILITY PARAMETERS
# Code written by: Heloise Pavanato
# Last edited: 23/12/26
#=========================================================================== ===

rm(list = ls())
gc()

###------------------------------------------------------------------------- ---
## Libraries needed ----
library(xtable)

# Run mlogit_analysis.R first: it saves the fitted objects that this script loads
# (out_list, out_cov_list, out_trunc_list2, out_cov_trunc_list2).
load(file.path("output", "fits_for_plots.rda"))

###------------------------------------------------------------------------- ---
## Model list ---
model_list <- list("FI: distance" = out_list$FI,
                   "FI: distance + Beaufort" = out_cov_list$FI,
                   "PI: distance" = out_list$PI,
                   "PI: distance + Beaufort" = out_cov_list$PI,
                   "CD: distance" = out_list$CD,
                   "CD: distance + Beaufort" = out_cov_list$CD,
                   "LI: distance" = out_list$LI,
                   "LI: distance + Beaufort" = out_cov_list$LI)

## Order of parameters ---
parms_full <- c("$\\beta_{01}$", "$\\beta_{11}$", "$\\beta_{21}$",
                "$\\beta_{02}$", "$\\beta_{12}$", "$\\beta_{22}$",
                "$\\gamma_{0}$", "$\\gamma_{1}$")

model_parms_base <- list(FI = c("$\\beta_{01}$", "$\\beta_{11}$", "$\\beta_{02}$", "$\\beta_{12}$"),
                         PI = c("$\\beta_{01}$", "$\\beta_{11}$", "$\\beta_{02}$", "$\\beta_{12}$", "$\\gamma_{1}$"),
                         CD = c("$\\beta_{01}$", "$\\beta_{11}$", "$\\beta_{02}$", "$\\beta_{12}$", "$\\gamma_{0}$"),
                         LI = c("$\\beta_{01}$", "$\\beta_{11}$", "$\\beta_{02}$", "$\\beta_{12}$", "$\\gamma_{0}$", "$\\gamma_{1}$"))

cov_betas <- c("$\\beta_{21}$", "$\\beta_{22}$")

## Helper functions ---
get_estimates <- function(out) round(out$estimate[6:length(out$estimate)], 2)

get_se <- function(out) {
  h <- try(solve(out$hessian), silent = TRUE)
  if (inherits(h, "try-error")) {
    rep(NA, length(out$estimate[6:length(out$estimate)]))
  } else {
    round(sqrt(diag(h))[6:length(out$estimate)], 2)
  }
}

## Build rows ---
rows <- lapply(names(model_list), function(name) {
  out <- model_list[[name]]
  ests <- get_estimates(out)
  ses <- get_se(out)
  
  type <- sub(":.*", "", name)
  is_cov <- grepl("\\+ Beaufort$", name)
  
  # Get base parameters
  base <- model_parms_base[[type]]
  
  if (is_cov) {
    # Insert beta_21 after beta_11
    pos_11 <- match("$\\beta_{11}$", base)
    base <- append(base, "$\\beta_{21}$", after = pos_11)
    
    # Insert beta_22 after beta_12
    # Need to re-match because base vector changed length
    pos_12 <- match("$\\beta_{12}$", base)
    base <- append(base, "$\\beta_{22}$", after = pos_12)
  }
  
  # Prepare empty rows in full parameter order
  est_row <- setNames(rep("", length(parms_full)), parms_full)
  se_row  <- setNames(rep("", length(parms_full)), parms_full)
  
  for (i in seq_along(base)) {
    p <- base[i]
    est_row[p] <- format(ests[i], nsmall = 2)
    if (!is.na(ses[i])) {
      se_row[p] <- paste0("(", format(ses[i], nsmall = 2), ")")
    }
  }
  
  est_row <- c(Model = name, est_row)
  se_row  <- c(Model = "",    se_row)
  list(est_row, se_row)
})

## Combine to data frame ---
df <- as.data.frame(do.call(rbind, unlist(rows, recursive = FALSE)), stringsAsFactors = FALSE)
colnames(df) <- c("Model", parms_full)

## Create xtable ---
xt <- xtable(df,
             align = c("l", "l", rep("r", length(parms_full))),
             caption = "Parameter estimates on the logit scale of the detection probability function with standard errors.
             For $j=1,2$, $\\beta_{0j}$ is the intercept of the logit-scale detection function of observer $j$ (the log ratio of the probability that only observer $j$ detects a group to the probability that neither does, at distance $y$ where $u_{12}(y)=0$), $\\beta_{1j}$ is the distance coefficient,
             $\\beta_{2j}$ is the Beaufort state coefficient, $\\gamma_{0}$ is the intercept of the dependence function, $\\gamma_{1}$
             is the distance coefficient of the dependence function. For each model, the first row gives the point estimates and
             the second row gives the standard errors. Blank standard errors (for $\\beta_{01}$, $\\beta_{02}$ and $\\gamma_{0}$ in the CD model with Beaufort state) could not be calculated.",
             label = "tab:detparms")

## Print ---
print(xt, include.rownames = FALSE, sanitize.text.function = identity)

#--------------------------------------------------------------------------  ---
## Now repeat for the analysis with data left-truncated at miny (Supplementary Materials)
## Model list ---
model_list <- list("FI: distance" = out_trunc_list2$FI,
                   "FI: distance + Beaufort" = out_cov_trunc_list2$FI,
                   "PI: distance" = out_trunc_list2$PI,
                   "PI: distance + Beaufort" = out_cov_trunc_list2$PI,
                   "CD: distance" = out_trunc_list2$CD,
                   "CD: distance + Beaufort" = out_cov_trunc_list2$CD,
                   "LI: distance" = out_trunc_list2$LI,
                   "LI: distance + Beaufort" = out_cov_trunc_list2$LI)

## Build rows ---
rows <- lapply(names(model_list), function(name) {
  out <- model_list[[name]]
  ests <- get_estimates(out)
  ses <- get_se(out)
  
  type <- sub(":.*", "", name)
  is_cov <- grepl("\\+ Beaufort$", name)
  
  # Get base parameters
  base <- model_parms_base[[type]]
  
  if (is_cov) {
    # Insert beta_21 after beta_11
    pos_11 <- match("$\\beta_{11}$", base)
    base <- append(base, "$\\beta_{21}$", after = pos_11)
    
    # Insert beta_22 after beta_12
    # Need to re-match because base vector changed length
    pos_12 <- match("$\\beta_{12}$", base)
    base <- append(base, "$\\beta_{22}$", after = pos_12)
  }
  
  # Prepare empty rows in full parameter order
  est_row <- setNames(rep("", length(parms_full)), parms_full)
  se_row  <- setNames(rep("", length(parms_full)), parms_full)
  
  for (i in seq_along(base)) {
    p <- base[i]
    est_row[p] <- format(ests[i], nsmall = 2)
    if (!is.na(ses[i])) {
      se_row[p] <- paste0("(", format(ses[i], nsmall = 2), ")")
    }
  }
  
  est_row <- c(Model = name, est_row)
  se_row  <- c(Model = "", se_row)
  list(est_row, se_row)
})

## Combine to data frame ---
df <- as.data.frame(do.call(rbind, unlist(rows, recursive = FALSE)), stringsAsFactors = FALSE)
colnames(df) <- c("Model", parms_full)

## Create xtable ---
xt <- xtable(df,
             align = c("l", "l", rep("r", length(parms_full))),
             caption = "Parameter estimates on the logit scale of the detection probability function with standard errors, when
             distances were left-truncated at $y_{0}$. Notation as in Table~\\ref{tab:detparms}. For each model, the first row
             gives the point estimates and the second row gives the standard errors.",
             label = "tab:detparms_trunc")

## Print ---
print(xt, include.rownames = FALSE, sanitize.text.function = identity)
