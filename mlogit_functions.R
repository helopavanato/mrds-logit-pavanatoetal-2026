library(numDeriv)

## Putting data into a specific format for the analysis, including an optional truncation argument
get_data <- function(data, use_cov, truncation = NULL) {
  R <- data$R  # number of transects
  x <- yobs <- s <- vector('list', R)
  ns <- nobs <- rep(NA_integer_, R)
  
  for(i in 1:R){
    idxobs <- which(!is.na(data$yobs[, i]))
    nobs[i] <- length(idxobs)
    if(nobs[i] == 0){
      ## Do not use <- NULL, because this deletes the list element.
      ## Instead keep an empty object for this transect.
      x[[i]] <- matrix(numeric(0), nrow = 0, ncol = dim(data$x)[2])
      yobs[[i]] <- numeric(0)
      s[[i]] <- numeric(0)
      ns[i] <- 0
      
    } else if(nobs[i] == 1){
      x[[i]] <- matrix(data$x[idxobs, , i], 1, dim(data$x)[2])
      yobs[[i]] <- data$yobs[idxobs, i]
      s[[i]] <- data$s.cor[idxobs, i]
      ns[i] <- sum(!is.na(s[[i]]))
      
    } else {
      x[[i]] <- data$x[idxobs, , i]
      yobs[[i]] <- data$yobs[idxobs, i]
      s[[i]] <- data$s.cor[idxobs, i]
      ns[i] <- sum(!is.na(s[[i]]))
    }
  }
  
  ## Left-truncate data if a truncation value is specified
  ## e.g. truncation = 100 removes observations with yobs < 100
  if (!is.null(truncation)) {
    for (i in 1:R) {
      if (length(yobs[[i]]) > 0) {
        # Find observations below the truncation value
        idx <- which(yobs[[i]] < truncation)
        if (length(idx) > 0) {
          # Remove the same observations from all objects
          yobs[[i]] <- yobs[[i]][-idx]
          x[[i]] <- x[[i]][-idx, , drop = FALSE]
          s[[i]] <- s[[i]][-idx]
          nobs[i] <- length(yobs[[i]])
          ns[i] <- sum(!is.na(s[[i]]))
          
          # If all observations were removed by truncation, keep the list element rather than assigning NULL.
          if (nobs[i] == 0) {
            x[[i]] <- matrix(numeric(0), nrow = 0, ncol = dim(data$x)[2])
            yobs[[i]] <- numeric(0)
            s[[i]] <- numeric(0)
            ns[i] <- 0
          }
        }
      }
    }
  }
  
  # Return formatted data
  return(list(R = R, x = x, yobs = yobs, s = s, n = nobs, ns = ns, 
              cov = list(use = use_cov, cov = cbind(data$cov))))
}

## Function to get detection probabilities for the multinomial logit model using design matrix
get.pie.Mth <- function(beta, y, J = 2, cov, dep, anchor = 0) {
  n <- length(y)
  pie <- matrix(NA, n, J^2 - 1)  # columns: 10, 01, 11
  
  # Handle covariates: cov is required but can be NULL
  if (is.null(cov)) {
    dat <- data.frame(y = y)
  } else {
    cov_df <- as.data.frame(cov)
    dat <- data.frame(y = y, cov_df)
  }
  
  # Build design matrix
  X <- model.matrix(~ y + ., data = dat)
  npar <- ncol(X)
  
  # Split beta vector
  b1 <- beta[1 : npar] # for u1 (10)
  b2 <- beta[(npar + 1):(2 * npar)] # for u2 (01)
  offset <- 2 * npar # where dep terms start
  
  # Linear predictors
  u1 <- as.vector(X %*% b1)
  u2 <- as.vector(X %*% b2)
  
  # Dependence component
  dep_terms <- list(FI = expression(0),
                    PI = expression(beta[offset + 1] * (y - anchor)),
                    CD = expression(beta[offset + 1]),
                    LI = expression(beta[offset + 1] + beta[offset + 2] * (y - anchor)))
  u3 <- eval(get(dep, dep_terms))
  
  # Compute detection probabilities
  e1 <- exp(u1)
  e2 <- exp(u2)
  e3 <- exp(u1 + u2 + u3)
  d <- 1 + e1 + e2 + e3
  
  pie[ , 1] <- e1 / d  # 10
  pie[ , 2] <- e2 / d  # 01
  pie[ , 3] <- e3 / d  # 11
  
  return(pie)
}

## Calculating probability of detection history 00
fz_DM <- function(z, beta, cov, dep, anchor = 0) {
  # Handle covariates: cov is required but can be NULL
  if (is.null(cov)) {
    dat <- data.frame(z = z)
  } else {
    cov_df <- as.data.frame(cov)
    dat <- data.frame(z = z, cov_df)
  }
  
  # Build design matrix with z as the predictor
  X <- model.matrix(~ z + ., data = dat)
  npar <- ncol(X)
  
  # Split beta vector
  b1 <- beta[1:npar]
  b2 <- beta[(npar + 1):(2 * npar)]
  offset <- 2 * npar
  
  # Linear predictors
  u1 <- as.vector(X %*% b1)
  u2 <- as.vector(X %*% b2)
  
  # Dependence component
  dep_terms <- list(FI = expression(0),
                    PI = expression(beta[offset + 1] * (z - anchor)),
                    CD = expression(beta[offset + 1]),
                    LI = expression(beta[offset + 1] + beta[offset + 2] * (z - anchor)))
  u3 <- eval(get(dep, dep_terms))

  # Compute denominator for pi4
  d <- 1 + exp(u1) + exp(u2) + exp(u1 + u2 + u3)
  pi4 <- 1 / d
  return(pi4)
}

## Calculating probability of detection history 00 for the interval where only observer 1 (bubble window) is considered
fz_obs1_app1 <- function(z, beta, cov, dep, anchor = 0) {
  # Handle covariates: cov is required but can be NULL
  if (is.null(cov)) {
    dat <- data.frame(z = z)
  } else {
    cov_df <- as.data.frame(cov)
    dat <- data.frame(z = z, cov_df)
  }
  
  # Build design matrix
  X <- model.matrix(~ z + ., data = dat)
  npar <- ncol(X)
  
  # Split beta vector
  b1 <- beta[1:npar]
  b2 <- beta[(npar + 1):(2 * npar)]
  offset <- 2 * npar
  
  # Linear predictors
  u1 <- as.vector(X %*% b1)
  u2 <- as.vector(X %*% b2)
  
  # Dependence component
  dep_terms <- list(FI = expression(0),
                    PI = expression(beta[offset + 1] * (z - anchor)),
                    CD = expression(beta[offset + 1]),
                    LI = expression(beta[offset + 1] + beta[offset + 2] * (z - anchor)))
  u3 <- eval(get(dep, dep_terms))

  # Compute multinomial probabilities
  e1 <- exp(u1)
  e2 <- exp(u2)
  e3 <- exp(u1 + u2 + u3)
  
  # Compute denominator for pi4
  d <- 1 + exp(u1) + exp(u2) + exp(u1 + u2 + u3)
  
  # Compute pie1 and pie3
  pie1 <- e1 / d  # 10
  pie3 <- e3 / d  # 11
  pie_seen <- pie1 + pie3 # 10 + 11
  pi_unseen <- 1 - pie_seen # 01 + 00
  
  return(pi_unseen)
}

## Log-likelihood function for the Poisson model using Approach 1
loglike.pois.app1 <- function(theta, data_mrds, J = 2, dep, truncation, anchor = 0){
  # Get data summaries
  R <- data_mrds$R
  yobs <- data_mrds$yobs
  n <- data_mrds$n
  ns <- data_mrds$ns
  x <- data_mrds$x
  cov <- data_mrds$cov
  nl <- aggregate(n, by = list(cov$cov), FUN = sum)$x 
  tcov <- sort(unique(c(cov$cov)))
  levcov <- length(tcov)
  ex.ad <- list(FI = expression(0), PI = expression(1),
                CD = expression(1), LI = expression(2))
  ad <- eval(get(dep, ex.ad))
  
  # Get parameters from theta
  lamdot <- exp(theta[1])
  if(is.null(cov$use)) {
    npar <- levcov + 4 + ad 
    beta <- theta[(levcov + 1) : npar]
  } else{
    npar <- levcov + 4 + dim(cov$cov)[2]*2 + ad 
    beta <- theta[(levcov + 1) : npar]
  }
  
  lamuse <- c(1, exp(theta[2 : levcov])) /
    (1 + sum(exp(theta[2 : levcov]))) * lamdot
  
  part1 <- rep(0, R)
  part2 <- rep(0, levcov)
  
  # The unobserved portion
  if(is.null(cov$use)){
    # For the interval 0, truncation only compute probability for observer 1
    integral1 <- integrate(fz_obs1_app1, lower = 0, upper = truncation, beta, cov$use, dep, anchor)$value
    # For the interval truncation, 1 compute probability for both observers
    integral2 <- integrate(fz_DM, lower = truncation, upper = 1, beta, cov$use, dep, anchor)$value
    # Total integral over the entire range
    integral <- integral1 + integral2

    for(i in 1:levcov){
      part2[i] <- -lamuse[i] * (1 - integral) + nl[i] * log(lamuse[i])
    }

  }else{
    integral <- integral1 <- integral2 <- rep(NA, levcov)
    for(i in 1:levcov){
      # For the interval 0, truncation only compute probability for observer 1
      integral1[i] <- integrate(fz_obs1_app1, lower = 0, upper = truncation, beta, tcov[i], dep, anchor)$value
      # For the interval truncation, 1 compute probability for both observers
      integral2[i] <- integrate(fz_DM, lower = truncation, upper = 1, beta, tcov[i], dep, anchor)$value
      # Total integral over the entire range
      integral[i] <- integral1[i] + integral2[i]
      part2[i] <- -lamuse[i] * (1 - integral[i]) + nl[i] * log(lamuse[i])
    }
  }

  pie <- list()

  for(r in 1:R){
    if(n[r] > 0){
      if(is.null(cov$use)){
        pie[[r]] <- get.pie.Mth(beta, yobs[[r]], J, cov$use[r, ], dep, anchor)

      }else{
        pie[[r]] <- get.pie.Mth(beta, yobs[[r]], J, cov$cov[[r]], dep, anchor)
      }

      below <- yobs[[r]] < truncation
      ll_r <- numeric(length(yobs[[r]]))
      if(any(!below)){
        ll_r[!below] <- rowSums(x[[r]][!below, , drop = FALSE] * log(pie[[r]][!below, , drop = FALSE]))
      }
      if(any(below)){
        ## Below truncation only observer 1 is treated as looking, matching the
        ## marginal already used by fz_obs1_app1 for this same region.
        ll_r[below] <- log(pie[[r]][below, 1] + pie[[r]][below, 3])
      }
      part1[r] <- sum(ll_r)
    }
  }

  sum.ll <- sum(part1) + sum(part2)
  return(-sum.ll)
}

## Log-likelihood function for the Poisson model with left-truncation (Approach 2)
loglike.pois.app2 <- function(theta, data_mrds, J = 2, dep, truncation, anchor = 0){
  # Get data summaries
  R <- data_mrds$R
  yobs <- data_mrds$yobs
  n <- data_mrds$n
  ns <- data_mrds$ns
  x <- data_mrds$x
  cov <- data_mrds$cov
  tcov <- sort(unique(c(cov$cov)))
  levcov <- length(tcov)
  ex.ad <- list(FI = expression(0), PI = expression(1),
                CD = expression(1), LI = expression(2))
  ad <- eval(get(dep, ex.ad))
  nl <- aggregate(n, by = list(cov$cov), FUN = sum)$x 
  
  # Get parameters from theta
  lamdot <- exp(theta[1])
  if(is.null(cov$use)) {
    npar <- levcov + 4 + ad 
    beta <- theta[(levcov + 1) : npar]
  } else{
    npar <- levcov + 4 + dim(cov$cov)[2]*2 + ad 
    beta <- theta[(levcov + 1) : npar]
  }
  
  lamuse <- c(1, exp(theta[2 : levcov])) /
    (1 + sum(exp(theta[2 : levcov]))) * lamdot
  
  part1 <- rep(0, R)
  part2 <- rep(0, levcov)

  # The unobserved portion
  # Truncated support [truncation, 1] has width w; y | y > truncation is uniform
  # with density 1/w, so the expected detection probability must be normalised by w.
  w <- 1 - truncation
  if(is.null(cov$use)){
    integral <- integrate(fz_DM, lower = truncation, upper = 1, beta, cov$use, dep, anchor)$value

    for(i in 1:levcov){
      part2[i] <- -lamuse[i] * (1 - integral / w) + nl[i] * log(lamuse[i])
    }

  }else{
    integral <- integral1 <- integral2 <- rep(NA, levcov)
    for(i in 1:levcov){
      integral[i] <- integrate(fz_DM, lower = truncation, upper = 1, beta, tcov[i], dep, anchor)$value
      part2[i] <- -lamuse[i] * (1 - integral[i] / w) + nl[i] * log(lamuse[i])
    }
  }

  pie <- list()

  for(r in 1:R){
    if(n[r] > 0){
      if(is.null(cov$use)){
        pie[[r]] <- get.pie.Mth(beta, yobs[[r]], J, cov$use[r, ], dep, anchor)
      }else{
        pie[[r]] <- get.pie.Mth(beta, yobs[[r]], J, cov$cov[[r]], dep, anchor)
      }
      part1[r] <- sum(x[[r]] * log(pie[[r]]))
    }
  }
  
  sum.ll <- sum(part1) + sum(part2)
  return(-sum.ll)
}

## Function to get initial values 
get_sv_pois <- function(data_mrds, dep){
  cov <- data_mrds$cov
  R <- data_mrds$R
  # Initial values for betas
  if(is.null(cov$use)) {
    beta0 = c(1, -2, 1, -2)
  } else{
    ncov <- dim(cov$cov)[2]
    beta0.cov <- rep(0, ncov)
    beta0 = c(1, -2, beta0.cov, 1, -2, beta0.cov) 
  }
  
  if(dep == 'FI'){
    beta0 = beta0
  }else{
    if(dep == 'LI'){
      beta0 <- c(beta0, 0, 0)
    }else{
      beta0 <- c(beta0, 0)
    }
  }
  
  # Initial values for u
  chap_est <- n1 <- n2 <- m <- rep(NA, R)
  for(i in 1:R){
    n1[i] <- sum(data_mrds$x[[i]][ ,c(1, 3)])
    n2[i] <- sum(data_mrds$x[[i]][ ,c(2, 3)])
    m[i] <- sum(data_mrds$x[[i]][ ,3])
    chap_est[i] <- (n1[i] + 1) * (n2[i] + 1) / (m[i] + 1)
  }
  u_est <- chap_est - data_mrds$n
  bigu_est <- sum(u_est)
  u_est_lev <- aggregate(u_est, by = list(cov$cov), FUN = sum)$x
  p_est = u_est_lev / bigu_est
  u0 = c(log(bigu_est), log(p_est[2 : length(u_est_lev)] / p_est[1])) 
  # returning all
  theta0 = c(u0, beta0)
  return(theta0)
}

## Function to get MLE using nlm
get_mle <- function(llfun, initval, ..., hess = TRUE){
  out <- nlm(f = llfun, p = initval, ..., hessian = hess,
             print.level = 1, iterlim = 2000)
  # iterlim = 700)
  return(out)
}

## Function to get predicted N using Approach 1
get_predN_approach1 <- function(theta, data_mrds, dep, truncation, anchor = 0){
  lamdot <- exp(theta[1])
  n <- data_mrds$n
  cov <- data_mrds$cov
  tcov <- sort(unique(c(cov$cov)))
  levcov <- length(tcov)
  
  # Determine the number of additional parameters based on the dependence model
  ex.ad <- list(FI = expression(0),
                PI = expression(1),
                CD = expression(1),
                LI = expression(2))
  ad <- eval(get(dep, ex.ad))
  
  if(is.null(cov$use)) {
    npar <- levcov + 4 + ad 
    beta <- theta[(levcov + 1) : npar]
  } else{
    npar <- levcov + 4 + dim(cov$cov)[2]*2 + ad 
    beta <- theta[(levcov + 1) : npar]
  }
  
  lamuse <- c(1, exp(theta[2 : levcov])) /
    (1 + sum(exp(theta[2 : levcov]))) * lamdot
  uhat <- rep(NA, levcov)
  
  if(is.null(cov$use)){
    # For the interval 0, truncation only compute probability for observer 1
    exp1 <- integrate(fz_obs1_app1, lower = 0, upper = truncation, beta, cov$use, dep, anchor)$value
    # For the interval truncation, 1 compute probability for all observers
    exp2 <- integrate(fz_DM, lower = truncation, upper = 1, beta, cov$use, dep, anchor)$value
    exp_sum <- exp1 + exp2
    for(i in 1:levcov){
      uhat[i] <- exp_sum * lamuse[i]
    }
  }else{
    exp_sum <- exp1 <- exp2 <- rep(NA, levcov)
    for(i in 1:levcov){
      # For the interval 0, truncation only compute probability for observer 1
      exp1[i] <- integrate(fz_obs1_app1, lower = 0, upper = truncation, beta, tcov[i], dep, anchor)$value
      # For the interval truncation, 1 compute probability for all observers
      exp2[i] <- integrate(fz_DM, lower = truncation, upper = 1, beta, tcov[i], dep, anchor)$value
      exp_sum[i] <- exp1[i] + exp2[i]
      uhat[i] <- exp_sum[i] * lamuse[i]
    }
  }
  uhat.sum <- sum(uhat)
  Nhat <- uhat.sum + sum(n)
  return(Nhat)
}

## Function to get predicted N using Approach 2 (left-truncation)
get_predN_approach2 <- function(theta, data_mrds, dep, truncation, anchor = 0){
  lamdot <- exp(theta[1])
  n <- data_mrds$n
  cov <- data_mrds$cov
  tcov <- sort(unique(c(cov$cov)))
  levcov <- length(tcov)
  
  # Determine the number of additional parameters based on the dependence model
  ex.ad <- list(FI = expression(0),
                PI = expression(1),
                CD = expression(1),
                LI = expression(2))
  ad <- eval(get(dep, ex.ad))
  
  # Get parameters from theta
  if(is.null(cov$use)) {
    npar <- levcov + 4 + ad 
    beta <- theta[(levcov + 1) : npar]
  } else{
    npar <- levcov + 4 + dim(cov$cov)[2]*2 + ad 
    beta <- theta[(levcov + 1) : npar]
  }
  
  lamuse <- c(1, exp(theta[2 : levcov])) /
    (1 + sum(exp(theta[2 : levcov]))) * lamdot
  uhat <- rep(NA, levcov)

  # See loglike.pois.app2: truncated support [truncation, 1] has width w, so the
  # expected unobserved count must be normalised by w, not treated as the raw integral.
  w <- 1 - truncation
  if(is.null(cov$use)){
    exp_sum <- integrate(fz_DM, lower = truncation, upper = 1, beta, cov$use, dep, anchor)$value
    for(i in 1:levcov){
      uhat[i] <- exp_sum * lamuse[i] / w
    }
  }else{
    exp_sum <- rep(NA, levcov)
    for(i in 1:levcov){
      exp_sum[i] <- integrate(fz_DM, lower = truncation, upper = 1, beta, tcov[i], dep, anchor)$value
      uhat[i] <- exp_sum[i] * lamuse[i] / w
    }
  }
  uhat.sum <- sum(uhat)
  Nhat <- uhat.sum + sum(n)
  return(Nhat)
}

## Function to get abundance estimates in the covered area, with confidence intervals,
## for both approaches (Approach 1 is default)
get_est_pois <- function(data_mrds, out, dep, truncation, approach = 1, anchor = 0){
  # Switch between approaches
  if (approach == 1) {
    Nhat_fun <- get_predN_approach1
  } else if (approach == 2) {
    Nhat_fun <- get_predN_approach2
  } else {
    stop("Invalid value for 'approach'. Must be 1 or 2.")
  }
  
  # CI interval for predicted N
  # 'anchor' must match the value used to fit the model (default 0)
  Nhat <- Nhat_fun(theta = out$estimate, data_mrds = data_mrds, dep = dep, truncation = truncation, anchor = anchor)
  gradpar <- grad(Nhat_fun, out$estimate, data_mrds = data_mrds, dep = dep, truncation = truncation, anchor = anchor)
  # Only the unobserved portion (Uhat = Nhat - observed count) is Poisson-random;
  # the observed count itself is known, so it contributes no extra variance.
  Uhat <- Nhat - sum(data_mrds$n)
  varNhat <- t(gradpar) %*% solve(out$hessian) %*% gradpar + Uhat
  varlogNhat <- log(1 + varNhat / Nhat^2)
  N_sd <- sqrt(varNhat)
  # Degrees of freedom: number of groups minus number of parameters
  df_ci_Nhat <- sum(data_mrds$ns) - length(out$estimate)
  cee_Nhat <- exp(qt(0.975, df_ci_Nhat) * sqrt(varlogNhat))
  ci.Nhat <- c(Nhat / cee_Nhat, Nhat * cee_Nhat)
  
  return(list(Nchat = Nhat, SD.Nchat = N_sd, CI.Nhat = ci.Nhat))
}

## Function to print results in a formatted way
print_results <- function(get_est_pois){
  cat('\nNc', round(get_est_pois$Nchat, 1),
      '\nSD.Nc', get_est_pois$SD.Nchat,
      '\nConfidence interval', round(get_est_pois$CI.Nhat, 0))
  df <- data.frame(Nc = floor(get_est_pois$Nchat),
                   SD.Nc = floor(get_est_pois$SD.Nchat),
                   L.Nhat = floor(get_est_pois$CI.Nhat)[1],
                   U.Nhat = floor(get_est_pois$CI.Nhat[2]))
  library(xtable)
  print(xtable(df, digits = c(0, 0, 3, 0, 0),
               format.args = list(big.mark = '', decimal.mark = '.'),
               only.contents = TRUE, include.colnames = FALSE,
               include.rownames = FALSE))
}

## Function to calculate AIC from MLE output
get_aic <- function(mleout){
  loglike <- -mleout$minimum
  k <- length(mleout$estimate)
  aic <- 2 * k - 2 * loglike
  return(c(aic = aic, loglike = loglike))
}
