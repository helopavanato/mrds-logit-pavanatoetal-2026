#=========================================================================== ===
# PROFILE LOG-LIKELIHOODS OF THE DEPENDENCE PARAMETERS
# Web Figures 1-4 of the Supplementary Material:
#   likelihoods_CD[_5500]_vbeta1_7times5_n_v.png  (gamma_0, constant dependence)
#   likelihoods_PI[_5500]_vbeta1_7times5_n_v.png  (gamma_1, point independence)
#
# Run from the repository root. Figures are saved in the 'output' folder.
#
# Code written by Heloise Pavanato
# Last edited: 23/12/26
#=========================================================================== ===

rm(list = ls())

###------------------------------------------------------------------------- ---
## Libraries and settings ----
library(parallel)
library(ggplot2)
library(viridis)

out_dir <- 'output' # where the figures are saved
dir.create(out_dir, showWarnings = FALSE)

b0_val <- -2:2 # columns
b1_val <- -3:-1 # lines within a panel
delta_val <- -3:3  # rows: true gamma
dgrid <- seq(from = -8, to = 8, length.out = 251) # profile grid
line_col <- viridis(3) # beta_1 = -3 purple, -2 teal, -1 yellow (see captions)

###------------------------------------------------------------------------- ---
## Functions ----

## Expected counts
gendata <- function(N, beta, my){
  yuse = seq(from = 0, to = 1, length.out = my)

  # Matrix of multinomial probabilities
  beta[1,1] <- beta$b0[1]
  beta[1,2] <- beta$b1[1]
  beta[2,1] <- beta$b0[2]
  beta[2,2] <- beta$b1[2]
  truep = matrix(NA, 4, my)
  for(t in 1:my){
    tmp1 = c(beta[1,1] + beta[1,2] * yuse[t], beta[2,1] + beta[2,2] * yuse[t])
    tmp2 = c(tmp1, sum(tmp1) + beta[3,1] + beta[3,2] * yuse[t], 0)
    truep[,t] = exp(tmp2) / sum(exp(tmp2))
  }

  # Expected cell counts, uniform distribution of distance
  Prob_dist = 1 / my
  N_y = N * rep(Prob_dist, my)
  full_count = truep
  for(t in 1:my){
    full_count[,t] = truep[ ,t] * N_y[t]
  }
  cellcount = full_count[1:3, ]

  list(observations = t(cellcount), distances = yuse)
}

distfun <- function(alpha, delta, count_y, mod, yuse, expect){
  my <- length(yuse)
  fn <- rep(1 / my, my) # Uniform distribution
  prob_y <- rep(NA, my)

  for(t in 1:my){
    tmp = c(alpha[2,1] + alpha[2,2] * yuse[t], # v3
            alpha[2,1] - alpha[1,1] + (alpha[2,2] - alpha[1,2]) * yuse[t], # v3 - v2
            2 * alpha[2,1] - alpha[1,1] + (2 * alpha[2,2] - alpha[1,2]) * yuse[t]) # 2v3 - v2
    tmp2 = sum(exp(tmp))
    if(mod == 1){ # CD
      tmp3 = delta
    }else if(mod == 2){ # PI
      tmp3 = delta * yuse[t]
    }else { # LI
      tmp3 = delta[1] + delta[2] * yuse[t]
    }
    prob_y[t] = tmp2 / (exp(tmp3) + tmp2)
  }
  expval <- sum(fn * prob_y)
  fin_prob <- fn * prob_y / expval
  loglike_part1 <- sum(count_y * log(fin_prob))
  fyobs <- prob_y / sum(prob_y)
  list(loglike_part1, fyobs, expval)
}

mlogit <- function(alpha, expect){
  nu10 <- rep(0, length(expect$distances))
  nu01 <- alpha[1,1] + alpha[1,2] * expect$distances
  nu11 <- alpha[2,1] + alpha[2,2] * expect$distances

  denom <- exp(nu10) + exp(nu01) + exp(nu11)
  prob <- cbind(exp(nu10) / denom, exp(nu01) / denom, exp(nu11) / denom)
  sum(expect$observations * log(prob))
}

joint_loglike <- function(alpha, delta, expect, count_y, mod, yuse){
  alpha <- matrix(alpha, 2, 2)
  jointll <- mlogit(alpha, expect) +
    distfun(alpha, delta, count_y, mod, yuse)[[1]]
  -jointll
}

## One curve: profile log-likelihood (relative to its maximum) and n
profile_curve <- function(job){
  b0 <- job$b0
  b1 <- job$b1
  # Rows: observer 1, observer 2, dependence; same detection for both observers
  beta <- data.frame(b0 = c(b0, b0, 0), b1 = c(b1, b1, 0))
  beta[3, job$mod] <- job$delta # CD (mod 1): gamma_0; PI (mod 2): gamma_1
  expectations <- gendata(N = job$N, beta = beta, my = 11)

  m1 <- nnet::multinom(observations ~ distances, data = expectations, trace = FALSE)
  inits <- c(summary(m1)$coefficients)

  ll <- vapply(dgrid, function(d){
    -optim(par = inits, fn = joint_loglike, delta = d,
           count_y = rowSums(expectations$observations),
           mod = job$mod, yuse = expectations$distances,
           expect = expectations)$value
  }, numeric(1))

  list(rel = ll - max(ll), n = floor(sum(expectations$observations)))
}

## A value for a strip label, with a true minus sign when negative
num <- function(v){
  sub('-', '\u2212', sprintf('%g', v))
}

## One figure: 7 rows (true gamma) by 5 columns (beta_0)
draw_figure <- function(file, N, mod, cl){
  jobs <- expand.grid(b1 = b1_val, b0 = b0_val, delta = delta_val)
  jobs <- lapply(seq_len(nrow(jobs)), function(k)
    c(as.list(jobs[k, ]), list(N = N, mod = mod)))
  results <- parLapplyLB(cl, jobs, profile_curve)

  gam <- if (mod == 1) '"\u03b3"[0]' else '"\u03b3"[1]'
  row_lab <- paste0(gam, ' == "', num(delta_val), '"')
  col_lab <- paste0('"\u03b2"[0] == "', num(b0_val), '"')
  row_factor <- function(v) factor(row_lab[match(v, delta_val)], levels = row_lab)
  col_factor <- function(v) factor(col_lab[match(v, b0_val)], levels = col_lab)
  b1_factor <- function(v) factor(sprintf('%g', v), levels = sprintf('%g', b1_val))

  curves <- do.call(rbind, Map(function(job, z)
    data.frame(x = dgrid, rel = z$rel, b1 = b1_factor(job$b1),
               row = row_factor(job$delta), col = col_factor(job$b0)),
    jobs, results))

  # n of each curve, written above the panel region so that no curve is covered
  key <- do.call(rbind, Map(function(job, z)
    data.frame(x = c(-6.1, -1.3, 3.5)[match(job$b1, b1_val)], n = z$n,
               b1 = b1_factor(job$b1),
               row = row_factor(job$delta), col = col_factor(job$b0)),
    jobs, results))
  cells <- expand.grid(delta = delta_val, b0 = b0_val)
  cells <- data.frame(delta = cells$delta, row = row_factor(cells$delta),
                      col = col_factor(cells$b0))

  p <- ggplot(curves, aes(x, rel, colour = b1)) +
    geom_segment(data = cells, aes(x = delta, xend = delta, y = -Inf, yend = 0),
                 inherit.aes = FALSE, linetype = 'dashed', linewidth = 0.4) +
    geom_line(linewidth = 0.6) +
    geom_segment(data = key, aes(x = x, xend = x + 1.1, y = 0.75, yend = 0.75),
                 linewidth = 1.3) +
    geom_text(data = key, aes(x = x + 1.35, y = 0.75, label = n), size = 3,
              hjust = 0, colour = 'black') +
    geom_text(data = transform(cells, x = -7.3, y = 0.75, lab = 'n:'),
              aes(x, y, label = lab), size = 3.1,
              inherit.aes = FALSE) +
    facet_grid(row ~ col, switch = 'y', labeller = label_parsed) +
    scale_colour_manual(values = line_col) +
    scale_x_continuous(breaks = c(-5, 0, 5), labels = c(num(-5), '0', '5')) +
    scale_y_continuous(breaks = c(-4, -2, 0), labels = c(num(-4), num(-2), '0')) +
    coord_cartesian(xlim = c(-8, 8), ylim = c(-5, 1.4), expand = FALSE) +
    labs(x = if (mod == 1) bquote('\u03b3'[0]) else bquote('\u03b3'[1]),
         y = 'Log-likelihood') +
    theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          panel.spacing = unit(5, 'pt'),
          strip.background = element_rect(fill = 'white'),
          strip.placement = 'outside',
          strip.text = element_text(size = 16),
          axis.text = element_text(size = 13),
          axis.title = element_text(size = 18),
          legend.position = 'none')

  ggsave(file.path(out_dir, file), p, width = 10, height = 10, dpi = 300)
  cat(file, ': n in first panel =', sapply(results[1:3], `[[`, 'n'), '\n')
}

###------------------------------------------------------------------------- ---
## Draw the four figures ----
cl <- makeCluster(max(1, detectCores() - 1))
clusterExport(cl, c('gendata', 'distfun', 'mlogit', 'joint_loglike', 'dgrid'))

draw_figure('likelihoods_CD_vbeta1_7times5_n_v.png', N = 1100, mod = 1, cl = cl)
draw_figure('likelihoods_CD_5500_vbeta1_7times5_n_v.png', N = 5500, mod = 1, cl = cl)
draw_figure('likelihoods_PI_vbeta1_7times5_n_v.png', N = 1100, mod = 2, cl = cl)
draw_figure('likelihoods_PI_5500_vbeta1_7times5_n_v.png', N = 5500, mod = 2, cl = cl)

stopCluster(cl)
